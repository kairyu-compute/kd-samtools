//! Fast BAI + BAM header idxstats without allocating per-bin hash maps.

use std::io::Write;
use std::path::{Path, PathBuf};

use crate::bgzf_scan::{read_bam_refs_only, ScanError};

/// BAI meta pseudo-bin ID: ((1 << (3 * (5 + 1))) - 1) / 7 + 1 = 37450.
const BAI_META_BIN: u32 = 37450;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdxStatsRow {
    pub name: String,
    pub length: u32,
    pub mapped: u64,
    pub unmapped: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdxStatsResult {
    pub rows: Vec<IdxStatsRow>,
    pub n_no_coor: u64,
}

#[inline]
fn read_u32_le(data: &[u8], pos: &mut usize) -> Result<u32, ScanError> {
    if *pos + 4 > data.len() {
        return Err(ScanError::Format("truncated BAI u32".to_string()));
    }
    let v = u32::from_le_bytes([data[*pos], data[*pos + 1], data[*pos + 2], data[*pos + 3]]);
    *pos += 4;
    Ok(v)
}

#[inline]
fn read_u64_le(data: &[u8], pos: &mut usize) -> Result<u64, ScanError> {
    if *pos + 8 > data.len() {
        return Err(ScanError::Format("truncated BAI u64".to_string()));
    }
    let v = u64::from_le_bytes([
        data[*pos],
        data[*pos + 1],
        data[*pos + 2],
        data[*pos + 3],
        data[*pos + 4],
        data[*pos + 5],
        data[*pos + 6],
        data[*pos + 7],
    ]);
    *pos += 8;
    Ok(v)
}

/// Parse only the meta-bin `(mapped, unmapped)` counts and trailing `n_no_coor`
/// from raw BAI bytes in a single linear pass with zero hash-map allocations.
pub fn parse_bai_stats(data: &[u8]) -> Result<(Vec<(u64, u64)>, u64), ScanError> {
    if data.len() < 8 || &data[0..4] != b"BAI\x01" {
        return Err(ScanError::NotBgzfBam("index is not BAI\\x01".to_string()));
    }
    let mut pos = 4usize;
    let n_ref = read_u32_le(data, &mut pos)? as usize;
    let mut per_ref = Vec::with_capacity(n_ref);

    for _ in 0..n_ref {
        let n_bin = read_u32_le(data, &mut pos)? as usize;
        let mut mapped = 0u64;
        let mut unmapped = 0u64;
        for _ in 0..n_bin {
            let bin_id = read_u32_le(data, &mut pos)?;
            let n_chunk = read_u32_le(data, &mut pos)? as usize;
            let chunk_bytes = n_chunk
                .checked_mul(16)
                .ok_or_else(|| ScanError::Format("BAI chunk overflow".to_string()))?;
            if pos + chunk_bytes > data.len() {
                return Err(ScanError::Format("truncated BAI chunk table".to_string()));
            }
            if bin_id == BAI_META_BIN && n_chunk > 1 {
                let mut mpos = pos + 16; // skip chunk[0] (ref_beg, ref_end)
                mapped = read_u64_le(data, &mut mpos)?;
                unmapped = read_u64_le(data, &mut mpos)?;
            }
            pos += chunk_bytes;
        }
        let n_intv = read_u32_le(data, &mut pos)? as usize;
        let intv_bytes = n_intv
            .checked_mul(8)
            .ok_or_else(|| ScanError::Format("BAI linear index overflow".to_string()))?;
        if pos + intv_bytes > data.len() {
            return Err(ScanError::Format("truncated BAI linear index".to_string()));
        }
        pos += intv_bytes;
        per_ref.push((mapped, unmapped));
    }

    let n_no_coor = if pos + 8 <= data.len() {
        read_u64_le(data, &mut pos)?
    } else {
        0
    };
    Ok((per_ref, n_no_coor))
}

fn find_bai_path(bam_path: &Path, custom_idx: Option<&Path>) -> Option<PathBuf> {
    if let Some(idx) = custom_idx {
        return idx.is_file().then(|| idx.to_path_buf());
    }
    let bam_str = bam_path.to_str()?;

    // Preserve htslib's .csi-before-.bai precedence: if a .csi exists, fall back to upstream.
    let csi1 = PathBuf::from(format!("{bam_str}.csi"));
    if csi1.is_file() {
        return None;
    }
    if let Some(stem) = bam_str.strip_suffix(".bam") {
        let csi2 = PathBuf::from(format!("{stem}.csi"));
        if csi2.is_file() {
            return None;
        }
    }

    let bai1 = PathBuf::from(format!("{bam_str}.bai"));
    if bai1.is_file() {
        return Some(bai1);
    }
    if let Some(stem) = bam_str.strip_suffix(".bam") {
        let bai2 = PathBuf::from(format!("{stem}.bai"));
        if bai2.is_file() {
            return Some(bai2);
        }
    }
    None
}

pub fn idxstats_bam_path(
    bam_path: &Path,
    custom_idx: Option<&Path>,
) -> Result<IdxStatsResult, ScanError> {
    let bai_path = find_bai_path(bam_path, custom_idx)
        .ok_or_else(|| ScanError::NotBgzfBam("no local BAI index found".to_string()))?;

    let bai_bytes = std::fs::read(&bai_path).map_err(|e| ScanError::Io(e.to_string()))?;
    let (counts, n_no_coor) = parse_bai_stats(&bai_bytes)?;
    let refs = read_bam_refs_only(bam_path)?;

    if refs.len() != counts.len() {
        return Err(ScanError::Format(
            "BAM header n_ref does not match BAI n_ref".to_string(),
        ));
    }

    let rows = refs
        .into_iter()
        .zip(counts)
        .map(|((name, length), (mapped, unmapped))| IdxStatsRow {
            name,
            length,
            mapped,
            unmapped,
        })
        .collect();

    Ok(IdxStatsResult { rows, n_no_coor })
}

pub fn write_idxstats<W: Write>(res: &IdxStatsResult, mut out: W) -> std::io::Result<()> {
    for row in &res.rows {
        writeln!(
            out,
            "{}\t{}\t{}\t{}",
            row.name, row.length, row.mapped, row.unmapped
        )?;
    }
    writeln!(out, "*\t0\t0\t{}", res.n_no_coor)?;
    out.flush()
}
