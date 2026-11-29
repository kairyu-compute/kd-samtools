//! C-ABI FFI surface for CollieBAM 0.1.0rc1 (`colliebam-core`).
//!
//! Fast-path functions return:
//! - `0`: completed via Rust `libdeflater` fast path
//! - `-2` (`COLLIEBAM_FALLBACK`): unsupported input, flag, format, or error; caller runs unmodified upstream samtools 1.25
//! - `-1`: hard I/O error after output started (e.g., stdout write failure)

pub mod bgzf_scan;
pub mod flagstat;
pub mod idxstats;
pub mod memory_budget;
pub mod view_count;

use std::ffi::{c_char, CStr};
use std::io::BufWriter;
use std::path::Path;

use crate::flagstat::{flagstat_bam_path, CollieFlagstat};
use crate::idxstats::{idxstats_bam_path, write_idxstats};
use crate::memory_budget::{compute_sort_per_thread_bytes, BudgetError};
use crate::view_count::{view_count_bam_path, ViewCountFilter};

pub const COLLIEBAM_OK: i32 = 0;
pub const COLLIEBAM_ERR: i32 = -1;
pub const COLLIEBAM_FALLBACK: i32 = -2;
pub const COLLIEBAM_BUDGET_TOO_SMALL: i32 = -3;

fn force_upstream_enabled() -> bool {
    match std::env::var_os("COLLIEBAM_FORCE_UPSTREAM") {
        Some(v) => {
            let s = v.to_string_lossy();
            let trimmed = s.trim();
            !trimmed.is_empty() && trimmed != "0"
        }
        None => false,
    }
}

unsafe fn cstr_to_str<'a>(ptr: *const c_char) -> Option<&'a str> {
    if ptr.is_null() {
        return None;
    }
    CStr::from_ptr(ptr).to_str().ok()
}

fn is_local_candidate_path(s: &str) -> bool {
    !s.is_empty() && s != "-" && !s.contains("://")
}

#[no_mangle]
pub extern "C" fn colliebam_force_upstream() -> i32 {
    i32::from(force_upstream_enabled())
}

#[no_mangle]
pub unsafe extern "C" fn colliebam_flagstat_bam(
    path: *const c_char,
    extra_threads: i32,
    out: *mut CollieFlagstat,
) -> i32 {
    if force_upstream_enabled() || out.is_null() {
        return COLLIEBAM_FALLBACK;
    }
    let Some(path_str) = cstr_to_str(path) else {
        return COLLIEBAM_FALLBACK;
    };
    if !is_local_candidate_path(path_str) {
        return COLLIEBAM_FALLBACK;
    }
    match flagstat_bam_path(Path::new(path_str), extra_threads) {
        Ok(stats) => {
            *out = stats;
            COLLIEBAM_OK
        }
        Err(_) => COLLIEBAM_FALLBACK,
    }
}

#[no_mangle]
pub unsafe extern "C" fn colliebam_view_count_bam(
    path: *const c_char,
    extra_threads: i32,
    min_mapq: i32,
    flag_on: u32,
    flag_off: u32,
    flag_alloff: u32,
    flag_anyon: u32,
    out_count: *mut i64,
) -> i32 {
    if force_upstream_enabled() || out_count.is_null() {
        return COLLIEBAM_FALLBACK;
    }
    let Some(path_str) = cstr_to_str(path) else {
        return COLLIEBAM_FALLBACK;
    };
    if !is_local_candidate_path(path_str) {
        return COLLIEBAM_FALLBACK;
    }
    let filter = ViewCountFilter {
        min_mapq,
        flag_on,
        flag_off,
        flag_alloff,
        flag_anyon,
    };
    match view_count_bam_path(Path::new(path_str), extra_threads, filter) {
        Ok(cnt) => {
            *out_count = cnt;
            COLLIEBAM_OK
        }
        Err(_) => COLLIEBAM_FALLBACK,
    }
}

#[no_mangle]
pub unsafe extern "C" fn colliebam_idxstats_bam(
    bam_path: *const c_char,
    custom_idx_path: *const c_char,
) -> i32 {
    if force_upstream_enabled() {
        return COLLIEBAM_FALLBACK;
    }
    let Some(bam_str) = cstr_to_str(bam_path) else {
        return COLLIEBAM_FALLBACK;
    };
    if !is_local_candidate_path(bam_str) {
        return COLLIEBAM_FALLBACK;
    }
    let custom_opt = if custom_idx_path.is_null() {
        None
    } else {
        let Some(idx_str) = cstr_to_str(custom_idx_path) else {
            return COLLIEBAM_FALLBACK;
        };
        if !is_local_candidate_path(idx_str) {
            return COLLIEBAM_FALLBACK;
        }
        Some(Path::new(idx_str))
    };

    let Ok(res) = idxstats_bam_path(Path::new(bam_str), custom_opt) else {
        return COLLIEBAM_FALLBACK;
    };
    let stdout = std::io::stdout();
    let lock = stdout.lock();
    let writer = BufWriter::new(lock);
    match write_idxstats(&res, writer) {
        Ok(()) => COLLIEBAM_OK,
        Err(_) => COLLIEBAM_ERR,
    }
}

#[no_mangle]
pub unsafe extern "C" fn colliebam_compute_sort_mem_per_thread(
    budget_str: *const c_char,
    n_threads: i32,
    is_template_coord: i32,
    out_per_thread_bytes: *mut usize,
    out_total_budget_bytes: *mut u64,
) -> i32 {
    if out_per_thread_bytes.is_null() {
        return COLLIEBAM_ERR;
    }
    let Some(s) = cstr_to_str(budget_str) else {
        return COLLIEBAM_ERR;
    };
    match compute_sort_per_thread_bytes(s, n_threads, is_template_coord != 0) {
        Ok((per_thread, total)) => {
            *out_per_thread_bytes = per_thread;
            if !out_total_budget_bytes.is_null() {
                *out_total_budget_bytes = total;
            }
            COLLIEBAM_OK
        }
        Err(BudgetError::TooSmall { .. }) => COLLIEBAM_BUDGET_TOO_SMALL,
        Err(BudgetError::InvalidSyntax(_)) => COLLIEBAM_ERR,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf_scan::{read_bam_refs_only, BamCoreScanner};
    use crate::flagstat::{
        CollieFlagstat, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL,
        BAM_FREAD1, BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
    };
    use crate::idxstats::parse_bai_stats;
    use crate::memory_budget::{
        compute_sort_per_thread_bytes, parse_memory_size, MIN_SORT_PER_THREAD_BYTES,
    };
    use libdeflater::{CompressionLvl, Compressor, Crc};
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    const BGZF_EOF_MARKER: [u8; 28] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];

    fn make_bgzf_block(raw: &[u8]) -> Vec<u8> {
        let mut comp = Compressor::new(CompressionLvl::default());
        let mut cbuf = vec![0u8; comp.deflate_compress_bound(raw.len()).max(64)];
        let clen = comp.deflate_compress(raw, &mut cbuf).unwrap();
        let bsize = 18 + clen + 8;
        let bsize_m1 = (bsize - 1) as u16;
        let mut crc = Crc::new();
        crc.update(raw);
        let mut out = Vec::with_capacity(bsize);
        out.extend_from_slice(&[
            0x1f,
            0x8b,
            0x08,
            0x04,
            0x00,
            0x00,
            0x00,
            0x00,
            0x00,
            0xff,
            0x06,
            0x00,
            b'B',
            b'C',
            0x02,
            0x00,
            (bsize_m1 & 0xff) as u8,
            (bsize_m1 >> 8) as u8,
        ]);
        out.extend_from_slice(&cbuf[..clen]);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(raw.len() as u32).to_le_bytes());
        out
    }

    fn encode_bam_header(refs: &[(&str, u32)]) -> Vec<u8> {
        let mut out = Vec::new();
        let text = b"@HD\tVN:1.6\tSO:coordinate\n";
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(text.len() as u32).to_le_bytes());
        out.extend_from_slice(text);
        out.extend_from_slice(&(refs.len() as u32).to_le_bytes());
        for (name, len) in refs {
            out.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
            out.extend_from_slice(name.as_bytes());
            out.push(0);
            out.extend_from_slice(&len.to_le_bytes());
        }
        out
    }

    fn encode_bam_record(tid: i32, mtid: i32, mapq: u8, flag: u16, seq_len: usize) -> Vec<u8> {
        let qname = b"r1\0";
        let cigar_bytes = 4usize; // 1 CIGAR op
        let seq_bytes = (seq_len + 1) / 2;
        let qual_bytes = seq_len;
        let block_size = (32 + qname.len() + cigar_bytes + seq_bytes + qual_bytes) as u32;
        let mut out = Vec::with_capacity(4 + block_size as usize);
        out.extend_from_slice(&block_size.to_le_bytes());
        out.extend_from_slice(&tid.to_le_bytes());
        out.extend_from_slice(&100i32.to_le_bytes()); // pos
        out.push(qname.len() as u8);
        out.push(mapq);
        out.extend_from_slice(&4680u16.to_le_bytes()); // bin
        out.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        out.extend_from_slice(&flag.to_le_bytes());
        out.extend_from_slice(&(seq_len as i32).to_le_bytes());
        out.extend_from_slice(&mtid.to_le_bytes());
        out.extend_from_slice(&200i32.to_le_bytes()); // mpos
        out.extend_from_slice(&0i32.to_le_bytes()); // tlen
        out.extend_from_slice(qname);
        out.extend_from_slice(&((seq_len as u32) << 4).to_le_bytes()); // M op
        out.resize(out.len() + seq_bytes, 0x11);
        out.resize(out.len() + qual_bytes, 30);
        out
    }

    fn temp_path(tag: &str) -> std::path::PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!(
            "colliebam_test_{tag}_{}_{nanos}",
            std::process::id()
        ))
    }

    #[test]
    fn memory_size_parser_handles_iec_si_and_fractional() {
        assert_eq!(parse_memory_size("512M").unwrap(), 512 * 1024 * 1024);
        assert_eq!(parse_memory_size("512MiB").unwrap(), 512 * 1024 * 1024);
        assert_eq!(parse_memory_size("2G").unwrap(), 2 * 1024 * 1024 * 1024);
        assert_eq!(parse_memory_size("4GiB").unwrap(), 4 * 1024 * 1024 * 1024);
        assert_eq!(
            parse_memory_size("1.5G").unwrap(),
            (1.5 * 1024.0 * 1024.0 * 1024.0) as u64
        );
        assert_eq!(parse_memory_size("1024K").unwrap(), 1024 * 1024);
        assert_eq!(parse_memory_size("10485760").unwrap(), 10_485_760);
        assert!(parse_memory_size("").is_err());
        assert!(parse_memory_size("0M").is_err());
        assert!(parse_memory_size("-512M").is_err());
        assert!(parse_memory_size("512X").is_err());
    }

    #[test]
    fn memory_budget_scales_safely_for_8_16_32_gib_tiers() {
        // 512M across 4 threads must keep bam_mem + overhead well below 512 MiB
        let (per_4, total_512) = compute_sort_per_thread_bytes("512M", 4, false).unwrap();
        assert_eq!(total_512, 512 << 20);
        assert!(per_4 >= MIN_SORT_PER_THREAD_BYTES);
        assert!((per_4 as u64) * 4 < 360 << 20);

        // 4GiB across 8 threads must be much lower than stock 768M/thread (6 GiB raw)
        let (per_8, total_4g) = compute_sort_per_thread_bytes("4GiB", 8, false).unwrap();
        assert_eq!(total_4g, 4 << 30);
        assert!((per_8 as u64) * 8 < 3 << 30);

        // Template-coordinate reserves larger overhead than standard coordinate sort
        let (per_tc, _) = compute_sort_per_thread_bytes("2G", 4, true).unwrap();
        let (per_std, _) = compute_sort_per_thread_bytes("2G", 4, false).unwrap();
        assert!(per_tc < per_std);

        // Tiny budget rejected cleanly
        assert!(matches!(
            compute_sort_per_thread_bytes("1M", 4, false),
            Err(BudgetError::TooSmall { .. })
        ));
    }

    #[test]
    fn flagstat_matches_every_counter_including_straddling_and_ultralong_records() {
        let mut raw = encode_bam_header(&[("chr1", 10_000), ("chr2", 8_000)]);
        // 1. Primary paired proper pair R1 same chr (QC-pass)
        raw.extend_from_slice(&encode_bam_record(
            0,
            0,
            60,
            BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FREAD1,
            100,
        ));
        // 2. Primary paired diff chr mapQ=5 R2 + dup (QC-pass)
        raw.extend_from_slice(&encode_bam_record(
            0,
            1,
            5,
            BAM_FPAIRED | BAM_FREAD2 | BAM_FDUP,
            100,
        ));
        // 3. Primary paired diff chr mapQ=4 (QC-pass)
        raw.extend_from_slice(&encode_bam_record(0, 1, 4, BAM_FPAIRED | BAM_FREAD1, 100));
        // 4. Primary paired singleton (mate unmapped, self mapped)
        raw.extend_from_slice(&encode_bam_record(
            0,
            -1,
            30,
            BAM_FPAIRED | BAM_FMUNMAP | BAM_FREAD1,
            100,
        ));
        // 5. Primary paired unmapped with PROPER_PAIR bit set (must NOT count in n_pair_good)
        raw.extend_from_slice(&encode_bam_record(
            -1,
            -1,
            0,
            BAM_FPAIRED | BAM_FPROPER_PAIR | BAM_FUNMAP | BAM_FMUNMAP | BAM_FREAD2,
            100,
        ));
        // 6. Secondary + supplementary + dup (secondary wins over supplementary in samtools)
        raw.extend_from_slice(&encode_bam_record(
            0,
            0,
            20,
            BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP,
            100,
        ));
        // 7. Supplementary QC-fail mapped, ultra-long record > 65 KiB spanning multiple BGZF blocks
        raw.extend_from_slice(&encode_bam_record(
            1,
            1,
            60,
            BAM_FSUPPLEMENTARY | BAM_FQCFAIL,
            50_000,
        ));

        // Split into intentionally tiny BGZF blocks (13 bytes, 23 bytes, 1024 bytes, etc.)
        // to stress every boundary-straddling transition in BamCoreScanner!
        let mut bgzf = Vec::new();
        let mut offset = 0usize;
        let sizes = [13, 19, 7, 31, 4096, 17, 32768, 65000];
        let mut si = 0usize;
        while offset < raw.len() {
            let take = sizes[si % sizes.len()].min(raw.len() - offset);
            bgzf.extend_from_slice(&make_bgzf_block(&raw[offset..offset + take]));
            offset += take;
            si += 1;
        }
        bgzf.extend_from_slice(&BGZF_EOF_MARKER);

        let bam_path = temp_path("flagstat_rich.bam");
        fs::write(&bam_path, &bgzf).unwrap();

        let st_1 = flagstat_bam_path(&bam_path, 0).unwrap();
        let st_4 = flagstat_bam_path(&bam_path, 4).unwrap();
        assert_eq!(st_1, st_4);

        assert_eq!(st_1.n_reads, [6, 1]);
        assert_eq!(st_1.n_primary, [5, 0]);
        assert_eq!(st_1.n_secondary, [1, 0]);
        assert_eq!(st_1.n_supp, [0, 1]);
        assert_eq!(st_1.n_dup, [2, 0]);
        assert_eq!(st_1.n_pdup, [1, 0]);
        assert_eq!(st_1.n_mapped, [5, 1]);
        assert_eq!(st_1.n_pmapped, [4, 0]);
        assert_eq!(st_1.n_pair_all, [5, 0]);
        assert_eq!(st_1.n_read1, [3, 0]);
        assert_eq!(st_1.n_read2, [2, 0]);
        assert_eq!(st_1.n_pair_good, [1, 0]);
        assert_eq!(st_1.n_pair_map, [3, 0]);
        assert_eq!(st_1.n_sgltn, [1, 0]);
        assert_eq!(st_1.n_diffchr, [2, 0]);
        assert_eq!(st_1.n_diffhigh, [1, 0]);

        // View-count filter checks on the same straddling BAM
        let all_cnt = view_count_bam_path(
            &bam_path,
            4,
            ViewCountFilter {
                min_mapq: 0,
                flag_on: 0,
                flag_off: 0,
                flag_alloff: 0,
                flag_anyon: 0,
            },
        )
        .unwrap();
        assert_eq!(all_cnt, 7);

        // -F 1796 (UNMAP|SECONDARY|QCFAIL|DUP) -q 20: keeps rec 1 (60) and rec 4 (30), excludes rec 2(dup),3(mapq4),5(unmap),6(sec+dup),7(qcfail)
        let filt_cnt = view_count_bam_path(
            &bam_path,
            4,
            ViewCountFilter {
                min_mapq: 20,
                flag_on: 0,
                flag_off: 1796,
                flag_alloff: 0,
                flag_anyon: 0,
            },
        )
        .unwrap();
        assert_eq!(filt_cnt, 2);

        // -f 0x1 -G 0x42 (exclude records having BOTH proper_pair 0x2 AND read1 0x40 -> excludes rec 1 only among paired)
        let g_cnt = view_count_bam_path(
            &bam_path,
            2,
            ViewCountFilter {
                min_mapq: 0,
                flag_on: BAM_FPAIRED as u32,
                flag_off: 0,
                flag_alloff: (BAM_FPROPER_PAIR | BAM_FREAD1) as u32,
                flag_anyon: 0,
            },
        )
        .unwrap();
        assert_eq!(g_cnt, 4);

        let refs = read_bam_refs_only(&bam_path).unwrap();
        assert_eq!(
            refs,
            vec![("chr1".to_string(), 10_000), ("chr2".to_string(), 8_000)]
        );

        let _ = fs::remove_file(&bam_path);
    }

    #[test]
    fn bai_parser_extracts_meta_bin_and_unplaced_counts() {
        let mut bai = Vec::new();
        bai.extend_from_slice(b"BAI\x01");
        bai.extend_from_slice(&2u32.to_le_bytes()); // n_ref = 2

        // ref 0: 2 bins (regular bin 4680 + meta bin 37450)
        bai.extend_from_slice(&2u32.to_le_bytes());
        bai.extend_from_slice(&4680u32.to_le_bytes());
        bai.extend_from_slice(&1u32.to_le_bytes());
        bai.extend_from_slice(&100u64.to_le_bytes());
        bai.extend_from_slice(&200u64.to_le_bytes());
        bai.extend_from_slice(&37450u32.to_le_bytes());
        bai.extend_from_slice(&2u32.to_le_bytes());
        bai.extend_from_slice(&0u64.to_le_bytes());
        bai.extend_from_slice(&500u64.to_le_bytes());
        bai.extend_from_slice(&1234u64.to_le_bytes()); // mapped
        bai.extend_from_slice(&56u64.to_le_bytes()); // unmapped
        bai.extend_from_slice(&1u32.to_le_bytes()); // n_intv
        bai.extend_from_slice(&100u64.to_le_bytes());

        // ref 1: 0 bins, 0 intervals
        bai.extend_from_slice(&0u32.to_le_bytes());
        bai.extend_from_slice(&0u32.to_le_bytes());

        // trailing n_no_coor
        bai.extend_from_slice(&99u64.to_le_bytes());

        let (counts, n_no_coor) = parse_bai_stats(&bai).unwrap();
        assert_eq!(counts, vec![(1234, 56), (0, 0)]);
        assert_eq!(n_no_coor, 99);
    }

    #[test]
    fn scanner_rejects_truncated_and_non_bam_streams() {
        let mut scanner = BamCoreScanner::new();
        let mut st = CollieFlagstat::default();
        assert!(scanner.feed(b"@HD\tVN:1.6\n", &mut st).is_err());

        let mut scanner2 = BamCoreScanner::new();
        let mut raw = encode_bam_header(&[("chr1", 1000)]);
        raw.extend_from_slice(&encode_bam_record(0, 0, 60, 0, 50));
        // Truncate 5 bytes off the end of the record
        raw.truncate(raw.len() - 5);
        scanner2.feed(&raw, &mut st).unwrap();
        assert!(scanner2.finish().is_err());

        // Empty BAM (header only, 0 records) is valid
        let mut scanner3 = BamCoreScanner::new();
        let hdr_only = encode_bam_header(&[]);
        let mut st3 = CollieFlagstat::default();
        scanner3.feed(&hdr_only, &mut st3).unwrap();
        scanner3.finish().unwrap();
        assert_eq!(st3.n_reads, [0, 0]);
    }
}
