//! Zero-copy buffered BGZF reader, parallel libdeflater block decompressor,
//! and 36-byte BAM core header state-machine scanner.

use std::cell::RefCell;
use std::fs::File;
use std::io::Read;
use std::path::Path;

use libdeflater::Decompressor;
use rayon::prelude::*;

thread_local! {
    static TL_DECOMP: RefCell<Decompressor> = RefCell::new(Decompressor::new());
}

pub const MAX_BGZF_UNCOMPRESSED: usize = 65_536;
const RAW_BUF_SINGLE_BYTES: usize = 512 * 1024;
const RAW_BUF_MULTI_BYTES: usize = 2 * 1024 * 1024;

#[derive(Debug, Clone)]
pub enum ScanError {
    NotLocalRegularFile,
    NotBgzfBam(String),
    Io(String),
    Format(String),
}

pub trait BamCoreVisitor {
    fn on_record(&mut self, tid: i32, mtid: i32, mapq: u8, flag: u16);
}

#[derive(Clone, Copy)]
struct RawBlockMeta {
    comp_start: usize,
    comp_end: usize,
    isize_hint: usize,
}

/// Read up to `buf.len()` bytes handling EINTR until buffer fills or EOF.
fn read_fill(file: &mut File, buf: &mut [u8]) -> Result<usize, ScanError> {
    let mut got = 0usize;
    while got < buf.len() {
        match file.read(&mut buf[got..]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(ScanError::Io(format!("read error: {e}"))),
        }
    }
    Ok(got)
}

/// Inspect a single BGZF block starting at `slice[0..]`.
/// Returns:
/// - `Ok(Some((bsize, isize_hint)))` if a full BGZF block is present in `slice`.
/// - `Ok(None)` if `slice` needs more bytes from the file to complete the block.
/// - `Err(...)` if the header is not a valid BGZF block.
#[inline]
fn parse_bgzf_block_meta(slice: &[u8]) -> Result<Option<(usize, usize)>, ScanError> {
    if slice.len() < 18 {
        return Ok(None);
    }
    if slice[0] != 0x1f || slice[1] != 0x8b || slice[2] != 0x08 || (slice[3] & 0x04) == 0 {
        return Err(ScanError::NotBgzfBam(
            "input does not start with valid BGZF gzip header".to_string(),
        ));
    }
    let xlen = u16::from_le_bytes([slice[10], slice[11]]) as usize;
    let extra_end = 12 + xlen;
    if slice.len() < extra_end {
        return Ok(None);
    }

    let bsize: usize = if xlen == 6
        && slice[12] == b'B'
        && slice[13] == b'C'
        && slice[14] == 2
        && slice[15] == 0
    {
        (u16::from_le_bytes([slice[16], slice[17]]) as usize) + 1
    } else {
        let mut found = None;
        let mut p = 12usize;
        while p + 4 <= extra_end {
            let si1 = slice[p];
            let si2 = slice[p + 1];
            let slen = u16::from_le_bytes([slice[p + 2], slice[p + 3]]) as usize;
            if si1 == b'B' && si2 == b'C' && slen == 2 && p + 6 <= extra_end {
                found = Some((u16::from_le_bytes([slice[p + 4], slice[p + 5]]) as usize) + 1);
                break;
            }
            p += 4 + slen;
        }
        found.ok_or_else(|| {
            ScanError::NotBgzfBam("missing BGZF BC extra subfield".to_string())
        })?
    };

    if bsize < extra_end + 8 || bsize < 26 || bsize > MAX_BGZF_UNCOMPRESSED {
        return Err(ScanError::Format(format!("invalid BGZF BSIZE {bsize}")));
    }
    if slice.len() < bsize {
        return Ok(None);
    }

    let isize_hint = u32::from_le_bytes([
        slice[bsize - 4],
        slice[bsize - 3],
        slice[bsize - 2],
        slice[bsize - 1],
    ]) as usize;
    if isize_hint > MAX_BGZF_UNCOMPRESSED {
        return Err(ScanError::Format(format!(
            "invalid BGZF ISIZE {isize_hint}"
        )));
    }
    Ok(Some((bsize, isize_hint)))
}

#[inline]
pub(crate) fn decompress_bgzf_block_into(
    decomp: &mut Decompressor,
    comp: &[u8],
    isize_hint: usize,
    out_buf: &mut Vec<u8>,
) -> Result<usize, ScanError> {
    if isize_hint == 0 {
        let mut dummy = [0u8; 8];
        let actual = decomp
            .gzip_decompress(comp, &mut dummy)
            .map_err(|e| ScanError::Format(format!("BGZF inflate error: {e:?}")))?;
        if actual > 0 {
            if out_buf.len() < actual {
                out_buf.resize(actual, 0);
            }
            out_buf[..actual].copy_from_slice(&dummy[..actual]);
        }
        return Ok(actual);
    }
    if out_buf.len() < isize_hint {
        out_buf.resize(MAX_BGZF_UNCOMPRESSED, 0);
    }
    decomp
        .gzip_decompress(comp, &mut out_buf[..isize_hint])
        .map_err(|e| ScanError::Format(format!("BGZF inflate error: {e:?}")))
}

#[inline]
pub(crate) fn decompress_bgzf_block(
    decomp: &mut Decompressor,
    comp: &[u8],
    isize_hint: usize,
    out: &mut Vec<u8>,
) -> Result<(), ScanError> {
    let actual = decompress_bgzf_block_into(decomp, comp, isize_hint, out)?;
    out.truncate(actual);
    Ok(())
}

/// Convert samtools `-@` (additional threads) into effective worker count.
/// `-@ 0` -> 1 thread (no Rayon pool spawned).
/// `-@ N` (N >= 1) -> N + 1 threads (matches samtools 1 main + N worker threads, capped at 64).
#[inline]
pub fn effective_threads(extra_threads: i32) -> usize {
    if extra_threads <= 0 {
        1
    } else {
        ((extra_threads as usize).saturating_add(1)).clamp(2, 64)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ScannerState {
    HeaderMagic,
    SkipHeaderText { rem: usize },
    HeaderNRef,
    RefNameLen { refs_left: u32 },
    SkipRefBody { rem: usize, refs_left: u32 },
    RecordHeader,
    SkipPayload { rem: usize },
}

/// Byte-stream state machine that skips the BAM header and variable record payloads
/// without copying seq/qual/CIGAR/aux, reading only the 36-byte record header.
pub struct BamCoreScanner {
    state: ScannerState,
    buf: [u8; 36],
    buf_len: usize,
}

impl BamCoreScanner {
    pub fn new() -> Self {
        Self {
            state: ScannerState::HeaderMagic,
            buf: [0u8; 36],
            buf_len: 0,
        }
    }

    #[inline]
    fn collect(&mut self, chunk: &[u8], pos: &mut usize, target: usize) -> bool {
        let need = target - self.buf_len;
        let avail = chunk.len() - *pos;
        let take = need.min(avail);
        self.buf[self.buf_len..self.buf_len + take]
            .copy_from_slice(&chunk[*pos..*pos + take]);
        self.buf_len += take;
        *pos += take;
        self.buf_len == target
    }

    #[inline(always)]
    fn dispatch_core<V: BamCoreVisitor>(
        hdr36: &[u8],
        visitor: &mut V,
    ) -> Result<usize, ScanError> {
        let block_size = u32::from_le_bytes([hdr36[0], hdr36[1], hdr36[2], hdr36[3]]) as usize;
        if block_size < 32 {
            return Err(ScanError::Format("BAM record block_size < 32".to_string()));
        }
        let core = &hdr36[4..36];
        let l_qname = core[8] as u64;
        let n_cigar = u16::from_le_bytes([core[12], core[13]]) as u64;
        let l_qseq_i32 = i32::from_le_bytes([core[16], core[17], core[18], core[19]]);
        if l_qname < 1 || l_qseq_i32 < 0 {
            return Err(ScanError::Format("invalid BAM core lengths".to_string()));
        }
        let l_qseq = l_qseq_i32 as u64;
        let payload_len = (block_size - 32) as u64;
        let min_payload = (n_cigar << 2)
            .saturating_add(l_qname)
            .saturating_add((l_qseq + 1) >> 1)
            .saturating_add(l_qseq);
        if min_payload > payload_len {
            return Err(ScanError::Format(
                "BAM record payload smaller than declared fields".to_string(),
            ));
        }

        let tid = i32::from_le_bytes([core[0], core[1], core[2], core[3]]);
        let mapq = core[9];
        let flag = u16::from_le_bytes([core[14], core[15]]);
        let mtid = i32::from_le_bytes([core[20], core[21], core[22], core[23]]);
        visitor.on_record(tid, mtid, mapq, flag);
        Ok(block_size - 32)
    }

    #[inline]
    pub fn feed<V: BamCoreVisitor>(
        &mut self,
        chunk: &[u8],
        visitor: &mut V,
    ) -> Result<(), ScanError> {
        let mut pos = 0usize;
        let len = chunk.len();

        while pos < len {
            match self.state {
                ScannerState::RecordHeader => {
                    if self.buf_len == 0 {
                        // Tight zero-copy inner loop over records inside this block.
                        while pos + 36 <= len {
                            let payload_rem =
                                Self::dispatch_core(&chunk[pos..pos + 36], visitor)?;
                            pos += 36;
                            if pos + payload_rem <= len {
                                pos += payload_rem;
                            } else {
                                let left = payload_rem - (len - pos);
                                self.state = ScannerState::SkipPayload { rem: left };
                                pos = len;
                                break;
                            }
                        }
                        if pos < len && self.state == ScannerState::RecordHeader {
                            let tail = len - pos;
                            self.buf[..tail].copy_from_slice(&chunk[pos..len]);
                            self.buf_len = tail;
                            pos = len;
                        }
                    } else if self.collect(chunk, &mut pos, 36) {
                        let hdr = self.buf;
                        self.buf_len = 0;
                        let payload_rem = Self::dispatch_core(&hdr, visitor)?;
                        if payload_rem > 0 {
                            self.state = ScannerState::SkipPayload { rem: payload_rem };
                        }
                    }
                }
                ScannerState::SkipPayload { rem } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        self.state = ScannerState::RecordHeader;
                    } else {
                        self.state = ScannerState::SkipPayload { rem: rem - avail };
                        pos = len;
                    }
                }
                ScannerState::HeaderMagic => {
                    if self.collect(chunk, &mut pos, 8) {
                        if &self.buf[0..4] != b"BAM\x01" {
                            return Err(ScanError::NotBgzfBam(
                                "decompressed stream lacks BAM\\x01 magic".to_string(),
                            ));
                        }
                        let l_text = u32::from_le_bytes([
                            self.buf[4],
                            self.buf[5],
                            self.buf[6],
                            self.buf[7],
                        ]) as usize;
                        self.buf_len = 0;
                        if l_text == 0 {
                            self.state = ScannerState::HeaderNRef;
                        } else {
                            self.state = ScannerState::SkipHeaderText { rem: l_text };
                        }
                    }
                }
                ScannerState::SkipHeaderText { rem } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        self.state = ScannerState::HeaderNRef;
                    } else {
                        self.state = ScannerState::SkipHeaderText { rem: rem - avail };
                        pos = len;
                    }
                }
                ScannerState::HeaderNRef => {
                    if self.collect(chunk, &mut pos, 4) {
                        let n_ref = u32::from_le_bytes([
                            self.buf[0],
                            self.buf[1],
                            self.buf[2],
                            self.buf[3],
                        ]);
                        self.buf_len = 0;
                        if n_ref == 0 {
                            self.state = ScannerState::RecordHeader;
                        } else {
                            self.state = ScannerState::RefNameLen { refs_left: n_ref };
                        }
                    }
                }
                ScannerState::RefNameLen { refs_left } => {
                    if self.collect(chunk, &mut pos, 4) {
                        let l_name = u32::from_le_bytes([
                            self.buf[0],
                            self.buf[1],
                            self.buf[2],
                            self.buf[3],
                        ]) as usize;
                        self.buf_len = 0;
                        let body_bytes = l_name
                            .checked_add(4)
                            .ok_or_else(|| ScanError::Format("l_name overflow".to_string()))?;
                        self.state = ScannerState::SkipRefBody {
                            rem: body_bytes,
                            refs_left,
                        };
                    }
                }
                ScannerState::SkipRefBody { rem, refs_left } => {
                    let avail = len - pos;
                    if avail >= rem {
                        pos += rem;
                        let next_left = refs_left - 1;
                        if next_left == 0 {
                            self.state = ScannerState::RecordHeader;
                        } else {
                            self.state = ScannerState::RefNameLen {
                                refs_left: next_left,
                            };
                        }
                    } else {
                        self.state = ScannerState::SkipRefBody {
                            rem: rem - avail,
                            refs_left,
                        };
                        pos = len;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn finish(&self) -> Result<(), ScanError> {
        if self.state == ScannerState::RecordHeader && self.buf_len == 0 {
            Ok(())
        } else {
            Err(ScanError::Format(
                "truncated BAM stream before record boundary".to_string(),
            ))
        }
    }
}

/// Stream a local BGZF-compressed BAM file and invoke `visitor` on every alignment record's
/// 32-byte core fields without copying sequence, quality, CIGAR, or auxiliary tags.
pub fn scan_bam_file<V: BamCoreVisitor>(
    path: &Path,
    extra_threads: i32,
    visitor: &mut V,
) -> Result<(), ScanError> {
    let file_meta = std::fs::metadata(path).map_err(|_| ScanError::NotLocalRegularFile)?;
    if !file_meta.is_file() || file_meta.len() < 26 {
        return Err(ScanError::NotLocalRegularFile);
    }
    let mut file = File::open(path).map_err(|e| ScanError::Io(e.to_string()))?;

    let n_threads = effective_threads(extra_threads);
    let pool = if n_threads > 1 {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n_threads)
                .build()
                .map_err(|e| ScanError::Io(format!("rayon pool init failed: {e}")))?,
        )
    } else {
        None
    };

    let raw_cap = if pool.is_some() {
        RAW_BUF_MULTI_BYTES
    } else {
        RAW_BUF_SINGLE_BYTES
    };
    let mut raw_buf = vec![0u8; raw_cap];
    let mut raw_cursor = 0usize;
    let mut raw_valid = 0usize;
    let mut eof = false;

    let max_batch_blocks = if pool.is_some() {
        (n_threads * 32).clamp(64, 160)
    } else {
        64
    };
    let mut raw_meta: Vec<RawBlockMeta> = Vec::with_capacity(max_batch_blocks);
    let mut decomp_blocks: Vec<(Vec<u8>, usize)> = Vec::new();
    let mut single_decomp = Decompressor::new();
    let mut single_out = vec![0u8; MAX_BGZF_UNCOMPRESSED];
    let mut scanner = BamCoreScanner::new();
    let mut saw_any_block = false;

    loop {
        // Top up raw_buf when remaining buffered compressed bytes fall below half capacity.
        if !eof && (raw_valid - raw_cursor) < (raw_buf.len() / 2) {
            let tail = raw_valid - raw_cursor;
            if tail > 0 && raw_cursor > 0 {
                raw_buf.copy_within(raw_cursor..raw_valid, 0);
            }
            raw_valid = tail;
            raw_cursor = 0;
            let n = read_fill(&mut file, &mut raw_buf[raw_valid..])?;
            if n == 0 {
                eof = true;
            } else {
                raw_valid += n;
            }
        }

        if raw_cursor == raw_valid {
            break;
        }

        raw_meta.clear();
        let mut scan_pos = raw_cursor;
        while scan_pos < raw_valid && raw_meta.len() < max_batch_blocks {
            match parse_bgzf_block_meta(&raw_buf[scan_pos..raw_valid])? {
                Some((bsize, isize_hint)) => {
                    raw_meta.push(RawBlockMeta {
                        comp_start: scan_pos,
                        comp_end: scan_pos + bsize,
                        isize_hint,
                    });
                    scan_pos += bsize;
                }
                None => break,
            }
        }

        if raw_meta.is_empty() {
            if eof {
                return Err(ScanError::Format(
                    "trailing truncated BGZF block at EOF".to_string(),
                ));
            }
            let tail = raw_valid - raw_cursor;
            if tail > 0 && raw_cursor > 0 {
                raw_buf.copy_within(raw_cursor..raw_valid, 0);
            }
            raw_valid = tail;
            raw_cursor = 0;
            if raw_valid == raw_buf.len() {
                raw_buf.resize(raw_buf.len() + MAX_BGZF_UNCOMPRESSED, 0);
            }
            let n = read_fill(&mut file, &mut raw_buf[raw_valid..])?;
            if n == 0 {
                eof = true;
            } else {
                raw_valid += n;
            }
            continue;
        }
        saw_any_block = true;

        if let Some(ref tp) = pool {
            let n_blocks = raw_meta.len();
            if n_blocks == 1 {
                let m = raw_meta[0];
                let actual = decompress_bgzf_block_into(
                    &mut single_decomp,
                    &raw_buf[m.comp_start..m.comp_end],
                    m.isize_hint,
                    &mut single_out,
                )?;
                if actual > 0 {
                    scanner.feed(&single_out[..actual], visitor)?;
                }
            } else {
                while decomp_blocks.len() < n_blocks {
                    decomp_blocks.push((vec![0u8; MAX_BGZF_UNCOMPRESSED], 0));
                }
                let raw_slice = &raw_buf[..scan_pos];
                let metas = &raw_meta[..n_blocks];
                let out_slice = &mut decomp_blocks[..n_blocks];
                let chunk_sz = ((n_blocks + n_threads - 1) / n_threads).max(1);
                let res: Result<(), ScanError> = tp.install(|| {
                    out_slice
                        .par_chunks_mut(chunk_sz)
                        .enumerate()
                        .try_for_each(|(chunk_idx, out_chunk)| {
                            let base = chunk_idx * chunk_sz;
                            TL_DECOMP.with(|cell| {
                                let mut decomp = cell.borrow_mut();
                                for (j, (buf, actual_len)) in out_chunk.iter_mut().enumerate() {
                                    let m = metas[base + j];
                                    let n = decompress_bgzf_block_into(
                                        &mut decomp,
                                        &raw_slice[m.comp_start..m.comp_end],
                                        m.isize_hint,
                                        buf,
                                    )?;
                                    *actual_len = n;
                                }
                                Ok(())
                            })
                        })
                });
                res?;
                for (buf, actual_len) in out_slice.iter() {
                    if *actual_len > 0 {
                        scanner.feed(&buf[..*actual_len], visitor)?;
                    }
                }
            }
        } else {
            for &m in &raw_meta {
                let actual = decompress_bgzf_block_into(
                    &mut single_decomp,
                    &raw_buf[m.comp_start..m.comp_end],
                    m.isize_hint,
                    &mut single_out,
                )?;
                if actual > 0 {
                    scanner.feed(&single_out[..actual], visitor)?;
                }
            }
        }

        raw_cursor = scan_pos;
        if raw_cursor == raw_valid {
            raw_cursor = 0;
            raw_valid = 0;
        }
    }

    if !saw_any_block {
        return Err(ScanError::Format("empty BGZF input".to_string()));
    }
    scanner.finish()
}

/// Read only the BAM header reference dictionary (`Vec<(String, u32)>`) from the
/// start of a local BGZF-compressed BAM file without decompressing alignment records.
pub fn read_bam_refs_only(path: &Path) -> Result<Vec<(String, u32)>, ScanError> {
    let file_meta = std::fs::metadata(path).map_err(|_| ScanError::NotLocalRegularFile)?;
    if !file_meta.is_file() || file_meta.len() < 26 {
        return Err(ScanError::NotLocalRegularFile);
    }
    let mut file = File::open(path).map_err(|e| ScanError::Io(e.to_string()))?;

    let mut raw_buf = vec![0u8; 256 * 1024];
    let mut raw_valid = 0usize;
    let mut raw_cursor = 0usize;
    let mut eof = false;

    let mut decomp = Decompressor::new();
    let mut plain = Vec::with_capacity(MAX_BGZF_UNCOMPRESSED * 2);
    let mut plain_pos = 0usize;

    let ensure_plain = |needed: usize,
                        file: &mut File,
                        raw_buf: &mut Vec<u8>,
                        raw_valid: &mut usize,
                        raw_cursor: &mut usize,
                        eof: &mut bool,
                        decomp: &mut Decompressor,
                        plain: &mut Vec<u8>,
                        plain_pos: &mut usize|
     -> Result<(), ScanError> {
        while plain.len() - *plain_pos < needed {
            // Compact consumed prefix before growing
            if *plain_pos > 0 && *plain_pos >= plain.len() / 2 {
                plain.drain(..*plain_pos);
                *plain_pos = 0;
            }
            loop {
                if *raw_cursor < *raw_valid {
                    match parse_bgzf_block_meta(&raw_buf[*raw_cursor..*raw_valid])? {
                        Some((bsize, isize_hint)) => {
                            let mut blk = Vec::with_capacity(isize_hint);
                            decompress_bgzf_block(
                                decomp,
                                &raw_buf[*raw_cursor..*raw_cursor + bsize],
                                isize_hint,
                                &mut blk,
                            )?;
                            *raw_cursor += bsize;
                            if !blk.is_empty() {
                                plain.extend_from_slice(&blk);
                                break;
                            }
                            continue;
                        }
                        None => {}
                    }
                }
                if *eof {
                    return Err(ScanError::Format("truncated BAM header".to_string()));
                }
                let tail = *raw_valid - *raw_cursor;
                if tail > 0 && *raw_cursor > 0 {
                    raw_buf.copy_within(*raw_cursor..*raw_valid, 0);
                }
                *raw_valid = tail;
                *raw_cursor = 0;
                if *raw_valid == raw_buf.len() {
                    raw_buf.resize(raw_buf.len() + MAX_BGZF_UNCOMPRESSED, 0);
                }
                let n = read_fill(file, &mut raw_buf[*raw_valid..])?;
                if n == 0 {
                    *eof = true;
                } else {
                    *raw_valid += n;
                }
            }
        }
        Ok(())
    };

    ensure_plain(
        8,
        &mut file,
        &mut raw_buf,
        &mut raw_valid,
        &mut raw_cursor,
        &mut eof,
        &mut decomp,
        &mut plain,
        &mut plain_pos,
    )?;
    if &plain[plain_pos..plain_pos + 4] != b"BAM\x01" {
        return Err(ScanError::NotBgzfBam("missing BAM\\x01 magic".to_string()));
    }
    let l_text = u32::from_le_bytes([
        plain[plain_pos + 4],
        plain[plain_pos + 5],
        plain[plain_pos + 6],
        plain[plain_pos + 7],
    ]) as usize;
    plain_pos += 8;

    // Skip l_text bytes of SAM header text
    let mut skip = l_text;
    while skip > 0 {
        let avail = plain.len() - plain_pos;
        if avail >= skip {
            plain_pos += skip;
            skip = 0;
        } else {
            skip -= avail;
            plain.clear();
            plain_pos = 0;
            ensure_plain(
                1,
                &mut file,
                &mut raw_buf,
                &mut raw_valid,
                &mut raw_cursor,
                &mut eof,
                &mut decomp,
                &mut plain,
                &mut plain_pos,
            )?;
        }
    }

    ensure_plain(
        4,
        &mut file,
        &mut raw_buf,
        &mut raw_valid,
        &mut raw_cursor,
        &mut eof,
        &mut decomp,
        &mut plain,
        &mut plain_pos,
    )?;
    let n_ref = u32::from_le_bytes([
        plain[plain_pos],
        plain[plain_pos + 1],
        plain[plain_pos + 2],
        plain[plain_pos + 3],
    ]) as usize;
    plain_pos += 4;

    let mut refs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        ensure_plain(
            4,
            &mut file,
            &mut raw_buf,
            &mut raw_valid,
            &mut raw_cursor,
            &mut eof,
            &mut decomp,
            &mut plain,
            &mut plain_pos,
        )?;
        let l_name = u32::from_le_bytes([
            plain[plain_pos],
            plain[plain_pos + 1],
            plain[plain_pos + 2],
            plain[plain_pos + 3],
        ]) as usize;
        plain_pos += 4;

        let need = l_name
            .checked_add(4)
            .ok_or_else(|| ScanError::Format("l_name overflow".to_string()))?;
        ensure_plain(
            need,
            &mut file,
            &mut raw_buf,
            &mut raw_valid,
            &mut raw_cursor,
            &mut eof,
            &mut decomp,
            &mut plain,
            &mut plain_pos,
        )?;
        let name_raw = &plain[plain_pos..plain_pos + l_name];
        let nul_pos = name_raw.iter().position(|&b| b == 0).unwrap_or(l_name);
        let name = String::from_utf8_lossy(&name_raw[..nul_pos]).into_owned();
        let l_ref = u32::from_le_bytes([
            plain[plain_pos + l_name],
            plain[plain_pos + l_name + 1],
            plain[plain_pos + l_name + 2],
            plain[plain_pos + l_name + 3],
        ]);
        plain_pos += need;
        refs.push((name, l_ref));
    }
    Ok(refs)
}
