//! Exact samtools 1.25 flagstat counter accumulation using zero-copy 36-byte BAM core scanning.

use std::path::Path;

use crate::bgzf_scan::{scan_bam_file, BamCoreVisitor, ScanError};

pub const BAM_FPAIRED: u16 = 0x0001;
pub const BAM_FPROPER_PAIR: u16 = 0x0002;
pub const BAM_FUNMAP: u16 = 0x0004;
pub const BAM_FMUNMAP: u16 = 0x0008;
pub const BAM_FREAD1: u16 = 0x0040;
pub const BAM_FREAD2: u16 = 0x0080;
pub const BAM_FSECONDARY: u16 = 0x0100;
pub const BAM_FQCFAIL: u16 = 0x0200;
pub const BAM_FDUP: u16 = 0x0400;
pub const BAM_FSUPPLEMENTARY: u16 = 0x0800;

/// C-ABI layout matching `bam_flagstat_t` in `bam_stat.c`.
#[repr(C)]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct CollieFlagstat {
    pub n_reads: [i64; 2],
    pub n_mapped: [i64; 2],
    pub n_pair_all: [i64; 2],
    pub n_pair_map: [i64; 2],
    pub n_pair_good: [i64; 2],
    pub n_sgltn: [i64; 2],
    pub n_read1: [i64; 2],
    pub n_read2: [i64; 2],
    pub n_dup: [i64; 2],
    pub n_diffchr: [i64; 2],
    pub n_diffhigh: [i64; 2],
    pub n_secondary: [i64; 2],
    pub n_supp: [i64; 2],
    pub n_primary: [i64; 2],
    pub n_pmapped: [i64; 2],
    pub n_pdup: [i64; 2],
}

impl BamCoreVisitor for CollieFlagstat {
    #[inline(always)]
    fn on_record(&mut self, tid: i32, mtid: i32, mapq: u8, flag: u16) {
        let w = usize::from((flag & BAM_FQCFAIL) != 0);
        self.n_reads[w] += 1;
        if (flag & BAM_FSECONDARY) != 0 {
            self.n_secondary[w] += 1;
        } else if (flag & BAM_FSUPPLEMENTARY) != 0 {
            self.n_supp[w] += 1;
        } else {
            self.n_primary[w] += 1;
            if (flag & BAM_FPAIRED) != 0 {
                self.n_pair_all[w] += 1;
                if (flag & BAM_FPROPER_PAIR) != 0 && (flag & BAM_FUNMAP) == 0 {
                    self.n_pair_good[w] += 1;
                }
                if (flag & BAM_FREAD1) != 0 {
                    self.n_read1[w] += 1;
                }
                if (flag & BAM_FREAD2) != 0 {
                    self.n_read2[w] += 1;
                }
                if (flag & BAM_FMUNMAP) != 0 && (flag & BAM_FUNMAP) == 0 {
                    self.n_sgltn[w] += 1;
                }
                if (flag & BAM_FUNMAP) == 0 && (flag & BAM_FMUNMAP) == 0 {
                    self.n_pair_map[w] += 1;
                    if mtid != tid {
                        self.n_diffchr[w] += 1;
                        if mapq >= 5 {
                            self.n_diffhigh[w] += 1;
                        }
                    }
                }
            }
            if (flag & BAM_FUNMAP) == 0 {
                self.n_pmapped[w] += 1;
            }
            if (flag & BAM_FDUP) != 0 {
                self.n_pdup[w] += 1;
            }
        }
        if (flag & BAM_FUNMAP) == 0 {
            self.n_mapped[w] += 1;
        }
        if (flag & BAM_FDUP) != 0 {
            self.n_dup[w] += 1;
        }
    }
}

pub fn flagstat_bam_path(path: &Path, extra_threads: i32) -> Result<CollieFlagstat, ScanError> {
    let mut stats = CollieFlagstat::default();
    scan_bam_file(path, extra_threads, &mut stats)?;
    Ok(stats)
}
