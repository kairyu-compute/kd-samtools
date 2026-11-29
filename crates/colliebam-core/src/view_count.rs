//! Zero-copy filtered alignment counting (`colliebam view -c`) over BGZF BAM files.

use std::path::Path;

use crate::bgzf_scan::{scan_bam_file, BamCoreVisitor, ScanError};

#[derive(Debug, Clone, Copy)]
pub struct ViewCountFilter {
    pub min_mapq: i32,
    pub flag_on: u32,
    pub flag_off: u32,
    pub flag_alloff: u32,
    pub flag_anyon: u32,
}

struct ViewCountVisitor {
    filter: ViewCountFilter,
    count: i64,
}

impl BamCoreVisitor for ViewCountVisitor {
    #[inline(always)]
    fn on_record(&mut self, _tid: i32, _mtid: i32, mapq: u8, flag: u16) {
        let f = flag as u32;
        if (mapq as i32) < self.filter.min_mapq {
            return;
        }
        if (f & self.filter.flag_on) != self.filter.flag_on {
            return;
        }
        if (f & self.filter.flag_off) != 0 {
            return;
        }
        if self.filter.flag_alloff != 0 && (f & self.filter.flag_alloff) == self.filter.flag_alloff
        {
            return;
        }
        if self.filter.flag_anyon != 0 && (f & self.filter.flag_anyon) == 0 {
            return;
        }
        self.count += 1;
    }
}

pub fn view_count_bam_path(
    path: &Path,
    extra_threads: i32,
    filter: ViewCountFilter,
) -> Result<i64, ScanError> {
    let mut visitor = ViewCountVisitor { filter, count: 0 };
    scan_bam_file(path, extra_threads, &mut visitor)?;
    Ok(visitor.count)
}
