/*  colliebam_ffi.h -- C-ABI declarations for CollieBAM Rust fast-path core.

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in
    all copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
    THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
    FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
    DEALINGS IN THE SOFTWARE.  */

#ifndef COLLIEBAM_FFI_H
#define COLLIEBAM_FFI_H

#include <stddef.h>
#include <stdint.h>

#define COLLIEBAM_VERSION "0.1.0rc1"
#define COLLIEBAM_OK 0
#define COLLIEBAM_ERR -1
#define COLLIEBAM_FALLBACK -2
#define COLLIEBAM_BUDGET_TOO_SMALL -3

typedef struct {
    int64_t n_reads[2];
    int64_t n_mapped[2];
    int64_t n_pair_all[2];
    int64_t n_pair_map[2];
    int64_t n_pair_good[2];
    int64_t n_sgltn[2];
    int64_t n_read1[2];
    int64_t n_read2[2];
    int64_t n_dup[2];
    int64_t n_diffchr[2];
    int64_t n_diffhigh[2];
    int64_t n_secondary[2];
    int64_t n_supp[2];
    int64_t n_primary[2];
    int64_t n_pmapped[2];
    int64_t n_pdup[2];
} colliebam_flagstat_t;

int colliebam_force_upstream(void);

int colliebam_flagstat_bam(
    const char *path,
    int32_t extra_threads,
    colliebam_flagstat_t *out);

int colliebam_view_count_bam(
    const char *path,
    int32_t extra_threads,
    int32_t min_mapq,
    uint32_t flag_on,
    uint32_t flag_off,
    uint32_t flag_alloff,
    uint32_t flag_anyon,
    int64_t *out_count);

int colliebam_idxstats_bam(
    const char *bam_path,
    const char *custom_idx_path);

int colliebam_compute_sort_mem_per_thread(
    const char *budget_str,
    int32_t n_threads,
    int32_t is_template_coord,
    size_t *out_per_thread_bytes,
    uint64_t *out_total_budget_bytes);

#endif /* COLLIEBAM_FFI_H */
