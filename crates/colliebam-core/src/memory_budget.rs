//! Advisory total memory budget parser and per-thread `-m` calculator for `colliebam sort`.

pub const MIN_SORT_PER_THREAD_BYTES: usize = 1 << 20; // 1 MiB (samtools SORT_MIN_MEGS_PER_THREAD)
pub const MIN_BUDGET_BYTES: u64 = 4 << 20; // 4 MiB minimum sensible advisory budget

const BASE_FIXED_OVERHEAD_BYTES: u64 = 24 << 20; // process + header + merge heap baseline
const PER_THREAD_BGZF_OVERHEAD_BYTES: u64 = 8 << 20; // BGZF queues and worker stacks per thread

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BudgetError {
    InvalidSyntax(String),
    TooSmall { parsed_bytes: u64, min_bytes: u64 },
}

/// Parse human-readable memory budget strings such as:
/// `512M`, `2G`, `4GiB`, `1.5GB`, `256MiB`, `1024K`, `104857600`.
pub fn parse_memory_size(raw: &str) -> Result<u64, BudgetError> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(BudgetError::InvalidSyntax("empty size string".to_string()));
    }

    let split_idx = s
        .find(|c: char| !(c.is_ascii_digit() || c == '.'))
        .unwrap_or(s.len());
    let (num_part, suffix_part) = s.split_at(split_idx);
    if num_part.is_empty() || num_part == "." {
        return Err(BudgetError::InvalidSyntax(format!(
            "missing numeric value in '{raw}'"
        )));
    }
    if num_part.bytes().filter(|&b| b == b'.').count() > 1 {
        return Err(BudgetError::InvalidSyntax(format!(
            "invalid numeric syntax in '{raw}'"
        )));
    }

    let value: f64 = num_part
        .parse()
        .map_err(|_| BudgetError::InvalidSyntax(format!("cannot parse number in '{raw}'")))?;
    if !value.is_finite() || value <= 0.0 {
        return Err(BudgetError::InvalidSyntax(format!(
            "memory budget must be positive: '{raw}'"
        )));
    }

    let suffix = suffix_part.trim().to_ascii_lowercase();
    let mult: f64 = match suffix.as_str() {
        "" | "b" => 1.0,
        "k" | "kb" | "kib" => 1024.0,
        "m" | "mb" | "mib" => (1024.0_f64).powi(2),
        "g" | "gb" | "gib" => (1024.0_f64).powi(3),
        "t" | "tb" | "tib" => (1024.0_f64).powi(4),
        _ => {
            return Err(BudgetError::InvalidSyntax(format!(
                "unknown memory suffix '{suffix_part}' in '{raw}'"
            )))
        }
    };

    let bytes = value * mult;
    if !bytes.is_finite() || bytes > (u64::MAX as f64) {
        return Err(BudgetError::InvalidSyntax(format!(
            "memory budget overflow in '{raw}'"
        )));
    }
    Ok(bytes.floor() as u64)
}

/// Compute a safe per-thread `-m` allocation for `samtools sort` given an advisory total
/// process memory budget, thread count (`-@`), and whether `--template-coordinate` is active.
///
/// Accounts for:
/// 1. `bam_sort_core_ext`'s thread multiplier: `eff_threads = max(1, n_threads)` when `n_threads >= 2` else `1`.
/// 2. Fixed runtime + BGZF queue + merge-heap overhead (`24 MiB + 8 MiB * eff_threads`, capped at 35% of budget).
/// 3. `bam1_tag` pointer array + radix/merge sort scratch + allocator fragmentation (`1.45x`, or `1.80x` for template-coordinate).
pub fn compute_sort_per_thread_bytes(
    budget_str: &str,
    n_threads: i32,
    is_template_coord: bool,
) -> Result<(usize, u64), BudgetError> {
    let total_budget = parse_memory_size(budget_str)?;
    if total_budget < MIN_BUDGET_BYTES {
        return Err(BudgetError::TooSmall {
            parsed_bytes: total_budget,
            min_bytes: MIN_BUDGET_BYTES,
        });
    }

    // Matches bam_sort_core_ext: if (n_threads < 2) n_threads = 1;
    let eff_threads: u64 = if n_threads < 2 { 1 } else { n_threads as u64 };

    let raw_fixed = BASE_FIXED_OVERHEAD_BYTES
        .saturating_add(eff_threads.saturating_mul(PER_THREAD_BGZF_OVERHEAD_BYTES));
    let max_fixed = (total_budget * 35) / 100;
    let fixed_overhead = raw_fixed.min(max_fixed);

    let after_fixed = total_budget.saturating_sub(fixed_overhead);
    // Overhead multiplier: 1.45x standard, 1.80x for template-coordinate keys.
    let (num, den): (u64, u64) = if is_template_coord {
        (100, 180)
    } else {
        (100, 145)
    };
    let usable_bam_mem = (after_fixed.saturating_mul(num)) / den;
    let per_thread_u64 = (usable_bam_mem / eff_threads).max(MIN_SORT_PER_THREAD_BYTES as u64);
    let per_thread = usize::try_from(per_thread_u64).unwrap_or(usize::MAX / 2);

    Ok((per_thread, total_budget))
}
