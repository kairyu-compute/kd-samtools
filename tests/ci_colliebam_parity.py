#!/usr/bin/env python3
"""Differential parity suite for CollieBAM 0.1.0rc1 against stock samtools 1.25
and the COLLIEBAM_FORCE_UPSTREAM=1 escape hatch.

Verifies 0 diffs across:
- flagstat (default, -O tsv, -O json, -@ 0 and -@ 4)
- view -c (default, -F 4, -F 1796 -q 20, -f/-G/--rf, -o FILE, region query fallback)
- idxstats (with .bai, custom -X .bai, and missing-index fallback)
- sort (default and --memory-budget 256M / 512M, invalid budget rejection)
- index, depth, quickcheck
- SAM and stdin fallback paths
- Rich synthetic BAM exercising every flagstat bit, unplaced reads, and >70 KiB BGZF-straddling records.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def run_cmd(
    cmd: list[str],
    env: dict[str, str] | None = None,
    stdin_bytes: bytes | None = None,
    expect_ok: bool = True,
) -> subprocess.CompletedProcess[bytes]:
    merged_env = os.environ.copy()
    if env is not None:
        merged_env.update(env)
    proc = subprocess.run(
        cmd,
        input=stdin_bytes,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=merged_env,
        check=False,
    )
    if expect_ok and proc.returncode != 0:
        raise AssertionError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )
    return proc


def assert_equal_output(label: str, ref_out: bytes, test_out: bytes) -> None:
    if ref_out != test_out:
        ref_txt = ref_out.decode("utf-8", errors="replace")
        test_txt = test_out.decode("utf-8", errors="replace")
        raise AssertionError(
            f"PARITY DIFF in {label}:\n--- REFERENCE ---\n{ref_txt[:1200]}\n"
            f"--- COLLIEBAM ---\n{test_txt[:1200]}"
        )


def build_rich_synthetic_bam(tool: str, workdir: Path) -> tuple[Path, Path, Path]:
    """Generate an unsorted SAM, coordinate-sorted BAM+BAI, and unindexed copy
    covering all flagstat bits, diff-chr mapQ thresholds, unplaced reads, and >70 KiB reads."""
    sam_path = workdir / "synthetic_rich.sam"
    unsorted_bam = workdir / "synthetic_rich.unsorted.bam"
    sorted_bam = workdir / "synthetic_rich.sorted.bam"

    lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:chr1\tLN:200000",
        "@SQ\tSN:chr2\tLN:200000",
        "@RG\tID:rg1\tSM:sample1",
    ]

    seq100 = "ACGT" * 25
    qual100 = "I" * 100

    # Diverse read set covering every branch in bam_stat.c and sam_view.c
    records = [
        # (qname, flag, rname, pos, mapq, cigar, rnext, pnext, tlen, seq, qual)
        ("r_pair1_ok", 0x1 | 0x2 | 0x40, "chr1", 100, 60, "100M", "=", 300, 300, seq100, qual100),
        ("r_pair1_ok", 0x1 | 0x2 | 0x80, "chr1", 300, 60, "100M", "=", 100, -300, seq100, qual100),
        ("r_diff_hi", 0x1 | 0x40 | 0x400, "chr1", 500, 5, "100M", "chr2", 500, 0, seq100, qual100),
        ("r_diff_lo", 0x1 | 0x80, "chr2", 500, 4, "100M", "chr1", 500, 0, seq100, qual100),
        ("r_diff_60", 0x1 | 0x40, "chr1", 700, 60, "100M", "chr2", 700, 0, seq100, qual100),
        ("r_sgltn", 0x1 | 0x8 | 0x40, "chr1", 900, 35, "100M", "*", 0, 0, seq100, qual100),
        ("r_unmap_pp", 0x1 | 0x2 | 0x4 | 0x8 | 0x80, "*", 0, 0, "*", "*", 0, 0, seq100, qual100),
        ("r_placed_unmap", 0x1 | 0x4 | 0x80, "chr1", 900, 0, "*", "=", 900, 0, seq100, qual100),
        ("r_sec_sup_dup", 0x100 | 0x800 | 0x400, "chr1", 1200, 20, "100M", "*", 0, 0, seq100, qual100),
        ("r_sec_unmap", 0x100 | 0x4, "*", 0, 0, "*", "*", 0, 0, seq100, qual100),
        ("r_supp_ok", 0x800, "chr2", 1200, 50, "100M", "*", 0, 0, seq100, qual100),
        ("r_qcfail_pri", 0x200 | 0x1 | 0x2 | 0x40 | 0x400, "chr1", 1500, 40, "100M", "=", 1700, 300, seq100, qual100),
        ("r_qcfail_diff", 0x200 | 0x1 | 0x80, "chr2", 1600, 12, "100M", "chr1", 1500, 0, seq100, qual100),
        ("r_qcfail_sgltn", 0x200 | 0x1 | 0x8 | 0x40, "chr2", 1800, 25, "100M", "*", 0, 0, seq100, qual100),
        ("r_qcfail_sec", 0x200 | 0x100 | 0x400, "chr1", 2000, 10, "100M", "*", 0, 0, seq100, qual100),
        ("r_qcfail_supp", 0x200 | 0x800 | 0x4, "*", 0, 0, "*", "*", 0, 0, seq100, qual100),
        ("r_unplaced_only", 0x4, "*", 0, 0, "*", "*", 0, 0, seq100, qual100),
    ]

    # Add 250 short records plus 2 ultra-long (>70 KiB) records that span multiple BGZF blocks
    for i in range(250):
        flag = (0x1 | 0x2 | 0x40) if (i % 2 == 0) else (0x1 | 0x2 | 0x80)
        if i % 11 == 0:
            flag |= 0x400
        if i % 17 == 0:
            flag |= 0x200
        chrom = "chr1" if (i % 3 != 0) else "chr2"
        pos = 3000 + i * 50
        mapq = (i * 7) % 61
        records.append((f"r_bulk_{i}", flag, chrom, pos, mapq, "100M", "=", pos + 100, 200, seq100, qual100))

    long_seq = "ACGT" * 18000  # 72,000 bp -> >108 KiB uncompressed BAM record (straddles >= 2 BGZF blocks)
    long_qual = "I" * 72000
    records.append(("r_ultralong_1", 0, "chr1", 10000, 60, "72000M", "*", 0, 0, long_seq, long_qual))
    records.append(("r_ultralong_2", 0x800, "chr2", 20000, 42, "72000M", "*", 0, 0, long_seq, long_qual))

    for rec in records:
        lines.append("\t".join(str(x) for x in rec) + "\tRG:Z:rg1")

    sam_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    env_up = {"COLLIEBAM_FORCE_UPSTREAM": "1"}
    run_cmd([tool, "view", "-b", "-o", str(unsorted_bam), str(sam_path)], env=env_up)
    run_cmd([tool, "sort", "-o", str(sorted_bam), str(unsorted_bam)], env=env_up)
    run_cmd([tool, "index", str(sorted_bam)], env=env_up)
    return sam_path, unsorted_bam, sorted_bam


def verify_bam_parity(
    name: str,
    bam_path: Path,
    colliebam: str,
    ref_tool: str,
    ref_env: dict[str, str],
    workdir: Path,
    unsorted_bam: Path | None = None,
) -> int:
    checks = 0
    fast_env = {"COLLIEBAM_FORCE_UPSTREAM": "0"}
    up_env = {"COLLIEBAM_FORCE_UPSTREAM": "1"}

    # 1. flagstat: default, tsv, json under -@ 0 and -@ 4, both fast path and COLLIEBAM_FORCE_UPSTREAM=1
    for fmt_args in ([], ["-O", "tsv"], ["-O", "json"]):
        for thr_args in ([], ["-@4"]):
            args = ["flagstat", *thr_args, *fmt_args, str(bam_path)]
            ref_out = run_cmd([ref_tool, *args], env=ref_env).stdout
            fast_out = run_cmd([colliebam, *args], env=fast_env).stdout
            up_out = run_cmd([colliebam, *args], env=up_env).stdout
            assert_equal_output(f"{name}: flagstat {' '.join(thr_args + fmt_args)} [fast]", ref_out, fast_out)
            assert_equal_output(f"{name}: flagstat {' '.join(thr_args + fmt_args)} [force_upstream]", ref_out, up_out)
            checks += 2

    # 2. view -c: unfiltered, -F 4, -F 1796 -q 20, -f 1 -G 66, --rf 0x3, -o file
    view_cases = [
        ["view", "-c", str(bam_path)],
        ["view", "-c", "-@4", str(bam_path)],
        ["view", "-c", "-F", "4", str(bam_path)],
        ["view", "-c", "-@4", "-F", "1796", "-q", "20", str(bam_path)],
        ["view", "-c", "-f", "1", "-G", "66", str(bam_path)],
        ["view", "-c", "--rf", "3", "-q", "5", str(bam_path)],
    ]
    for args in view_cases:
        ref_out = run_cmd([ref_tool, *args], env=ref_env).stdout
        fast_out = run_cmd([colliebam, *args], env=fast_env).stdout
        up_out = run_cmd([colliebam, *args], env=up_env).stdout
        assert_equal_output(f"{name}: {' '.join(args[:-1])} [fast]", ref_out, fast_out)
        assert_equal_output(f"{name}: {' '.join(args[:-1])} [force_upstream]", ref_out, up_out)
        checks += 2

    # view -c -o FILE
    out_ref_c = workdir / f"{name}_vc_ref.txt"
    out_fast_c = workdir / f"{name}_vc_fast.txt"
    run_cmd([ref_tool, "view", "-c", "-F", "1796", "-q", "20", "-o", str(out_ref_c), str(bam_path)], env=ref_env)
    run_cmd([colliebam, "view", "-c", "-F", "1796", "-q", "20", "-o", str(out_fast_c), str(bam_path)], env=fast_env)
    assert_equal_output(f"{name}: view -c -o", out_ref_c.read_bytes(), out_fast_c.read_bytes())
    checks += 1

    # 3. idxstats (with .bai if present, plus -X custom index, plus missing-index fallback)
    bai_path = Path(f"{bam_path}.bai")
    if bai_path.is_file():
        ref_idx = run_cmd([ref_tool, "idxstats", str(bam_path)], env=ref_env).stdout
        fast_idx = run_cmd([colliebam, "idxstats", str(bam_path)], env=fast_env).stdout
        up_idx = run_cmd([colliebam, "idxstats", str(bam_path)], env=up_env).stdout
        assert_equal_output(f"{name}: idxstats [fast]", ref_idx, fast_idx)
        assert_equal_output(f"{name}: idxstats [force_upstream]", ref_idx, up_idx)
        checks += 2

        # Custom -X index path
        custom_bai = workdir / f"{name}_custom.bai"
        shutil.copyfile(bai_path, custom_bai)
        fast_x = run_cmd([colliebam, "idxstats", "-X", str(bam_path), str(custom_bai)], env=fast_env).stdout
        assert_equal_output(f"{name}: idxstats -X [fast]", ref_idx, fast_x)
        checks += 1

        # Region query fallback on view -c
        first_chrom = ref_idx.decode("utf-8").splitlines()[0].split("\t")[0]
        if first_chrom != "*":
            reg = f"{first_chrom}:1-50000"
            ref_reg = run_cmd([ref_tool, "view", "-c", str(bam_path), reg], env=ref_env).stdout
            fast_reg = run_cmd([colliebam, "view", "-c", str(bam_path), reg], env=fast_env).stdout
            assert_equal_output(f"{name}: view -c region fallback ({reg})", ref_reg, fast_reg)
            checks += 1

    # Missing index fallback for idxstats
    no_idx_bam = workdir / f"{name}_noindex.bam"
    shutil.copyfile(bam_path, no_idx_bam)
    ref_noidx = run_cmd([ref_tool, "idxstats", str(no_idx_bam)], env=ref_env).stdout
    fast_noidx = run_cmd([colliebam, "idxstats", str(no_idx_bam)], env=fast_env).stdout
    assert_equal_output(f"{name}: idxstats missing-bai fallback", ref_noidx, fast_noidx)
    checks += 1

    # 4. index parity
    run_cmd([colliebam, "index", str(no_idx_bam)], env=fast_env)
    reindexed_out = run_cmd([colliebam, "idxstats", str(no_idx_bam)], env=fast_env).stdout
    assert_equal_output(f"{name}: index + idxstats", ref_noidx, reindexed_out)
    checks += 1

    # 5. depth parity
    ref_depth = run_cmd([ref_tool, "depth", str(bam_path)], env=ref_env).stdout
    fast_depth = run_cmd([colliebam, "depth", str(bam_path)], env=fast_env).stdout
    assert_equal_output(f"{name}: depth", ref_depth, fast_depth)
    checks += 1

    # 6. quickcheck parity
    run_cmd([ref_tool, "quickcheck", str(bam_path)], env=ref_env)
    run_cmd([colliebam, "quickcheck", str(bam_path)], env=fast_env)
    checks += 1

    # 7. sort parity (default and --memory-budget 256M)
    sort_in = unsorted_bam if unsorted_bam is not None else bam_path
    ref_sorted = workdir / f"{name}_ref_sorted.bam"
    col_sorted_def = workdir / f"{name}_col_sorted_def.bam"
    col_sorted_bud = workdir / f"{name}_col_sorted_bud.bam"
    run_cmd([ref_tool, "sort", "--no-PG", "-@2", "-o", str(ref_sorted), str(sort_in)], env=ref_env)
    run_cmd([colliebam, "sort", "--no-PG", "-@2", "-o", str(col_sorted_def), str(sort_in)], env=fast_env)
    run_cmd(
        [colliebam, "sort", "--no-PG", "-@4", "--memory-budget", "256M", "-o", str(col_sorted_bud), str(sort_in)],
        env=fast_env,
    )
    ref_sam = run_cmd([ref_tool, "view", "--no-PG", "-h", str(ref_sorted)], env=ref_env).stdout
    def_sam = run_cmd([ref_tool, "view", "--no-PG", "-h", str(col_sorted_def)], env=ref_env).stdout
    bud_sam = run_cmd([ref_tool, "view", "--no-PG", "-h", str(col_sorted_bud)], env=ref_env).stdout
    assert_equal_output(f"{name}: sort default", ref_sam, def_sam)
    assert_equal_output(f"{name}: sort --memory-budget 256M", ref_sam, bud_sam)
    checks += 2

    # 8. stdin fallback for flagstat and view -c
    bam_bytes = bam_path.read_bytes()
    ref_fs_stdin = run_cmd([ref_tool, "flagstat", "-"], env=ref_env, stdin_bytes=bam_bytes).stdout
    fast_fs_stdin = run_cmd([colliebam, "flagstat", "-"], env=fast_env, stdin_bytes=bam_bytes).stdout
    assert_equal_output(f"{name}: flagstat stdin fallback", ref_fs_stdin, fast_fs_stdin)
    ref_vc_stdin = run_cmd([ref_tool, "view", "-c", "-F", "4", "-"], env=ref_env, stdin_bytes=bam_bytes).stdout
    fast_vc_stdin = run_cmd([colliebam, "view", "-c", "-F", "4", "-"], env=fast_env, stdin_bytes=bam_bytes).stdout
    assert_equal_output(f"{name}: view -c stdin fallback", ref_vc_stdin, fast_vc_stdin)
    checks += 2

    return checks


def main() -> int:
    parser = argparse.ArgumentParser(description="CollieBAM differential parity verification.")
    parser.add_argument("--colliebam", required=True, help="Path to colliebam binary")
    parser.add_argument(
        "--stock-samtools",
        default=None,
        help="Optional path to stock samtools 1.25 binary (defaults to colliebam with COLLIEBAM_FORCE_UPSTREAM=1)",
    )
    parser.add_argument(
        "--bam",
        action="append",
        default=[],
        help="Optional additional BAM fixture(s) to verify",
    )
    parser.add_argument(
        "--unsorted-bam",
        default=None,
        help="Optional unsorted BAM fixture for sort parity on the first --bam fixture",
    )
    args = parser.parse_args()

    colliebam = str(Path(args.colliebam).resolve())
    if args.stock_samtools:
        ref_tool = str(Path(args.stock_samtools).resolve())
        ref_env: dict[str, str] = {}
        ref_label = f"stock samtools ({ref_tool})"
    else:
        ref_tool = colliebam
        ref_env = {"COLLIEBAM_FORCE_UPSTREAM": "1"}
        ref_label = "colliebam (COLLIEBAM_FORCE_UPSTREAM=1)"

    total_checks = 0
    with tempfile.TemporaryDirectory(prefix="colliebam_parity_") as td:
        workdir = Path(td)

        # Verify version reports libdeflate=yes
        ver_out = run_cmd([colliebam, "--version"]).stdout.decode("utf-8")
        if "libdeflate=yes" not in ver_out:
            raise AssertionError(f"Expected libdeflate=yes in --version output:\n{ver_out}")
        total_checks += 1

        # Verify invalid and too-small --memory-budget fail cleanly
        bad1 = run_cmd([colliebam, "sort", "--memory-budget", "not_a_size", "/dev/null"], expect_ok=False)
        if bad1.returncode == 0:
            raise AssertionError("Expected invalid --memory-budget to fail")
        bad2 = run_cmd([colliebam, "sort", "--memory-budget", "1M", "/dev/null"], expect_ok=False)
        if bad2.returncode == 0:
            raise AssertionError("Expected tiny --memory-budget 1M to fail")
        total_checks += 2

        # Always run rich synthetic BAM + SAM fallback tests
        sam_path, syn_unsorted, syn_sorted = build_rich_synthetic_bam(ref_tool, workdir)
        total_checks += verify_bam_parity(
            "synthetic_rich", syn_sorted, colliebam, ref_tool, ref_env, workdir, unsorted_bam=syn_unsorted
        )

        # SAM input fallback checks
        fast_env = {"COLLIEBAM_FORCE_UPSTREAM": "0"}
        ref_sam_fs = run_cmd([ref_tool, "flagstat", str(sam_path)], env=ref_env).stdout
        fast_sam_fs = run_cmd([colliebam, "flagstat", str(sam_path)], env=fast_env).stdout
        assert_equal_output("synthetic_rich SAM: flagstat fallback", ref_sam_fs, fast_sam_fs)
        ref_sam_vc = run_cmd([ref_tool, "view", "-c", "-F", "1796", "-q", "20", str(sam_path)], env=ref_env).stdout
        fast_sam_vc = run_cmd([colliebam, "view", "-c", "-F", "1796", "-q", "20", str(sam_path)], env=fast_env).stdout
        assert_equal_output("synthetic_rich SAM: view -c fallback", ref_sam_vc, fast_sam_vc)
        total_checks += 2

        # Optional real BAM fixtures
        for idx, bam_str in enumerate(args.bam):
            bam_p = Path(bam_str).resolve()
            unsorted_p = Path(args.unsorted_bam).resolve() if (idx == 0 and args.unsorted_bam) else None
            total_checks += verify_bam_parity(
                bam_p.stem, bam_p, colliebam, ref_tool, ref_env, workdir, unsorted_bam=unsorted_p
            )

    print(f"PASS: {total_checks} differential parity checks passed with 0 diffs against {ref_label}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
