#!/usr/bin/env python3
"""
ASPB-IE Phase 1: WT per-residue decomposition scan
===================================================

Runs PB decomposition on a wild-type complex to identify per-residue
energy contributions. Outputs ranked hotspot candidates for subsequent
alanine scanning (ASPB-IE Phase 2).

Usage
-----
    python wt_scan.py \\
        --topol topol.top --tpr md.tpr --traj md.xtc \\
        --index index.ndx --cg "1 13" --cr ref.pdb \\
        [--prefix WT_scan] [--top-n 20] [--threshold -1.0] \\
        [--mpi 5]

Workflow
--------
Phase 1 (this script):
    PB decomposition on WT complex → per-residue energy ranking →
    hotspot candidates → auto-generates ala.in for Phase 2.

Phase 2 (vel_cache_runner.py or similar):
    Alanine scanning on hotspot candidates with normal_cache=1.

Outputs
-------
    {prefix}_per_residue.csv    Full per-residue energy breakdown
    {prefix}_hotspots.csv       Ranked hotspot candidates (TOTAL energy)
    {prefix}_hotspots.ala       Ready-to-use alanine scanning input
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from datetime import datetime


# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------
DEFAULT_MPI      = 5
DEFAULT_TOP_N    = 20
DEFAULT_THRESHOLD = -1.0   # kcal/mol; residues with TOTAL < threshold are hotspots
DEFAULT_PREFIX   = "WT_scan"

DECOMP_INPUT_TEMPLATE = """\
WT per-residue decomposition scan (ASPB-IE Phase 1)
&general
  sys_name="WT_decomp_scan"
  startframe={startframe}
{endframe_line}  verbose=1
/
&pb
  istrng=0.15
  inp={inp}
  radiopt=0
{fillratio_line}{mem_line}/
&decomp
  idecomp=1
  csv_format=1
/
"""


# ---------------------------------------------------------------------------
# Membrane parameter group (optional)
# ---------------------------------------------------------------------------
MEMBRANE_PARAMS = {
    'memopt':   {'type': int,   'default': 0,     'help': 'Implicit membrane (0=off, 1=on)'},
    'emem':     {'type': float, 'default': 7.0,   'help': 'Membrane dielectric constant'},
    'indi':     {'type': float, 'default': 4.0,   'help': 'Membrane interior dielectric'},
    'exdi':     {'type': float, 'default': 80.0,  'help': 'Membrane exterior dielectric'},
    'mctrdz':   {'type': float, 'default': 20.0,  'help': 'Membrane center Z coordinate (A)'},
    'mthick':   {'type': float, 'default': 32.4,  'help': 'Membrane thickness (A)'},
    'poretype': {'type': int,   'default': 1,     'help': 'Pore type (1=cylindrical)'},
}
MEMBRANE_PARAM_KEYS = list(MEMBRANE_PARAMS.keys())


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="ASPB-IE Phase 1: WT per-residue decomposition scan")

    # Required
    p.add_argument("--topol",  required=True, help="GROMACS topology file")
    p.add_argument("--tpr",    required=True, help="GROMACS TPR file")
    p.add_argument("--traj",   required=True, help="GROMACS trajectory (XTC/TRR)")
    p.add_argument("--index",  required=True, help="GROMACS index file")
    p.add_argument("--cg",     required=True, help="Complex groups, e.g. '1 13'")
    p.add_argument("--cr",     required=True, help="Reference PDB file")

    # Frame control
    p.add_argument("--startframe", type=int, default=1, help="First frame")
    p.add_argument("--endframe",   type=int, default=0, help="Last frame (0 = all)")

    # Output control
    p.add_argument("--prefix",     default=DEFAULT_PREFIX, help="Output prefix")
    p.add_argument("--top-n",      type=int, default=DEFAULT_TOP_N,
                    help=f"Number of top hotspot candidates (default: {DEFAULT_TOP_N})")
    p.add_argument("--threshold",  type=float, default=DEFAULT_THRESHOLD,
                    help=f"Energy threshold in kcal/mol (default: {DEFAULT_THRESHOLD})")
    p.add_argument("--workdir", default=".", help="Working directory")
    p.add_argument("--no-run", action="store_true",
                   help="Only generate input file, do not run gmx_MMPBSA")

    # PB control
    p.add_argument("--mpi",       type=int, default=DEFAULT_MPI, help="MPI processes")
    p.add_argument("--fillratio", type=float, default=1.25,
                    help="PB fill ratio (grid spacing). Higher=more accurate but more memory (default: 1.25)")
    p.add_argument("--inp",       type=int, default=2, choices=[1, 2],
                    help="PB input option: 1=periodic solvent, 2=periodic + membrane capable (default: 2)")

    # Chain ID (auto-detected from PDB if not specified)
    p.add_argument("--chain", default=None,
                    help="Chain ID for mutations (auto-detected from ref.pdb if omitted)")

    # Membrane (implicit membrane PB)
    mem_group = p.add_argument_group("Membrane PB (implicit solvent membrane)")
    for k, v in MEMBRANE_PARAMS.items():
        mem_group.add_argument(f"--{k}", type=v['type'], default=None,
                               help=f"{v['help']} (default: {v['default']})")

    # Benchmark
    p.add_argument("--benchmark", action="store_true",
                    help="Run performance benchmark: test fillratio x MPI combinations")
    p.add_argument("--benchmark-mpi", default="1,2,4,8",
                    help="MPI counts to test in benchmark (comma-separated, default: 1,2,4,8)")
    p.add_argument("--benchmark-fillratio", default="1.0,1.25,1.5",
                    help="Fillratio values to test (comma-separated, default: 1.0,1.25,1.5)")

    # Executable paths (override auto-detection)
    p.add_argument("--mpirun-path", default=None,
                    help="Full path to mpirun (auto-detected from CONDA_PREFIX if omitted)")
    p.add_argument("--gmx-path", default=None,
                    help="Full path to gmx_MMPBSA (auto-detected from CONDA_PREFIX if omitted)")

    return p.parse_args(argv)



# ---------------------------------------------------------------------------
# Chain ID auto-detection
# ---------------------------------------------------------------------------
def detect_chain_id(ref_pdb: str) -> str:
    """Read first few atoms from PDB and extract chain ID."""
    chains = set()
    with open(ref_pdb) as f:
        for line in f:
            if line.startswith('ATOM') or line.startswith('HETATM'):
                chain = line[21:22].strip()
                if chain:
                    chains.add(chain)
                if len(chains) > 1:
                    break
    if not chains:
        print("[WARN] No chain ID found in PDB, defaulting to 'A'")
        return 'A'
    if len(chains) == 1:
        return chains.pop()
    # Multiple chains — prefer A or the first
    print(f"[WARN] Multiple chains {chains} in PDB. Using 'A'. "
          f"Specify --chain explicitly if needed.")
    return 'A'



# ---------------------------------------------------------------------------
# Input file generation
# ---------------------------------------------------------------------------
def make_input(args) -> str:
    """Write the PB + decomp input file. Returns path."""
    endframe_line = ""
    if args.endframe and args.endframe > 0:
        endframe_line = f"endframe={args.endframe},\n"

    fillratio_line = f"  fillratio={args.fillratio},\n"

    # Build membrane params line
    mem_parts = []
    for k in MEMBRANE_PARAM_KEYS:
        v = getattr(args, k, None)
        if v is not None:
            # Use the actual membrane param default if matching, else use user value
            if k == 'memopt' and v == 0:
                continue  # skip if membrane is off
            mem_parts.append(f"{k}={v}")
    mem_line = ""
    if mem_parts:
        mem_line = "  " + ", ".join(mem_parts) + ",\n"

    text = DECOMP_INPUT_TEMPLATE.format(
        startframe=args.startframe,
        endframe_line=endframe_line,
        inp=args.inp,
        fillratio_line=fillratio_line,
        mem_line=mem_line,
    )
    path = Path(args.workdir) / f"{args.prefix}_decomp.in"
    path.write_text(text)
    print(f"[INPUT] {path}")
    return str(path)


# ---------------------------------------------------------------------------
# Run gmx_MMPBSA
# ---------------------------------------------------------------------------
def run_decomp(args, inp_path: str):
    """Run gmx_MMPBSA in standard PB + decomp mode."""
    out_dat = Path(args.workdir) / f"{args.prefix}_binding.dat"
    out_csv = Path(args.workdir) / f"{args.prefix}_binding.csv"
    out_do  = Path(args.workdir) / f"{args.prefix}_decomp.dat"

    # Find mpirun — try CONDA_PREFIX first, then PATH
    mpirun = 'mpirun'
    conda_prefix = os.environ.get('CONDA_PREFIX')
    if conda_prefix:
        candidate = os.path.join(conda_prefix, 'bin', 'mpirun')
        if os.path.isfile(candidate):
            mpirun = candidate

    gmx_bin = 'gmx_MMPBSA'
    if conda_prefix:
        candidate = os.path.join(conda_prefix, 'bin', 'gmx_MMPBSA')
        if os.path.isfile(candidate):
            gmx_bin = candidate

    # Override with explicit --mpirun-path / --gmx-path if provided
    if args.mpirun_path:
        mpirun = args.mpirun_path
    if args.gmx_path:
        gmx_bin = args.gmx_path

    cmd = (
        f"{mpirun} -np {args.mpi} {gmx_bin} "
        f"-i {inp_path} "
        f"-cp {args.topol} -cs {args.tpr} -ct {args.traj} "
        f"-ci {args.index} -cg {args.cg} -cr {args.cr} "
        f"-o {out_dat} -eo {out_csv} "
        f"-do {out_do} -nogui -O"
    )

    print(f"[RUN] {cmd}")
    sys.stdout.flush()
    ret = subprocess.run(cmd, shell=True, cwd=args.workdir)
    if ret.returncode != 0:
        print(f"[ERROR] gmx_MMPBSA returned {ret.returncode}")
        sys.exit(1)
    return str(out_do)


# ---------------------------------------------------------------------------
# Parse decomp CSV output
# ---------------------------------------------------------------------------
def parse_decomp_csv(decomp_path: str) -> list[dict]:
    """
    Parse the CSV-format decomp output from gmx_MMPBSA.
    
    The CSV format produced by DecompOut.summary('csv') looks like:
        Complex:
        Residue,Internal,,,van der Waals,,,,Electrostatic,,,,Polar Solvation,,,,Non-Polar Solv.,,,,TOTAL,,
        ,Avg.,Std. Dev.,Std. Err. of Mean,...
        LEU A 1,-0.123,0.456,...

    Returns list of dicts with residue info and TOTAL energy.
    """
    residues = []
    # Pattern: R:CHAIN:RESNAME:RESNUM  (e.g. "R:A:ALA:17")
    res_pattern = re.compile(r'^R:([A-Z]):([A-Z]{3}):(\d+)')
    # Also try the table format: "RESNAME CHAIN RESNUM" (e.g. "LEU A 1")
    table_pattern = re.compile(r'^([A-Z]{3})\s+([A-Z]?)\s+(\d+)')

    with open(decomp_path, newline='') as f:
        reader = csv.reader(f)
        for row in reader:
            if not row or not row[0]:
                continue
            # Skip header rows
            if row[0].startswith('Complex') or row[0].startswith('Residue'):
                continue
            if row[0].startswith('Receptor') or row[0].startswith('Ligand'):
                continue
            if 'idecomp' in row[0] or 'Energy' in row[0] or 'DELTAS' in row[0]:
                continue
            # Skip empty rows
            row[0] = row[0].strip()
            if not row[0]:
                continue

            # Try the R:CHAIN:RESNAME:RESNUM format first
            m = res_pattern.match(row[0])
            if m:
                resname = m.group(2)
                chain   = m.group(1)
                resnum  = int(m.group(3))
            else:
                # Fall back to table format: "RESNAME CHAIN RESNUM"
                m = table_pattern.match(row[0])
                if not m:
                    continue
                resname = m.group(1)
                chain   = m.group(2) if m.group(2) else 'A'
                resnum  = int(m.group(3))
            restitle = f"{resname} {chain}:{resnum}"

            # Extract TOTAL average (column 16, 0-indexed)
            try:
                tot_avg = float(row[16]) if len(row) > 16 and row[16] else 0.0
                tot_std = float(row[17]) if len(row) > 17 and row[17] else 0.0
            except (ValueError, IndexError):
                # Skip rows that don't have valid numeric data
                continue

            residues.append({
                'resname':  resname,
                'chain':    chain,
                'resnum':   resnum,
                'title':    restitle,
                'TOTAL_avg': tot_avg,
                'TOTAL_std': tot_std,
            })

    return residues


# ---------------------------------------------------------------------------
# Rank and filter hotspots
# ---------------------------------------------------------------------------
def rank_hotspots(residues: list[dict], top_n: int, threshold: float):
    """
    Rank residues by TOTAL energy (most negative = strongest contributor).
    Returns (all_sorted, hotspot_candidates).
    """
    # Sort by TOTAL energy (most negative first)
    sorted_res = sorted(residues, key=lambda r: r['TOTAL_avg'])

    # Hotspots: those below threshold OR top N if threshold yields few
    by_energy = [r for r in sorted_res if r['TOTAL_avg'] < threshold]
    if len(by_energy) < 1:
        by_energy = sorted_res[:top_n]

    # Keep top N
    hotspots = by_energy[:top_n]
    return sorted_res, hotspots


# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
def write_per_residue_csv(residues: list[dict], path: str):
    """Write full per-residue breakdown."""
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['Residue', 'Chain', 'ResNum', 'TOTAL_avg_kcal_mol', 'TOTAL_std_kcal_mol'])
        for r in residues:
            w.writerow([r['resname'], r['chain'], r['resnum'],
                        f"{r['TOTAL_avg']:.3f}", f"{r['TOTAL_std']:.3f}"])
    print(f"[OUT] {path}  ({len(residues)} residues)")


def write_hotspots_csv(hotspots: list[dict], path: str):
    """Write ranked hotspot candidates."""
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['Rank', 'Residue', 'Chain', 'ResNum', 'TOTAL_avg_kcal_mol', 'TOTAL_std_kcal_mol'])
        for i, r in enumerate(hotspots, 1):
            w.writerow([i, r['resname'], r['chain'], r['resnum'],
                        f"{r['TOTAL_avg']:.3f}", f"{r['TOTAL_std']:.3f}"])
    print(f"[OUT] {path}  ({len(hotspots)} hotspots)")


def write_ala_template(hotspots: list[dict], prefix: str, workdir: str):
    """Write an ala.in template for Phase 2 alanine scanning.

    The template follows the format expected by vel_cache_runner.py:
    only &general and &pb sections (no &alanine_scanning block —
    the runner adds it dynamically for each mutation).
    """
    lines = [
        "# ASPB-IE Phase 2: alanine scanning on WT-predicted hotspots",
        "# Generated by wt_scan.py on " + datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "#",
        "# Hotspot residues (ranked by PB decomposition TOTAL energy):",
    ]
    for i, r in enumerate(hotspots, 1):
        lines.append(f"#   {i:>3}. {r['title']:>12s}   TOTAL = {r['TOTAL_avg']:>8.3f} kcal/mol")

    lines.extend([
        "#",
        "# Usage: run with vel_cache_runner.py which appends &alanine_scanning",
        "#        block with normal_cache=1 for each mutation site.",
        "#",
        "# To run a single mutation manually:",
        "#   cp this file ala.in",
        "#   then edit vel_cache_runner.py SITES = [" + ",".join(str(r['resnum']) for r in hotspots[:3]) + ("..." if len(hotspots) > 3 else "") + "]",
        "#   and run: python vel_cache_runner.py",
        "",
        "# To customize PB parameters (fillratio, membrane, etc.):",
        "# edit the &pb section below or use wt_scan.py --fillratio --memopt etc.",
        "",
        "&general",
        "  sys_name='ASPB-IE'",
        "  startframe=1",
        "  endframe=1000",
        "  verbose=1",
        "/",
        "&pb",
        "  radiopt=0, istrng=0.150, fillratio=1.25, inp=2,",
        "  sasopt=0, solvopt=2, ipb=1, bcopt=10, nfocus=1, linit=1000,",
        "  eneopt=1, cutfd=7.0, cutnb=8.0, maxarcdot=15000, npbverb=1,",
        "/",
    ])

    path = Path(workdir) / f"{prefix}_hotspots.ala"
    path.write_text('\n'.join(lines) + '\n')
    print(f"[OUT] {path}  ({len(hotspots)} hotspot sites)")


# ---------------------------------------------------------------------------
# Benchmark runner
# ---------------------------------------------------------------------------
def run_benchmark(args):
    """Run multiple gmx_MMPBSA calls varying fillratio and MPI count to find
    the fastest configuration. Reports wall time for each combo."""
    mpi_values = [int(x.strip()) for x in args.benchmark_mpi.split(',') if x.strip()]
    fr_values  = [float(x.strip()) for x in args.benchmark_fillratio.split(',') if x.strip()]

    print("=" * 70)
    print("  ASPB-IE Performance Benchmark")
    print("  Testing fillratio x MPI combinations...")
    print(f"  MPI:        {mpi_values}")
    print(f"  Fillratio:  {fr_values}")
    print(f"  System:     {args.traj} ({args.topol})")
    print("=" * 70)

    results = []
    for mpi in mpi_values:
        for fr in fr_values:
            print(f"\n--- Testing MPI={mpi}, fillratio={fr} ---")
            args.mpi = mpi
            args.fillratio = fr
            args.prefix = f"bench_fr{fr}_np{mpi}"

            import time
            inp_path = make_input(args)
            t0 = time.time()
            try:
                run_decomp(args, inp_path)
            except SystemExit:
                # If it fails, record error
                results.append({'mpi': mpi, 'fillratio': fr, 'time': None, 'error': True})
                continue
            elapsed = time.time() - t0
            results.append({'mpi': mpi, 'fillratio': fr, 'time': elapsed, 'error': False})
            print(f"  -> {elapsed:.1f}s")

    print("\n" + "=" * 70)
    print("  Benchmark Results")
    print("=" * 70)
    print(f"  {'MPI':>4s}  {'fillratio':>10s}  {'Time(s)':>10s}  {'Status':>10s}")
    print("  " + "-" * 40)
    best = None
    for r in results:
        status = "ERROR" if r['error'] else "OK"
        print(f"  {r['mpi']:>4d}  {r['fillratio']:>10.2f}  {r['time'] if r['time'] else '----':>10}  {status:>10s}")
        if not r['error'] and (best is None or r['time'] < best['time']):
            best = r
    if best:
        print("  " + "-" * 40)
        print(f"  BEST: MPI={best['mpi']}, fillratio={best['fillratio']}, {best['time']:.1f}s")
        print(f"\n  Recommended: --mpi {best['mpi']} --fillratio {best['fillratio']}")
    print("=" * 70)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    args = parse_args()

    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    # ---- Chain ID auto-detect ----
    if args.chain is None:
        args.chain = detect_chain_id(args.cr)
    print(f"[CONFIG] Chain ID: {args.chain}")
    print(f"[CONFIG] MPI={args.mpi}, fillratio={args.fillratio}, inp={args.inp}")
    mem_active = args.memopt is not None and args.memopt == 1
    if mem_active:
        print(f"[CONFIG] Implicit membrane ON: emem={args.emem}, indi={args.indi}, "
              f"exdi={args.exdi}, mctrdz={args.mctrdz}, mthick={args.mthick}, poretype={args.poretype}")
    else:
        print("[CONFIG] Implicit membrane: OFF")

    # ---- Verify PB param consistency ----
    if args.fillratio < 0.8:
        print("[WARN] Very low fillratio (<0.8) may cause grid errors. Recommended: 1.0-2.0")
    if args.fillratio > 3.0:
        print("[WARN] High fillratio (>3.0) uses excessive memory. Recommended: 1.0-2.0")

    # ---- Benchmark mode ----
    if args.benchmark:
        run_benchmark(args)
        return

    # ---- Normal mode ----
    print("=" * 60)
    print("  ASPB-IE Phase 1: WT per-residue decomposition scan")
    print("=" * 60)

    # 1. Build input
    inp_path = make_input(args)

    if args.no_run:
        print("[SKIP] --no-run set; input file generated. Exiting.")
        return

    # 2. Run gmx_MMPBSA decomp
    decomp_path = run_decomp(args, inp_path)
    print(f"[DECOMP] {decomp_path}")

    # 3. Parse results
    residues = parse_decomp_csv(decomp_path)
    if not residues:
        print("[ERROR] No residue decomposition data found in output.")
        print("        Check that &decomp with idecomp=1, csv_format=1 was used.")
        sys.exit(1)
    print(f"[PARSE]  Found {len(residues)} residue entries.")

    # 4. Rank hotspots
    sorted_res, hotspots = rank_hotspots(residues, args.top_n, args.threshold)
    print(f"[HOTSPOTS] Top {len(hotspots)} candidates (threshold={args.threshold} kcal/mol):")
    for i, r in enumerate(hotspots, 1):
        print(f"          {i:>3}. {r['title']:>12s}   TOTAL = {r['TOTAL_avg']:>8.3f} ± {r['TOTAL_std']:>6.3f} kcal/mol")

    # 5. Write outputs
    write_per_residue_csv(sorted_res, Path(workdir) / f"{args.prefix}_per_residue.csv")
    write_hotspots_csv(hotspots, Path(workdir) / f"{args.prefix}_hotspots.csv")
    write_ala_template(hotspots, args.prefix, str(workdir))

    print("-" * 60)
    print("  ASPB-IE Phase 1 complete.")
    print(f"  Next: use {args.prefix}_hotspots.ala for alanine scanning Phase 2")
    print(f"        with normal_cache=1 (already set in template).")
    print("=" * 60)


if __name__ == '__main__':
    main()
