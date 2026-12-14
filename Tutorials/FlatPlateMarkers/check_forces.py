# SPDX-FileCopyrightText: 2026 IAMReX contributors
# SPDX-License-Identifier: BSD-3-Clause

"""Compare the plate forces from a coarse and a fine marker file.

Both runs use the same fluid grid; only the marker spacing differs. With the
per-marker areas from the marker file, the forces should agree closely. A
wrong marker weight shows up as a large difference (a factor 4 between the
two files for a weight that ignores the area).

Usage:
    python check_forces.py COARSE.csv FINE.csv [--steps 0 1 ...]
                           [--drag-rtol 0.08] [--lift-atol-frac 0.03] [--drag-only]

Drag is Fx, lift is Fz (columns of IB_Surface_<id>.csv). Lift is compared
with an absolute tolerance, a fraction of the largest fine lift, because it
passes near zero; --drag-only skips it (at step 0 the lift is zero to
rounding). Exits with status 1 if a check fails.
"""

import argparse
import csv
import sys


def read_forces (path):
    """Return {step: (Fx, Fz)}."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"{path}: no data rows")
    return {int(r["step"]): (float(r["Fx"]), float(r["Fz"])) for r in rows}


def main ():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("coarse")
    ap.add_argument("fine")
    ap.add_argument("--steps", type=int, nargs="*",
                    help="steps to compare (default: all steps in both files)")
    ap.add_argument("--drag-rtol", type=float, default=0.08)
    ap.add_argument("--lift-atol-frac", type=float, default=0.03)
    ap.add_argument("--drag-only", action="store_true", help="do not check the lift")
    args = ap.parse_args()

    coarse = read_forces(args.coarse)
    fine = read_forces(args.fine)
    steps = args.steps if args.steps else sorted(set(coarse) & set(fine))
    missing = [s for s in steps if s not in coarse or s not in fine]
    if missing:
        sys.exit(f"steps missing from a file: {missing}")

    lift_scale = max(abs(fine[s][1]) for s in steps)
    lift_atol = args.lift_atol_frac * lift_scale
    failed = False
    print(f"{'step':>4} {'drag coarse':>14} {'drag fine':>14} {'rel diff':>9}"
          f" {'lift coarse':>14} {'lift fine':>14} {'abs diff':>10}")
    for s in steps:
        (dc, lc), (df, lf) = coarse[s], fine[s]
        drel = abs(dc - df) / abs(df) if df != 0.0 else float("inf")
        ldiff = abs(lc - lf)
        bad = drel > args.drag_rtol or (not args.drag_only and ldiff > lift_atol)
        failed = failed or bad
        print(f"{s:>4} {dc:>14.6e} {df:>14.6e} {drel:>9.2%}"
              f" {lc:>14.6e} {lf:>14.6e} {ldiff:>10.3e}{'  FAIL' if bad else ''}")
    lift_tol = "not checked" if args.drag_only else f"abs {lift_atol:.3e}"
    print(f"tolerances: drag rel {args.drag_rtol:.2%}, lift {lift_tol}")
    if failed:
        sys.exit(1)
    print("check_forces: OK")


if __name__ == "__main__":
    main()
