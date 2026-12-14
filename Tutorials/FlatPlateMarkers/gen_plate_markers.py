# SPDX-FileCopyrightText: 2026 IAMReX contributors
# SPDX-License-Identifier: BSD-3-Clause

"""Write flat-plate marker files for geometry_type = 5 (open surface).

The plate has chord ``c`` along x and span ``s`` along y, is centred at
``centre`` and is rotated about the span (y) axis by the angle of attack, with
the leading edge (smallest x) raised: with flow in +x, a positive angle gives
lift in +z.

Markers are the centres of a uniform d x d tiling of the plate, so there are
(c/d) x (s/d) markers, each with area d*d, and the areas sum to c*s exactly.
Each line is ``i: (x, y, z, A),`` inside one ``{ ... }`` block, the format
read through ``particle_inputs.marker_file``.

Usage:
    python gen_plate_markers.py                 # writes plate_coarse.id, plate_fine.id
    python gen_plate_markers.py --h 0.125 --alpha 10
"""

import argparse
import math


def plate_markers (chord, span, d, centre, alpha_deg):
    """Return the marker positions and the area per marker."""
    nc = round(chord / d)
    ns = round(span / d)
    if abs(nc * d - chord) > 1e-12 or abs(ns * d - span) > 1e-12:
        raise ValueError(f"spacing {d} does not tile chord {chord} x span {span}")
    a = math.radians(alpha_deg)
    xc, yc, zc = centre
    pts = []
    for j in range(ns):
        t = -span / 2 + (j + 0.5) * d
        for i in range(nc):
            s = -chord / 2 + (i + 0.5) * d
            pts.append((xc + s * math.cos(a), yc + t, zc - s * math.sin(a)))
    return pts, d * d


def write_marker_file (path, pts, area):
    """Write one block; no blank lines (a blank line would start a new block)."""
    with open(path, "w", newline="\n") as f:
        f.write("{\n")
        for k, p in enumerate(pts):
            f.write(f"    {k}: ({p[0]!r}, {p[1]!r}, {p[2]!r}, {area!r}),\n")
        f.write("}\n")


def main ():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h", type=float, default=0.125, help="fluid cell size")
    ap.add_argument("--chord", type=float, default=1.0)
    ap.add_argument("--span", type=float, default=2.0)
    ap.add_argument("--alpha", type=float, default=10.0, help="angle of attack, degrees")
    ap.add_argument("--centre", type=float, nargs=3, default=(2.5, 2.0, 2.0))
    args = ap.parse_args()

    for name, d in (("coarse", args.h), ("fine", args.h / 2)):
        pts, area = plate_markers(args.chord, args.span, d, args.centre, args.alpha)
        path = f"plate_{name}.id"
        write_marker_file(path, pts, area)
        print(f"{path}: {len(pts)} markers, spacing {d}, total area {len(pts) * area}")


if __name__ == "__main__":
    main()
