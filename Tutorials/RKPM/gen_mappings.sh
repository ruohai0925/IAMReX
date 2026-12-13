#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 IAMReX contributors
# SPDX-License-Identifier: BSD-3-Clause
#
# Generate rkpm_mappings.id and rkpm_mappings.lag in this directory from a
# Lagrangian marker point-cloud .txt file.

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  ./gen_mappings.sh [GEOMETRY_TXT] [extra main.py options...]

Generate RKPM mapping files (rkpm_mappings.id and rkpm_mappings.lag) in
Tutorials/RKPM from a Lagrangian marker point-cloud .txt file.

Defaults:
  GEOMETRY_TXT : test_cylinder_centers.txt
  INPUTS       : inputs.3d.flow_past_ellipsoid (override with INPUTS=...)
  PYTHON       : python3                       (override with PYTHON=...)
  Frame        : --body-frame                  (pass --world-frame to override)

Examples:
  # 1. Generate mappings from the bundled cylinder marker cloud:
  ./gen_mappings.sh

  # 2. Generate mappings from an ellipsoid marker cloud (with explicit semi-axes):
  ./gen_mappings.sh ellipsoid_points.txt --axes 0.0437 0.0655 0.0437

  # 3. Rotate the geometry by -45 degrees around the z-axis:
  ./gen_mappings.sh test_cylinder_centers.txt --angle -45

  # 4. Use a specific Python interpreter or AMReX inputs file:
  PYTHON=/path/to/python3 INPUTS=inputs.3d.flow_past_ellipsoid ./gen_mappings.sh
EOF
}

if [[ $# -gt 0 && ( "$1" == "-h" || "$1" == "--help" ) ]]; then
    usage
    exit 0
fi

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

PYTHON="${PYTHON:-python3}"
RKPM_MAIN="${SCRIPT_DIR}/../../Tools/RKPM_weight/main.py"
INPUTS="${INPUTS:-inputs.3d.flow_past_ellipsoid}"
GEOMETRY="test_cylinder_centers.txt"

if [[ $# -gt 0 && "$1" != -* ]]; then
    GEOMETRY="$1"
    shift
fi

if ! command -v "${PYTHON}" >/dev/null 2>&1; then
    echo "Error: Python interpreter not found: ${PYTHON}" >&2
    echo "Activate your Python environment or set PYTHON=/path/to/python3." >&2
    exit 127
fi

if [[ ! -f "${INPUTS}" ]]; then
    echo "Error: AMReX inputs file not found: ${INPUTS}" >&2
    exit 1
fi

if [[ ! -f "${GEOMETRY}" ]]; then
    echo "Error: geometry point-cloud file not found: ${GEOMETRY}" >&2
    exit 1
fi

USE_DEFAULT_FRAME=1
for arg in "$@"; do
    if [[ "${arg}" == "--world-frame" || "${arg}" == "--body-frame" ]]; then
        USE_DEFAULT_FRAME=0
        break
    fi
done

CMD=(
    "${PYTHON}" "${RKPM_MAIN}"
    --solver rkpm
    --transport file
    --inputs "${INPUTS}"
    --geometry "${GEOMETRY}"
)
if [[ "${USE_DEFAULT_FRAME}" -eq 1 ]]; then
    CMD+=(--body-frame)
fi
CMD+=(--output-prefix rkpm_mappings "$@")

"${CMD[@]}"
