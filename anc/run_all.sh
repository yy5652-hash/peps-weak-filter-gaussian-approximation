#!/bin/sh
# Re-run all ancillary checks for PAPER_peps.tex and refresh the outputs.
# Usage:  PYTHON=/path/to/python sh run_all.sh      (numpy needed for flow_check.py)
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" constants_check.py   > constants_check_output.txt
"$PY" path3_certificate.py > path3_certificate_output.txt
"$PY" flow_check.py        > flow_check_output.txt
shasum -a 256 constants_check.py path3_certificate.py flow_check.py run_all.sh README.md \
  constants_check_output.txt path3_certificate_output.txt flow_check_output.txt > SHA256SUMS
echo "all checks passed; outputs and SHA256SUMS refreshed"
