#!/usr/bin/env bash
# Reproduce the numerical results, scientific checks and figures.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/code"
export MPLBACKEND=Agg
# Small dense design matrices do not benefit from nested BLAS threads.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
mkdir -p results

reproduce() {
  echo "[1/12] Scientific tests"
  python -m unittest discover -s tests -v
  echo "[2/12] Equilibrium sorption and association"
  python code/analysis.py
  echo "[3/12] Fixed-charge calibration and transfer"
  python code/dle.py
  echo "[4/12] Spatial-average approximation checks"
  python code/checks.py
  echo "[5/12] Charge provenance and uncertainty sensitivity"
  python code/charge_sensitivity.py
  echo "[6/12] Sulfate association and pair transfer"
  python code/sulfate_sensitivity.py
  echo "[7/12] Prospective identifiability and power"
  python code/identifiability.py
  echo "[8/12] Lithium/sodium exchange and finite bath"
  python code/ion_specific.py
  echo "[9/12] Operating-condition and mixed-activity scenarios"
  python code/operating_conditions.py
  echo "[10/12] Figure data and artwork"
  python code/make_figures.py
  echo "[11/12] Numerical tables and source index"
  python code/make_tables.py
  echo "[12/12] Numerical and export verification"
  python code/verify_outputs.py
  echo "Reproduction complete. Results: results/. Figures: figures/."
}

reproduce 2>&1 | tee results/reproduction.log
