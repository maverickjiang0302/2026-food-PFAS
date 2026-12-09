#!/usr/bin/env bash
# Reproduces all processed data, main figures and supplementary figures from the inputs in 01_Data.
# Usage: bash run_all.sh   (Python 3.10+, packages in requirements.txt)
set -e
cd "$(dirname "$0")/02_Analysis_Code"
for s in analysis/step6_intake_notrade.py analysis/step7_global_concentration.py analysis/step8_trade_weighting.py analysis/step9_montecarlo.py; do
  echo "== $s"; (cd "$(dirname "$s")" && python "$(basename "$s")")
done
for s in figures/fig*.py supplementary/figS*.py; do
  echo "== $s"; (cd "$(dirname "$s")" && python "$(basename "$s")")
done
