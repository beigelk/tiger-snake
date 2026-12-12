#!/usr/bin/env bash
# Tests that need no R and no internet: unit tests, the rule-docs check and a
# dry run of the synthetic project.
#
# Usage: bash tests/run_tests.sh   (from anywhere, with snakemake, pandas,
#        openpyxl, h5py, scipy, pyyaml and pytest on PATH)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

python tests/make_synthetic.py --out tests/data_dry --cells 40
python -m pytest -q tests/test_lib.py core/tests
python core/bin/update_rule_docs.py workflow/modules --check
snakemake -s workflow/Snakefile --configfile tests/data_dry/config_synthetic.yaml -n --cores 1 -q
echo "All tests passed"
