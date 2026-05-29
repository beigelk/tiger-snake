#!/bin/bash
# restore-renv.sh
# Usage: ./restore-renv.sh /path/to/project

# Exit on error
set -e

# Project directory (first argument)
PROJECT_DIR="${1:-.}"

echo "Restoring renv environment in project: $PROJECT_DIR"

# Run Rscript to restore renv
Rscript -e "renv::restore(project = '$PROJECT_DIR', prompt = FALSE)"

echo "renv restore completed."