#!/usr/bin/env bash
# Recompute derived tables, draw figures and check against the published Supplemental Tables.
# Set PYTHON to choose the interpreter (default: python3).
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
"$PY" scripts/01_derived_tables.py
"$PY" scripts/02_figures.py
"$PY" scripts/03_check.py
"$PY" scripts/04_graphical_abstract.py
