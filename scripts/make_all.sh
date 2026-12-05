#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python stress_strain.py "$@"
python deformation_movies.py "$@"
python texture_distribution.py "$@"
python odf_sections.py "$@"
python texture_components.py "$@"
