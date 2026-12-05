#!/usr/bin/env bash
set -euo pipefail
: "${DAMASK_ROOT:?set DAMASK_ROOT to the DAMASK 2.0.3 installation}"
: "${PETSC_DIR:?set PETSC_DIR to the PETSc 3.10 installation}"
: "${PETSC_ARCH:?set PETSC_ARCH to the PETSc build DAMASK was compiled against}"
export LD_LIBRARY_PATH="$PETSC_DIR/$PETSC_ARCH/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export DAMASK_NUM_THREADS="${DAMASK_NUM_THREADS:-8}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$ROOT/simulation"
cp "$ROOT"/inputs/* "$ROOT/simulation/"
cd "$ROOT/simulation"
"$DAMASK_ROOT/bin/DAMASK_spectral" --geom 20_grains.geom --load compressionX.load --workingdir ./ | tee run.log
