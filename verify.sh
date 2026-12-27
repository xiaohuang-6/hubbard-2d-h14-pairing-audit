#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
AL_OMP="${OMP_NUM_THREADS:-4}"
TD="$(mktemp -d)"
trap 'rm -rf "$TD"' EXIT
g++ -O2 -fopenmp -frounding-math -ffp-contract=off -std=c++20 \
    src/certify_al_inertia.cpp -o "$TD/certify_al_inertia" -lm
OMP_NUM_THREADS="$AL_OMP" "$TD/certify_al_inertia" --verify certs/al_inertia_shifts.json
OMP_NUM_THREADS=1 python3 verify_h14.py
