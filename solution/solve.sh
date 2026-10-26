#!/bin/bash
set -euo pipefail
mkdir -p /app/epatlas
cp /solution/reference_solver.py /app/epatlas/solver.py
chmod 0755 /app/epatlas/solver.py
