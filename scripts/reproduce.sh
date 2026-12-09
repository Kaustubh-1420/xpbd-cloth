#!/usr/bin/env bash
# Rebuild, test, rerun every experiment and regenerate every figure in docs/.
# Run from the repository root. The solver-cost experiment takes about 20 minutes, the
# width sweep about 2.
set -euo pipefail

cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure

python3 -m venv .venv
.venv/bin/pip install -q -r requirements.txt

./build/xpbd_hang
./build/xpbd_energy
./build/xpbd_bending_figure
./build/xpbd_solver_cost
./build/xpbd_timing
./build/xpbd_stability
./build/xpbd_residual
./build/xpbd_width_sweep

.venv/bin/python scripts/render.py out/hang --gif out/hang.gif --every 2 --fps 15
.venv/bin/python scripts/plot_energy.py
.venv/bin/python scripts/plot_bending.py
.venv/bin/python scripts/plot_solver_cost.py
.venv/bin/python scripts/plot_residual.py

mkdir -p docs
cp out/hang.gif out/energy.png out/bending.png out/solver_cost.png out/residual.png docs/
echo "done: figures in docs/"
