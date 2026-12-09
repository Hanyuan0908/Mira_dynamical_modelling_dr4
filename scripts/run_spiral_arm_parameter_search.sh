#!/bin/bash
# Spiral-arm parameter search with the adopted bar (user, 2026-12-09); 2 baselines + 512 + 128 evaluations, ~0.6-0.8 min each.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
"$PY" -W ignore spiral_arm_parameter_search_with_adopted_bar.py --run 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama"
