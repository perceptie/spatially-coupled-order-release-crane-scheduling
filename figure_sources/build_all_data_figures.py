#!/usr/bin/env python3
"""Regenerate all 9 quantitative data figures (Figs. 2, 4-9, S3, S4) from data/ into figures_rebuilt/."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = [
    "build_fig02_bounds_residual.py",
    "build_fig04_paired_hoarding.py",
    "build_fig05_depth_leadtime.py",
    "build_fig06_coupling_release.py",
    "build_fig07_disruption_recovery.py",
    "build_fig08_exact_scaling.py",
    "build_fig09_transfer_tradeoff.py",
    "build_figS3_node_trajectories.py",
    "build_figS4_disruption_wip.py",
]

for name in SCRIPTS:
    print(f"==> Running {name}")
    subprocess.run([sys.executable, str(HERE / name)], check=True)
print("All quantitative figures regenerated into figures_rebuilt/.")
