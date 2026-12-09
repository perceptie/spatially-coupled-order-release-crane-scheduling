# Spatially Coupled Order Release and Multi-Crane Scheduling in Heavy Assembly

Anonymized numerical datasets, exact rational lower-bound proof certificates, generated $K=3\text{--}6$ benchmark configurations, standalone verification suite, reproducible figure sources, and Online Supplement accompanying:

> **Zixi Wang** and **Weimin Wu** (Corresponding author, `wmwu@iipc.zju.edu.cn`),  
> *Spatially Coupled Order Release and Multi-Crane Scheduling in Heavy Assembly: Physical Bounds, Disruption Recovery, and Full-Horizon Decision Support*,  
> The State Key Laboratory of Industrial Control Technology, Institute of Cyber-Systems and Control, Zhejiang University, Hangzhou 310027, China.

## Repository Contents

| Path | Description |
|---|---|
| `verify_results.py` | Standalone Python 3 standard-library verifier checking all SHA-256 digests and independently recomputing all 8 verification suites across Panels A–E (zero third-party dependencies). |
| `manifest_sha256.json` | SHA-256 digests and byte lengths for every machine-readable dataset under `data/`. |
| `data/panels_abc_sanitized.json` | Complete anonymized audited receipt ledger for all 205 full-horizon industrial runs (Panel A: 73 nominal/ablation/WLC runs; Panel B: 12 fixed-origin coupling, pickup-vs-delivery, and lead-time runs; Panel C: 120 blind-onset mid-horizon shock runs across S1/S2/S3). |
| `data/panel_a_prefix_summaries.json` | Audited zero-violation Batch-8 beam-exhaustion prefix logs for Mode 3 (`CSCO++` seed 303, `CSCO_PGB++` seed 73). |
| `data/panel_d_transfer_summary.json` | Audited outcomes for all 210 generated $K=3\text{--}6$ transfer runs (14 configurations $\times$ 3 seeds), 24 two-batch adaptive threshold sweep runs, 6 reversed-ID/$5\,\mathrm{m}$-clearance stress runs, and 64 single-decision latency runs. |
| `data/panel_d_generated_topologies/` | Synthetic generated $K=3\text{--}6$ multi-crane and multi-yard benchmark inputs (14 transfer configurations, 60-block two-batch sweep instance, and positive-clearance/reversed-ID stress instances). |
| `data/panel_e_exact_bounds/` | Exact zero-float physical lower-bound certificates ($L_0\text{--}L_6$, 8 stages, 203 archived stage checks), all 4,990 exact rational LP primal–dual optimality certificates across 927 ordinary grand blocks (`L2_joint_certificates.json.gz`), 12 reduced-pool certificates, 61 full-motion MILP audit records, 9-family row-valid big-$M$ domain ranges, and rolling-round headroom counts. |
| `figure_sources/` | Portable Python scripts (`ijpr_style.py`, `build_all_data_figures.py`, `build_fig02..09`, `build_figS3..S4`) reproducing all quantitative figures directly from `data/`, plus editable PowerPoint sources (`fig01_physical_setting.pptx`, `fig03_architecture.pptx`, `figS2_semantics.pptx`). |
| `figures/` | Publication-grade metadata-free vector PDFs and 300-dpi PNGs for Figs. 1–9 and Figs. S1–S4 (named by printed figure number). |
| `supplement/` | Complete Online Supplement (`Online_Supplement.pdf`, Sections S1–S4, Tables S1–S16, Figs. S1–S4). |

## Quickstart Verification

### 1. Recompute All Proofs, Statistical Tests, and Bounds (Python Standard Library Only)

```bash
python3 -I -B verify_results.py
```

`verify_results.py` validates every SHA-256 digest in `manifest_sha256.json` and independently verifies:
1. **Zero-float physical bounds & exact rational LPs**: $L_0\text{--}L_6$ ($L_6 = 32{,}643{,}153{,}000{,}000~\mu\mathrm{s} = 3{,}627{,}017/9{,}600 = 377.814271~\mathrm{days}$), all 203/203 archived stage checks (zero violations), and all **4,990/4,990** exact rational LP primal feasibility, dual sign validity, stationarity, and primal–dual equality certificates via `fractions.Fraction` ($\sum = 7{,}447{,}423{,}843/288{,}000{,}000$ crane-days).
2. **Unified stage lower-bound verification**: all **1,536/1,536** integer-microsecond stage completions across 192 non-counterfactual completed chains in Panels A–C strictly obey $L_6$ (minimum margin $9.195 \times 10^9~\mu\mathrm{s}$).
3. **Panel A nominal delivery, search-depth ablation, and WLC contrast**: exact two-sided sign-flip permutation $p$-values and Holm step-down adjustments (`CSCO+` vs `CSCO` $-7.65~\mathrm{d}$, $8/8$, $p=0.0078$, Holm $p=0.0234$; `CSCO++` vs `CSCO` $-11.37~\mathrm{d}$, $7/7$, $p=0.0156$; `CSCO_CAP50` vs `CSCO` $+7.74~\mathrm{d}$, $0/8$; within-mode LNS $-1.18~\mathrm{d}$ and $-1.56~\mathrm{d}$; zero $>50~\mathrm{d}$ excess dwell across 14/14 completed Mode 3 chains).
4. **Panel B fixed-origin coupling & release semantics**: $2 \times 2$ Rail $\times$ Yard interaction ($+3.51~\mathrm{d}$ at N4, $+0.67~\mathrm{d}$ at N8), delivery-vs-pickup release shift ($+4.43~\mathrm{d}$), and seed-42 pure threshold shift ($-5.69~\mathrm{d}$).
5. **Panel C blind-onset disruption recovery (120/120)**: 120/120 certified recoveries (`215,728` safe cuts, 120/120 reveal-round feasibility), `CSCO++` (24/24) $8/8$ wins per scenario ($-10.53$, $-12.95$, $-9.46~\mathrm{d}$ vs stressed `CSCO`, Holm $p=0.0234$) with scenario-median replanning latencies of `50 / 36 / 160 ms`.
6. **Panel D structural transfer ($K=3\text{--}6$) & WIP–makespan trade-off**: 42/42 (100%) completion under occupancy-triggered admission, exact 36-pair WIP–makespan cross-tabulation (`30/36` lower WIP: `13` slower, `17` faster; `18/36` slower overall), and 64 single-decision latency runs.
7. **Panel E exact short-window certificates & headroom**: 10/12 closed reduced pools (`1.686 s` width on Pools 6–7), 12,437 witness rows (zero violations), zero big-$M$ domain violations, and rolling-round headroom counts (`55/1,557` gated; `40/1,859` ungated).

### 2. Regenerate All Quantitative Figures

Requires Python 3 with `matplotlib`:

```bash
python3 figure_sources/build_all_data_figures.py
```

Regenerated PDF and 300-dpi PNG files are written to `figures_rebuilt/`.

## Confidentiality and Data Availability

All datasets in this repository are fully anonymized numerical summaries, exact rational proof certificates, and synthetic $K=3\text{--}6$ benchmark configurations. Underlying proprietary shipyard production records, vessel identifiers, raw facility CAD layouts, full production precedence edge tables, proprietary industrial controller binaries, and raw per-event execution traces remain confidential under the partner facility's non-disclosure agreement and cannot be publicly redistributed; qualified researchers seeking verification access may contact the corresponding author (`wmwu@iipc.zju.edu.cn`) subject to facility NDA approval.

## License

Code and scripts are licensed under the **MIT License**; anonymized numerical datasets, proof certificates, generated benchmark configurations, and figures are licensed under **CC BY 4.0** (see [LICENSE](LICENSE)).
