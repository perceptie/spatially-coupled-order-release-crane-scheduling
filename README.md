# Coordinating order release and shared-rail crane scheduling in ship block assembly

[Zixi Wang](https://orcid.org/0009-0005-0050-1598) ([zixi.wang@zju.edu.cn](mailto:zixi.wang@zju.edu.cn)) and [Weimin Wu](https://orcid.org/0000-0002-1958-1920) ([wmwu@iipc.zju.edu.cn](mailto:wmwu@iipc.zju.edu.cn), corresponding author) · The State Key Laboratory of Industrial Control Technology, Institute of Cyber-Systems and Control, Zhejiang University, Hangzhou 310027, China

A ship block occupies its site from dispatch for the first component lift until pickup for erection. A yard can therefore hold the same number of blocks for the same time under two schedules and still be in very different positions when the basin opens.

In eight paired offline runs of a 16-vessel program, both controls on new starts reduced occupied block-days on every seed relative to the unscreened policy (CSCO). Deferring future starts at 50% occupancy (CAP50) delayed the final changeover by **7.74 days** on average. The date policy (CSCO+) changed admission and priority together and brought the final changeover forward by **7.65 days**. It finished earlier than CAP50 in all eight pairs and used fewer block-days in five. [Figure 5](figures/fig05_release.pdf) shows the individual comparisons.

The comparison uses the first-dispatch dwell convention. [Table S22](supplement/Online_Supplement.pdf) documents the timing definitions and sensitivity to a later start. These dates describe model schedules. They do not measure changes in production at a shipyard.

The [online supplement](supplement/Online_Supplement.pdf) gives the model, proofs, numerical checks and individual outcomes. The records support a retrospective analysis of the same experiments. No industrial controller or raw event log is distributed here.

Release tag for this paper: `paper-20261227`.

## What can still be achieved at changeover?

For each block in the next configuration, add its **remaining required dwell** to a lower bound on the time from the start of its erection approach to the next changeover. The maximum over blocks is a lower bound on the interval still needed. A target below that bound is impossible from the current state. Meeting the bound also depends on space, resources and the sequence of lifts.

Table S21 uses the time taken by a second policy as the target, matching seed and configuration. The two clocks start at their respective changeovers. The 56 comparisons in each direction cover configurations 2–8 of eight programs and share histories.

| State at changeover | Target duration | Ruled out by remaining dwell alone | Ruled out including downstream work |
|---|---|---:|---:|
| CAP50 | CSCO+ | 2/56 | 13/56 |
| CSCO+ | CAP50 | 1/56 | 3/56 |

In Figure 5b a diamond marks an exclusion by dwell alone. A filled circle requires the downstream work as well. An open circle leaves the target undecided. No duration was excluded in configurations 2–5. A missed interval does not imply a later finish for the whole program. CSCO+ could not match seven of the 56 CSCO intervals from its own states but finished ahead of CSCO on every seed.

The [changeover records](data/changeover_bounds.json) give stage summaries for 64 completed nominal runs and path lengths for the 18 blocks requiring at least 50 days. Their published entry times suffice to reproduce all exclusions in the six ordered comparisons among CSCO, CAP50 and CSCO+. The [residence records](data/residence.json) summarize 59,328 reservations. Elapsed required dwell at basin access is a calendar measure. Moving a day of required dwell across a changeover leaves total occupied block-days unchanged if all other durations remain fixed.

## Verify the results

From the repository root, use Python 3.10 or later. Only the standard library is needed.

```sh
python3 -I -B verify_results.py
```

Ten suites check the [56 file digests](manifest_sha256.json), test 4,990 LP certificates in rational arithmetic, compare stage times with reported integer bounds and reproduce the main policy comparisons. The eighth changeover bound is 32,643,153,000,000 microseconds (377.814271 days). All 203 archived comparisons and 1,536 stages of 192 complete physical runs respect their respective bounds.

The verifier checks the released witnesses, summaries and audit outcomes. Reconstructing all paths, recomputing the site geometry, re-solving the original branch-and-bound problems and replaying the continuous crane trajectories require restricted inputs. Changeover dates are recorded to whole seconds in microsecond units. The verifier accounts for this precision and the rounding of the published long-block entry dates.

## Find a result

| Study | Files and tables | Scope |
|---|---|---|
| Nominal operations | [Program ledger](data/panels_abc_sanitized.json), [incomplete prefixes](data/panel_a_prefix_summaries.json), [termination and waiting records](data/decision_events.json), Tables S11–S14 and S17–S21 | The ledger covers 73 nominal and comparison attempts, 12 fixed-origin records and 120 disrupted runs. Seven runs reached the outer time limit and two promoted schedules ended in construction exhaustion. Paired changes use common completions. |
| Controlled comparisons | [Search and release](figures/fig06_search.pdf), [coupling](figures/figS6_coupling.pdf), Tables S13 and S15 | On seed 42 with origins fixed, a ten-day screen advanced completion by 5.69 days at fixed ranking. Holding sites through delivery instead of pickup delayed it by 4.43 days. |
| Disruption | [Reveal clock](data/reveal_clock.json), [progress histories](figures/figS7_progress.pdf), Table S16 | The 120 disrupted finishes yield 114 matched changes from nominal. The promoted policy finished ahead of CSCO in all 24 disrupted comparisons. Its increase from nominal was not consistently smaller. The solver clock includes 32 earlier failed calls in eight rounds. Medians for CSCO++ are 50, 36 and 221 ms. |
| Transfer | [Layout results](data/panel_d_transfer_summary.json), [generated inputs](data/panel_d_generated_topologies/), [open reservations](data/horizon_wip.json), Tables S6–S8 | Five policies, 14 layouts and three starts give 210 runs. Continuous screening reduced target block-days in 30 of 36 pairs. Including future blocks still present at each finish gives 36 reductions, with 18 earlier and 18 later finishes. The adaptive trigger completed 42 of 42 starts. |
| Physical and local bounds | [Certificates](data/panel_e_exact_bounds/), [bound components](data/panel_e_exact_bounds/pool_levels.json), [restricted endpoints](data/panel_e_exact_bounds/restricted_endpoints.json), [local benchmarks](figures/figS3_benchmarks.pdf), Tables S3–S5 | Six full-motion solutions and four additional restricted schedules attained the corresponding lower bounds. In pools 6 and 7 the pre-adjustment gap was 1.685822 seconds. Two separately retimed and audited witnesses closed these gaps under the stated motion assumptions. The certificates cover the primary objective on fixed decision pools. |

The program computing times in Table 4 sum the time from the start of each solver phase through internal validation. Pool preparation and handover fall outside this clock. Industrial solver calls had a nominal 30-second budget, reduced to 12 seconds for warm starts and individual dispatch trials.

In the 46 complete nominal programs of the six matched controller variants, 33,380 of 73,811 timed rounds began with individual trials inside the pool. In 32,356 rounds these succeeded. A later trial outside the pool can occur in the same round. Table S17 reports both routes. Counts of feasible calls alone cannot establish how often a policy screen changed the dispatch.

All 120 first feasible plans have the same round number as disclosure. The [waiting records](data/decision_events.json) distinguish this round number from the simulated clock. In the outage run for PGB++ on seed 303, 11.35 simulated hours passed after disclosure before the first solver call. The reported solver times exclude simulated waiting.

In the stage witnesses the crane slot follows the current order by availability and last task. Track physical identities through each permutation. For the two retimed schedules the verifier uses the closing fraction and the leg duration to recover the minimum interval. The detailed path checks were carried out on the restricted records.

## Figures and earlier figure sources

All 15 [exported figures](figures/) (vector PDF and 300 dpi PNG at 143.4 mm printed width) follow the final manuscript order from Figures 1 to 8 and Supplementary Figures S1 to S7, matching the article and [online supplement](supplement/Online_Supplement.pdf).

The `figure_sources/` directory retains the earlier Matplotlib and PowerPoint sources used during manuscript development (following the earlier 9-main / 6-supplement numbering). With Matplotlib and NumPy installed, run

```sh
python3 figure_sources/build_all_data_figures.py
```

The script writes eleven pairs of PDF and 300 dpi PNG files to `figures_rebuilt/`. To select figures, append identifiers such as `fig05 figS3`. The reference build uses Python 3.12.14, NumPy 2.5.5, Matplotlib 3.11.2 and Arial. The fallback is DejaVu Sans. Font and library versions can change layout and file hashes. Figure S1 uses the dimensions in Table S2 and a schematic outline of the basin.

Four editable PowerPoint files cover [the yard](figure_sources/fig01_yard.pptx), [residence times](figure_sources/fig02_residence.pptx), [the rolling decision](figure_sources/fig03_scheduling.pptx) and [rail movements](figure_sources/figS2_rail.pptx). The first incorporates four rendered views.

## Access and license

The release contains anonymized numerical records and synthetic instances. Table S2 and Figure S1 retain the six simplified usable rectangles, initial hook positions and reach limits in meters. The basin outline and the rendered views illustrate the model. Original production records, detailed facility files, identifiers, full precedence tables, proprietary software and event traces remain confidential. Requests for additional verification access can be directed to the corresponding author and require facility approval.

The [license](LICENSE) covers code under MIT and the released data, certificates, benchmarks, figures and supplementary documentation under CC BY 4.0.
