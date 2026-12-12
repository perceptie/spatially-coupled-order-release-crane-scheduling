# When should assembly begin? Order release and shared-rail crane scheduling in shipbuilding

[Zixi Wang](https://orcid.org/0009-0005-0050-1598) and [Weimin Wu](https://orcid.org/0000-0002-1958-1920) · Zhejiang University · Correspondence [Weimin Wu](mailto:wmwu@iipc.zju.edu.cn)

A block holds the same patch of ground from its first inbound lift until a crane picks it up for erection. Does starting fewer blocks help the last vessels leave sooner?

In eight paired runs on a 16-vessel programme, both release policies used fewer block-days than ungated scheduling on every seed. Deferring unopened future work at 50% occupancy delayed the last basin changeover by **7.74 days** on average. Timing first entries to hull readiness and ranking component lifts by latest start brought it forward by **7.65 days**. [Figure 4](figures/fig04_timing.pdf) follows the two assemblies that each need 60 days. The [Online Supplement](supplement/Online_Supplement.pdf) gives the proofs, assumptions and individual finishes.

## Check the results

Run in the repository root with Python 3.10 or later. Verification uses only the standard library.

```sh
python3 -I -B verify_results.py
```

The eight checks verify the 52 data files against [their SHA-256 digests](manifest_sha256.json), test 4,990 rational linear programming certificates and compare recorded stage times against integer lower bounds. They also reconstruct the principal comparisons in Panels A–E. The last stage bound is 32,643,153,000,000 microseconds (377.814271 days). All 203 archived schedule–stage comparisons and the 1,536 stages of 192 complete physical runs respect their corresponding bounds.

The verifier works from the released results. It reads the outcomes of the integer searches and physical audits. Rerunning the industrial controller, reconstructing its continuous trajectories or solving the original branch-and-bound problems would require confidential inputs.

## Navigate the evidence

| Question | Records | How to read them |
|---|---|---|
| When does release change delivery? | [Panels A–C](data/panels_abc_sanitized.json) and [two unfinished prefixes](data/panel_a_prefix_summaries.json) | The ledger contains 73 nominal and comparison attempts, 12 fixed-origin records and 120 shock runs. Table S11 identifies the missing nominal finishes. Search comparisons use only jointly completed seeds. |
| Does the choice of release event matter? | [Figure 6](figures/fig06_coupling.pdf) and Table S15 | At a fixed origin, holding ground until delivery postponed the last changeover by 4.43 days relative to pickup. The rail and space counterfactuals use the same start. |
| What changes under disruption? | [Figure 7](figures/fig07_recovery.pdf) and Table S16 | The promoted policy finished ahead of ungated scheduling in 24 of 24 comparisons. Its change from nominal was not consistently smaller. The 120 disrupted finishes yield 114 nominally matched changes. The [cumulative solver clock](data/reveal_clock.json) includes 32 failed calls across eight rounds. For CSCO++ the scenario medians are 50, 36 and 221 ms. |
| How do results vary with layout? | [Panel D results](data/panel_d_transfer_summary.json) and [generated inputs](data/panel_d_generated_topologies/) | Five policies on 14 layouts with three starts each yield 210 runs. Among 36 paired completions, continuous date screening reduced block-days in 30 cases. Of those, 17 ended earlier and 13 later. Including [open reservations](data/horizon_wip.json) through each finish gives 36 reductions. The adaptive trigger completed 42 of 42 starts. |
| Which small decisions close at a physical lower bound? | [Panel E](data/panel_e_exact_bounds/) and [restricted endpoints](data/panel_e_exact_bounds/restricted_endpoints.json) | Full-motion reconstructions closed six pools. Audited restricted schedules closed four more. Each solver interval in pools 6 and 7 was 1.685822 seconds wide. A separate adjustment of the delivery interval closed both, yielding twelve local certificates under the stated motion assumptions. |

### Three details for replication

* The original shock ledger records first feasibility within the successful call. Add all earlier solver calls in that reveal round for Table 5 and Figure 7. This clock excludes pool construction, time between calls and validation.
* Figure 9 counts the 30 target blocks. The sensitivity file separates completed occupancy from future blocks still on site at the end. It includes 174 completed layout runs and the 24 runs on two successive configurations.
* In Panel E the crane slot in a stage witness follows the current order by availability and last task. Carry the physical identities through each permutation. For the separate retiming check the verifier recomputes the minimum interval from the released closing fraction and leg duration. It checks the reported audit outcomes and objective against the original bound. The adjusted paths were checked locally on confidential inputs.

## Rebuild the figures

With Matplotlib and NumPy installed, run

```sh
python3 figure_sources/build_all_data_figures.py
```

The script writes ten PDF and 300 dpi PNG pairs to `figures_rebuilt/`. It uses Arial where available and falls back to DejaVu Sans. Figure S1 uses the dimensions in Table S2. The basin outline is schematic. To rebuild selected figures, append identifiers such as `fig04 figS3`.

[Figure sources](figure_sources/) also include editable PowerPoint files for [the yard](figure_sources/fig01_first_lift.pptx), [the reservation timeline](figure_sources/fig02_commitment.pptx) and [the release decision](figure_sources/fig03_release.pptx). The first contains three rendered illustrations. The [exported figures](figures/) follow printed numbering from 1 to 9 and S1 to S4.

## Access and licence

The release contains anonymised numerical records and synthetic instances. Original production records, facility geometry files, identifiers, full precedence tables, proprietary software and event traces remain confidential. Requests for additional verification access can be directed to the corresponding author and require facility approval.

The [licence](LICENSE) covers code under MIT and released data, certificates, benchmarks and figures under CC BY 4.0.
