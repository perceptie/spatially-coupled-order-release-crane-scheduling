#!/usr/bin/env python3
"""When should assembly begin? Order release and shared-rail crane scheduling in shipbuilding

Recompute the paper's central comparisons using the Python standard library.
Inputs are public aggregates, projected milestones and rational LP certificates.
Trace-level audits and branch-and-bound searches are recorded, not replayed.
"""
from __future__ import annotations

import bisect
import gzip
import hashlib
import itertools
import json
import statistics
import sys
from fractions import Fraction
from pathlib import Path

REPO = Path(__file__).resolve().parent
DATA = REPO / "data"
DAY_US = 86_400_000_000
SEEDS = [17, 42, 73, 101, 202, 303, 404, 505]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sign_flip_p(diffs: list[int]) -> Fraction:
    n = len(diffs)
    obs = abs(sum(diffs))
    ge = sum(
        1
        for signs in itertools.product((-1, 1), repeat=n)
        if abs(sum(s * x for s, x in zip(signs, diffs))) >= obs
    )
    return Fraction(ge, 1 << n)


def holm_adjust(pvals: list[Fraction]) -> list[Fraction]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [Fraction(0)] * m
    running_max = Fraction(0)
    for rank, idx in enumerate(order):
        val = min(Fraction(1), pvals[idx] * (m - rank))
        if val > running_max:
            running_max = val
        adj[idx] = running_max
    return adj


def lift_deficit_area(base_curve: list[list[float]], shock_curve: list[list[float]], onset_d: float = 210.0) -> float:
    grid = sorted({onset_d} | {t for pts in (base_curve, shock_curve) for t, _ in pts if t > onset_d})

    def eval_step(pts: list[list[float]], t: float) -> float:
        i = bisect.bisect_right(pts, [t, float("inf")]) - 1
        return 0.0 if i < 0 else float(pts[i][1])

    return sum((u - t) * max(0.0, eval_step(base_curve, t) - eval_step(shock_curve, t)) for t, u in zip(grid, grid[1:]))


def verify_manifest() -> int:
    manifest = json.loads((REPO / "manifest_sha256.json").read_text(encoding="utf-8"))
    files = manifest["files"]
    actual = {p.relative_to(REPO).as_posix() for p in DATA.rglob("*") if p.is_file() and not p.name.startswith(".")}
    assert len(files) == manifest["file_count"] and actual == set(files)
    for rel, meta in files.items():
        p = REPO / rel
        assert p.exists(), f"Missing file in manifest: {rel}"
        assert p.stat().st_size == meta["bytes"], f"Byte mismatch for {rel}"
        assert sha256_file(p) == meta["sha256"], f"SHA-256 mismatch for {rel}"
    print(f"[PASS] Suite 0: SHA-256 manifest verified ({len(files)}/{len(files)} files exact).")
    return len(files)


def verify_bounds_and_rational_lps() -> list[int]:
    pe = DATA / "panel_e_exact_bounds"
    tlb = json.loads((pe / "tight_physical_lower_bounds.json").read_text(encoding="utf-8"))
    stages = [int(b["bound"]["microseconds"]) for b in tlb["L6_stages"]]
    assert len(stages) == 8 and stages[-1] == 32_643_153_000_000, stages
    assert Fraction(stages[-1], DAY_US) == Fraction(3_627_017, 9_600)
    assert tlb["levels"]["L0"]["microseconds"] == 16_511_400_000_000
    assert tlb["levels"]["L1"]["microseconds"] == 18_681_000_000_000
    assert tlb["levels"]["L2"]["microseconds"] == 19_561_816_050_967
    assert tlb["levels"]["L3"]["microseconds"] == 31_773_600_000_000
    assert tlb["levels"]["L4"]["microseconds"] == 32_396_400_000_000
    assert tlb["levels"]["L5"]["microseconds"] == 32_409_767_000_000
    assert tlb["levels"]["L6"]["microseconds"] == 32_643_153_000_000

    # Verify all 203 archived integer-microsecond stage checks (187 archived + 16 reference = 203)
    arch = tlb["archived_schedule_checks"] + tlb["reference_checks"]
    assert len(arch) == 203 and tlb["checked_schedule_node_pairs"] == 203
    assert all(c["observed_us"] >= c["lower_bound_us"] for c in arch)

    # Independently verify ALL 4,990 exact rational LP certificates across 927 blocks
    with gzip.open(pe / "L2_joint_certificates.json.gz", "rt") as f:
        blocks = json.load(f)
    assert len(blocks) == 927
    cert_count = 0
    zero_inbound = zero_at_source = 0
    total_work_s = Fraction(0)
    for blk in blocks:
        min_obj = None
        for cert in blk["region_rotation_certificates"]:
            c = [Fraction(v) for v in cert["c"]]
            A = [[Fraction(v) for v in row] for row in cert["A"]]
            b = [Fraction(v) for v in cert["b"]]
            x = [Fraction(v) for v in cert["x"]]
            y = [Fraction(v) for v in cert["y"]]
            obj = Fraction(cert["objective"])
            # Primal feasibility: A x <= b
            for row, bi in zip(A, b):
                assert sum(aij * xj for aij, xj in zip(row, x)) <= bi
            # Dual sign validity: y <= 0 (for min c^T x s.t. A x <= b, dual is max b^T y s.t. A^T y = c, y <= 0)
            assert all(yi <= 0 for yi in y)
            # Dual stationarity: A^T y == c
            for j in range(len(c)):
                lhs = sum(A[i][j] * y[i] for i in range(len(A)))
                assert lhs == c[j], (lhs, c[j])
            p_val = sum(cj * xj for cj, xj in zip(c, x))
            d_val = sum(bi * yi for bi, yi in zip(b, y))
            assert p_val == d_val == obj
            # At zero inbound time the centre is forced to the entry point.
            ux, uy = b[0]/A[0][0], b[2]/A[2][1]
            t_out = obj / c[3]
            alternative = (ux, uy, Fraction(0), t_out)
            zero_at_source += (x[2] == 0)
            zero_inbound += all(sum(ai * xi for ai, xi in zip(row, alternative)) <= bi
                                for row, bi in zip(A, b))
            if min_obj is None or obj < min_obj:
                min_obj = obj
            cert_count += 1
        assert min_obj == Fraction(blk["minimum_work_seconds"])
        total_work_s += min_obj
    assert cert_count == 4990
    assert (zero_at_source, zero_inbound) == (1449, 1657), (zero_at_source, zero_inbound)
    assert total_work_s / 86_400 == Fraction(7_447_423_843, 288_000_000)
    print(f"[PASS] Suite 1: L0-L6 exact bounds, 203 archived checks (0 viol.), and {cert_count:,}/4,990 rational LP certificates, 1,449 stored and 1,657 attainable zero inbound times verified.")
    return stages


def verify_panels_abc(stage_floors: list[int]) -> None:
    abc = json.loads((DATA / "panels_abc_sanitized.json").read_text(encoding="utf-8"))
    recs = abc["records"]
    assert len(recs) == 205

    # Stage lower-bound checks across all 192 non-counterfactual completed chains
    non_cf_comp = [r for r in recs if r["complete"] and not r["counterfactual"]]
    assert len(non_cf_comp) == 192
    margins = [r["metrics"]["node_time_us"][f"N{i}"] - f for r in non_cf_comp for i, f in enumerate(stage_floors, 1)]
    assert len(margins) == 1536 and min(margins) == 9_195_000_000
    print(f"[PASS] Suite 2: 1,536/1,536 unified non-counterfactual stage checks >= L6 (min margin {min(margins)/DAY_US:.4f} d).")

    # Panel A checks
    pa = {(r["policy"], r["seed"]): r for r in recs if r["panel"] == "runs_panel_a"}
    pa_cert = {k: r for k, r in pa.items() if r["certified"]}
    assert sum(1 for r in pa.values() if r["complete"]) == 64
    assert sum(r["safe_cuts_checked"] for r in pa.values()) == 123_802

    def mean_n8(pol: str) -> float:
        vals = [pa_cert[(pol, s)]["metrics"]["nodes_days"]["N8"] for s in SEEDS if (pol, s) in pa_cert]
        return statistics.mean(vals)

    assert round(mean_n8("PR"), 2) == 486.70
    assert round(mean_n8("LEGACY_BEAM"), 2) == 465.47
    assert round(mean_n8("CSCO"), 2) == 427.32
    assert round(mean_n8("CSCO_CAP50"), 2) == 435.06
    assert round(mean_n8("CSCO_PGB+"), 2) == 420.85
    assert round(mean_n8("CSCO_PGB++"), 2) == 417.58
    assert round(mean_n8("CSCO+"), 2) == 419.67
    assert round(mean_n8("CSCO++"), 2) == 415.95

    # Exact paired sign-flip & Holm checks
    def paired_us(a: str, b: str, seeds: list[int] = SEEDS) -> list[int]:
        return [
            pa_cert[(a, s)]["metrics"]["node_time_us"]["N8"] - pa_cert[(b, s)]["metrics"]["node_time_us"]["N8"]
            for s in seeds
            if (a, s) in pa_cert and (b, s) in pa_cert
        ]

    d_cplus = paired_us("CSCO+", "CSCO")
    d_cpp = paired_us("CSCO++", "CSCO")
    d_pp_vs_p = paired_us("CSCO++", "CSCO+")
    assert len(d_cplus) == 8 and round(statistics.mean(d_cplus) / DAY_US, 2) == -7.65
    assert len(d_cpp) == 7 and round(statistics.mean(d_cpp) / DAY_US, 2) == -11.37
    p_adm = [sign_flip_p(d_cplus), sign_flip_p(d_cpp), sign_flip_p(d_pp_vs_p)]
    h_adm = holm_adjust(p_adm)
    assert p_adm[0] == Fraction(1, 128) and h_adm[0] == Fraction(3, 128)
    assert p_adm[1] == Fraction(1, 64) and h_adm[1] == Fraction(1, 32)

    d_cap50 = paired_us("CSCO_CAP50", "CSCO")
    assert len(d_cap50) == 8 and round(statistics.mean(d_cap50) / DAY_US, 2) == +7.74 and sign_flip_p(d_cap50) == Fraction(1, 128)

    d_lns1 = paired_us("CSCO+", "CSCO_PGB+")
    d_lns3 = paired_us("CSCO++", "CSCO_PGB++")
    assert len(d_lns1) == 8 and round(statistics.mean(d_lns1) / DAY_US, 2) == -1.18
    assert len(d_lns3) == 6 and round(statistics.mean(d_lns3) / DAY_US, 2) == -1.56
    # Mode 3 vs CSCO on exact 6 joint seeds
    s6 = [s for s in SEEDS if ("CSCO++", s) in pa_cert and ("CSCO_PGB++", s) in pa_cert]
    assert len(s6) == 6 and round(statistics.mean(paired_us("CSCO++", "CSCO", s6)) / DAY_US, 2) == -10.81

    # A paired contrast must use the same runs for both WIP and finish.
    assert all(x < 0 for x in d_cplus) and all(x > 0 for x in d_cap50)
    assert round(statistics.mean(paired_us("CSCO+", "CSCO_CAP50")) / DAY_US, 2) == -15.39
    assert round(statistics.mean(paired_us("CSCO+", "CSCO_PGB+", s6)) / DAY_US, 2) == -4.85
    for policy, wip, entry, approach in [
        ("CSCO_CAP50", -1406, (7.76, 6.10), (7.75, 6.09)),
        ("CSCO+", -1644, (-4.73, -7.05), (-4.76, -7.08)),
    ]:
        pairs = [(pa_cert[policy, s]["metrics"], pa_cert["CSCO", s]["metrics"]) for s in SEEDS]
        work = [m["yard"]["occupied_block_days"] - ref["yard"]["occupied_block_days"] for m, ref in pairs]
        assert max(work) < 0 and round(statistics.mean(work)) == wip
        def long_block(m, b):
            row, = (r for r in m["long_dwell_entries"] if r["batch"] == b and r["req_dwell_d"] == 60)
            return row
        for key, expected in (("first_entry_d", entry), ("carry_start_d", approach)):
            for b, target in zip((6, 7), expected):
                shift = [long_block(m, b)[key] - long_block(ref, b)[key] for m, ref in pairs]
                assert round(statistics.mean(shift), 2) == target
                if policy == "CSCO_CAP50":
                    assert min(shift) > 0
    p_wlc = [sign_flip_p(paired_us(a, b)) for a, b in (
        ("CSCO_CAP50", "CSCO"), ("CSCO++", "CSCO_CAP50"), ("CSCO++", "PR"),
        ("CSCO++", "LEGACY_BEAM"), ("CSCO_PGB++", "CSCO_PGB+"))]
    assert round(float(holm_adjust(p_wlc)[0]), 4) == .0391
    assert all(round(float(p), 4) == .9375 for p in holm_adjust([sign_flip_p(d_lns1), sign_flip_p(d_lns3)]))

    # Zero >50 d excess dwell across all 14 completed Mode 3 chains
    assert all(pa_cert[(pol, s)]["metrics"]["dwell"]["count_gt50"] == 0 for pol in ("CSCO++", "CSCO_PGB++") for s in SEEDS if (pol, s) in pa_cert)

    # Prefix summaries check
    pfx = json.loads((DATA / "panel_a_prefix_summaries.json").read_text(encoding="utf-8"))
    assert set(pfx.keys()) == {"A_s303_CSCO++", "A_s73_CSCO_PGB++"}
    assert pfx["A_s303_CSCO++"]["returncode"] == 2 and pfx["A_s73_CSCO_PGB++"]["returncode"] == 2
    print("[PASS] Suite 3: Panel A WIP, both 60-day blocks, nominal means, paired exact sign-flip/Holm tests, zero Mode 3 >50 d hoarding, and prefix logs verified.")

    # Panel B checks
    pb = {r["tag"]: r for r in recs if r["panel"] == "runs_panel_b"}
    assert len(pb) == 12 and all(r["certified"] for r in pb.values())
    m00 = pb["B_s42_poc_M00_RELAX_BOTH"]["metrics"]["nodes_days"]
    m10 = pb["B_s42_poc_M10_RELAX_YARD"]["metrics"]["nodes_days"]
    m01 = pb["B_s42_poc_M01_RELAX_RAIL"]["metrics"]["nodes_days"]
    m11 = pb["B_s42_fixed_CSCO_M11"]["metrics"]["nodes_days"]
    dlv = pb["B_s42_poc_RELEASE_DELIVERY"]["metrics"]["nodes_days"]
    assert round(m11["N4"] - m10["N4"] - m01["N4"] + m00["N4"], 2) == +3.51
    assert round(m11["N8"] - m10["N8"] - m01["N8"] + m00["N8"], 2) == +0.67
    assert round(dlv["N8"] - m11["N8"], 2) == +4.43
    l10 = pb["B_s42_fixed_L10"]["metrics"]["nodes_days"]["N8"]
    linf = pb["B_s42_fixed_Linf"]["metrics"]["nodes_days"]["N8"]
    assert round(l10 - linf, 2) == -5.69
    print("[PASS] Suite 4: Panel B 12/12 fixed-origin 2x2 factorial (+3.51/+0.67 d), delivery shift (+4.43 d), and pure threshold (-5.69 d) verified.")

    # Panel C checks (all 120/120 stress runs)
    pc = {(r["scenario"], r["policy"], r["seed"]): r for r in recs if r["panel"] == "runs_panel_c"}
    assert len(pc) == 120
    assert all(r["complete"] and r["certified"] and r["disruption_verified"] for r in pc.values())
    assert all(r["metrics"]["disruption_audit"]["first_replan_feasible"] for r in pc.values())
    assert sum(r["safe_cuts_checked"] for r in pc.values()) == 215_728

    expected_shock_leads = {
        "S1_crane48h": (-10.53, -10.03),
        "S2_delay5d": (-12.95, -12.32),
        "S3_compound": (-9.46, -8.20),
    }
    for sc, (exp_pp, exp_pgb) in expected_shock_leads.items():
        d_pp = [pc[(sc, "CSCO++", s)]["metrics"]["node_time_us"]["N8"] - pc[(sc, "CSCO", s)]["metrics"]["node_time_us"]["N8"] for s in SEEDS]
        d_pgb = [pc[(sc, "CSCO_PGB++", s)]["metrics"]["node_time_us"]["N8"] - pc[(sc, "CSCO", s)]["metrics"]["node_time_us"]["N8"] for s in SEEDS]
        assert round(statistics.mean(d_pp) / DAY_US, 2) == exp_pp and sign_flip_p(d_pp) == Fraction(1, 128)
        assert round(statistics.mean(d_pgb) / DAY_US, 2) == exp_pgb and sign_flip_p(d_pgb) == Fraction(1, 128)
        assert all(x < 0 for x in d_pp) and all(x < 0 for x in d_pgb)

    # Separate the disrupted policy gap from the change relative to each nominal run.
    def finish(r):
        return r["metrics"]["node_time_us"]["N8"]
    matched = 0
    for sc, expected_did, expected_deficit in zip(expected_shock_leads, (.95, -.65, 1.66), (5413, 4097, 7509)):
        delta = {(p, s): finish(r) - finish(pa_cert[p, s]) for (q, p, s), r in pc.items()
                 if sc == q and (p, s) in pa_cert}
        matched += len(delta)
        did = [delta["CSCO++", s] - delta["CSCO", s] for s in SEEDS if ("CSCO++", s) in delta]
        assert len(did) == 7 and round(statistics.mean(did) / DAY_US, 2) == expected_did
        assert round(float(sign_flip_p(did)), 4) >= .5156
        gaps = [lift_deficit_area(pa_cert[p, s]["metrics"]["lift_progress_curve"],
                                  pc[sc, p, s]["metrics"]["lift_progress_curve"])
                for p, s in delta if p == "CSCO++"]
        assert round(statistics.mean(gaps)) == expected_deficit
    assert matched == 114
    for p in ("PR", "LEGACY_BEAM", "CSCO", "CSCO_PGB++", "CSCO++"):
        comp = [finish(pc["S3_compound", p, s]) - finish(pc["S1_crane48h", p, s])
                - finish(pc["S2_delay5d", p, s]) + finish(pa_cert[p, s]) for s in SEEDS if (p, s) in pa_cert]
        assert round(float(sign_flip_p(comp)), 4) >= .0938

    # Replan medians for CSCO++ across S1, S2, S3
    meds_pp = [
        round(statistics.quantiles([pc[(sc, "CSCO++", s)]["metrics"]["disruption_audit"]["first_replan_first_feasible_ms"] for s in SEEDS], method="exclusive")[1])
        for sc in ("S1_crane48h", "S2_delay5d", "S3_compound")
    ]
    assert meds_pp == [50, 36, 160], meds_pp

    # The successful call's clock omits prior failed attempts in the same round.
    clock = json.loads((DATA / "reveal_clock.json").read_text(encoding="utf-8"))
    by_key = {(r["scenario"], r["policy"], r["seed"]): r for r in clock}
    assert len(by_key) == len(clock) == 120
    assert sum(bool(r["prior_ms"]) for r in clock) == 8
    assert sum(len(r["prior_ms"]) for r in clock) == 32
    for (sc, p, seed), entry in pc.items():
        r = by_key[sc[:2], p, seed]
        assert r["first_in_success_ms"] == entry["metrics"]["disruption_audit"]["first_replan_first_feasible_ms"]
        assert all(t >= 0 for t in r["prior_ms"])
        assert sum(r["prior_ms"]) + r["first_in_success_ms"] == r["total_ms"]
    for p, medians in (("CSCO++", [50,36,221]), ("CSCO", [48,96,44]), ("PR", [1522,2948,2072]),
                       ("LEGACY_BEAM", [5020,4599,8862]), ("CSCO_PGB++", [46,52,108])):
        assert [round(statistics.median(by_key[sc,p,s]["total_ms"] for s in SEEDS))
                for sc in ("S1","S2","S3")] == medians

    # >50 d anti-hoarding counts across 24 stress runs per arm
    gt50_pgb = sum(pc[(sc, "CSCO_PGB++", s)]["metrics"]["dwell"]["count_gt50"] for sc in ("S1_crane48h", "S2_delay5d", "S3_compound") for s in SEEDS)
    gt50_pp = sum(pc[(sc, "CSCO++", s)]["metrics"]["dwell"]["count_gt50"] for sc in ("S1_crane48h", "S2_delay5d", "S3_compound") for s in SEEDS)
    assert gt50_pgb == 0 and gt50_pp == 1
    print("[PASS] Suite 5: Panel C 120/120 blind-onset recoveries, 8/8 shock leads, 50/36/221 ms solver medians including retries, and anti-hoarding counts verified.")


def verify_panel_d() -> None:
    pd = json.loads((DATA / "panel_d_transfer_summary.json").read_text(encoding="utf-8"))
    topo = pd["topo_records"]
    sd = pd["single_decision_records"]
    assert len(topo) == 240 and sum(1 for r in topo if r["completed"]) == 204
    assert all(r["audit_accepted"] is True for r in topo)
    assert sum(int(r.get("safe_cuts", 0)) for r in topo) == 6_816

    suite = [r for r in topo if r["group"] == "multi_topo_14x3"]
    assert len(suite) == 210
    by_arm = {}
    for r in suite:
        by_arm.setdefault(r["arm"], []).append(r)
    assert sum(r["completed"] for r in by_arm["LEGACY_FULL"]) == 30
    assert sum(r["completed"] for r in by_arm["CSCO"]) == 24
    assert sum(r["completed"] for r in by_arm["CSCO-Cascade"]) == 39
    assert sum(r["completed"] for r in by_arm["CSCO+-Cascade"]) == 39
    assert sum(r["completed"] for r in by_arm["CSCO+-Cascade-Adapt50"]) == 42

    # Paired WIP vs makespan cross-tabulation (36 joint completions: 30 lower WIP -> 13 slower / 17 faster; 18/36 slower overall)
    casc = {(r["topology"], r["seed"]): r for r in by_arm["CSCO-Cascade"] if r["completed"]}
    plus = {(r["topology"], r["seed"]): r for r in by_arm["CSCO+-Cascade"] if r["completed"]}
    joint = sorted(set(casc) & set(plus))
    assert len(joint) == 36
    low_wip = [k for k in joint if plus[k]["occupied_block_days"] < casc[k]["occupied_block_days"]]
    slower_all = [k for k in joint if plus[k]["completion_days"] > casc[k]["completion_days"]]
    slower_in_low = [k for k in low_wip if plus[k]["completion_days"] > casc[k]["completion_days"]]
    assert (len(low_wip), len(slower_in_low), len(low_wip) - len(slower_in_low), len(slower_all)) == (30, 13, 17, 18)

    adapt = {(r["topology"], r["seed"]): r for r in by_arm["CSCO+-Cascade-Adapt50"] if r["certified"]}
    for arm, dt, dw, split in ((plus, -.054, -5.640, (18,0,18)), (adapt, .010, -.127, (12,11,13))):
        times = [arm[k]["completion_days"] - casc[k]["completion_days"] for k in joint]
        wip = [arm[k]["occupied_block_days"] - casc[k]["occupied_block_days"] for k in joint]
        assert (round(statistics.mean(times), 3), round(statistics.mean(wip), 3)) == (dt, dw)
        assert (sum(t < 0 for t in times), times.count(0), sum(t > 0 for t in times)) == split
    assert (sum(w < 0 for w in wip), wip.count(0), sum(w > 0 for w in wip)) == (14, 11, 11)

    # Count open reservations through the individual programme finish as a sensitivity check.
    horizon = json.loads((DATA / "horizon_wip.json").read_text(encoding="utf-8"))
    idx = {(r["topology"], r["seed"], r["arm"]):r for r in horizon}
    assert len(horizon) == len(idx) == 198
    for r in topo:
        if r["group"] in ("multi_topo_14x3", "twobatch60_sweep") and r["certified"]:
            v = idx[r["topology"],r["seed"],r["arm"]]
            assert round(v["closed_days"]*DAY_US) == round(r["occupied_block_days"]*DAY_US)
            assert round(v["closed_days"]*DAY_US)+round(v["open_days"]*DAY_US) == round(v["total_days"]*DAY_US)
    for arm, target in (("CSCO+-Cascade", -26.846),("CSCO+-Cascade-Adapt50", -.565)):
        delta = [idx[t,s,arm]["total_days"]-idx[t,s,"CSCO-Cascade"]["total_days"] for t,s in joint]
        assert round(statistics.mean(delta),3) == target
        if arm == "CSCO+-Cascade":
            assert all(val<0 for val in delta)
            assert all(idx[t,s,arm]["open_count"]==0 and idx[t,s,"CSCO-Cascade"]["open_count"]==2 for t,s in joint)

    # Single-decision latency benchmark (64 runs, 54 feasible)
    assert len(sd) == 64 and sum(1 for r in sd if r["feasible"]) == 54
    print("[PASS] Suite 6: Panel D 210 transfer runs (42/42 Adapt50), 36-pair target-block WIP cross-tab (30/13/17/18), 36/36 lower WIP including open sites, and 64 single-decision runs verified.")


def verify_panel_e() -> None:
    pe_dir = DATA / "panel_e_exact_bounds"
    pe = json.loads((pe_dir / "panel_e_summary.json").read_text(encoding="utf-8"))
    best = pe["exact_pool_best_audited"]
    assert len(best) == 12
    closed = [r for r in best if r["absolute_gap_us"] == 0]
    assert len(closed) == 10
    open_w = sorted(r["absolute_gap_us"] for r in best if r["absolute_gap_us"] > 0)
    assert open_w == [1_685_822, 1_685_822]
    assert pe["witness_rows"] == 12_437 and pe["witness_violations"] == 0

    full = json.loads((pe_dir / "exact_results.json").read_text(encoding="utf-8"))["cases"]
    restricted = json.loads((pe_dir / "restricted_endpoints.json").read_text(encoding="utf-8"))["cases"]
    assert len(full) == len(restricted) == 12
    full_closed, recovered = [], []
    for i, (a, b, target) in enumerate(zip(full, restricted, best), 1):
        assert a["pool"] == b["pool"] == target["pool"]
        lower = a["physical_lb0_us"]
        fa = [r["cost_us"][0] for r in a["runs"] if r["audit_passed"]]
        rb = [r["J0_us"] for r in b["runs"] if r["audit_passed"]]
        assert len(rb) == 2 and min(fa + rb) == target["best_audited_ub0_us"]
        assert min(fa + rb) - lower == target["absolute_gap_us"]
        if lower in fa:
            full_closed.append(i)
        elif lower in rb:
            recovered.append(i)
    assert full_closed == [4, 5, 8, 9, 10, 12] and recovered == [1, 2, 3, 11]
    changes = json.loads((pe_dir / "restricted_endpoints.json").read_text(encoding="utf-8"))["timing_refinements"]
    assert [p["pool"] for p in changes] == [6, 7]
    for change in changes:
        j = change["pool"] - 1
        z, w = change["closing_fraction"]
        duration = change["leg_us"]
        assert 0 < z < w
        gap = max(change["speed_floor_us"], min(duration, (duration*z+w-1)//w))
        assert (gap-1)*w < z*duration <= gap*w
        assert change["new_gap_us"] == gap
        shift = change["original_gap_us"] - gap
        assert shift == change["advance_us"] == best[j]["absolute_gap_us"]
        src, = (r for r in restricted[j]["runs"] if not r["presolve"])
        assert src["audit_passed"] and change["audit_passed"]
        assert src["J0_us"] - shift == change["J0_us"] == full[j]["physical_lb0_us"]
        assert change["one_us_earlier"] == "rail_order_violation"
    assert set(full_closed + recovered + [p["pool"] for p in changes]) == set(range(1, 13))
    runs = [r for section in ("exact", "multi", "probe", "scaling")
            for case in json.loads((pe_dir / (section+"_results.json")).read_text(encoding="utf-8"))["cases"] for r in case["runs"]]
    assert len(runs) == 61 and sum(r["audit_passed"] for r in runs) == 31

    mr = json.loads((pe_dir / "all_base_model_M_ranges.json").read_text(encoding="utf-8"))
    assert mr["exact_domain_formula_violations"] == 0

    hr = json.loads((pe_dir / "rolling_round_headroom.json").read_text(encoding="utf-8"))["regimes"]
    g = hr["gated_csco_plus"]
    assert (g["total"], g["singleton"], g["R1"], g["R2"]["n"], g["R2"]["exact_zero_J0_headroom"], g["R2"]["positive_cap_carry_ge4"]) == (1557, 800, 383, 374, 291, 55)
    u = hr["ungated_csco"]
    assert (u["total"], u["singleton"], u["R1"], u["R2"]["n"], u["R2"]["exact_zero_J0_headroom"], u["R2"]["positive_cap_carry_ge4"]) == (1859, 1221, 357, 281, 217, 40)
    print("[PASS] Suite 7: Panel E 6 full-motion + 4 additional restricted = 10/12 solver closures, 12/12 including two timing refinements, 12,437 witness rows (0 viol.), big-M formula checks, and rolling headroom verified.")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run with assertions enabled (omit -O).")
    verify_manifest()
    stages = verify_bounds_and_rational_lps()
    verify_panels_abc(stages)
    verify_panel_d()
    verify_panel_e()
    print("\nALL 8 VERIFICATION SUITES PASSED WITH ZERO ERRORS.")


if __name__ == "__main__":
    main()
