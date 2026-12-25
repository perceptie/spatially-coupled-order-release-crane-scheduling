#!/usr/bin/env python3
"""Coordinating order release and shared-rail crane scheduling in ship block assembly

Recompute the paper's central comparisons using the Python standard library.
Inputs are public aggregates, projected milestones and rational LP certificates.
Trace-level audits and branch-and-bound searches require the private inputs.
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
    events = json.loads((DATA / "decision_events.json").read_text(encoding="utf-8"))
    assert events["schema"]=="programme-exceptions/1"
    exits = events["incomplete_nominal"]
    assert set(exits)=={r["tag"] for r in pa.values() if not r["complete"]}
    assert len(exits)==9 and list(exits.values()).count("outer_timeout")==7
    for r in pa.values():
        if r["tag"] in exits:
            assert exits[r["tag"]]==("process_failed" if r["policy"] in ("CSCO++","CSCO_PGB++") else "outer_timeout")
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
    print("[PASS] Suite 3: Panel A WIP, both 60-day blocks, nominal means, paired exact sign-flip/Holm tests, zero excess dwell above 50 d in completed Mode 3 runs, and prefix logs verified.")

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
    print("[PASS] Suite 4: Panel B 12/12 fixed-origin 2x2 factorial (+3.51/+0.67 d), delivery shift (+4.43 d), and fixed-order lead contrast (-5.69 d) verified.")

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
    # Use the same seven nominal matches for the absolute lead and both deficits.
    sc = "S3_compound"
    shared = [s for s in SEEDS if ("CSCO++",s) in pa_cert]
    def deficit(p, s):
        return lift_deficit_area(pa_cert[p,s]["metrics"]["lift_progress_curve"],
                                 pc[sc,p,s]["metrics"]["lift_progress_curve"])
    assert len(shared) == 7
    assert round(statistics.mean(finish(pc[sc,"CSCO++",s])-finish(pc[sc,"CSCO",s])
                                 for s in shared)/DAY_US,2) == -9.71
    assert round(statistics.mean(deficit("CSCO",s) for s in shared)) == 3453
    assert round(statistics.mean(deficit("CSCO",s) for s in SEEDS)) == 3021
    assert sum(deficit("CSCO++",s)>deficit("CSCO",s) for s in shared) == 5
    assert [round(statistics.median(
        (pc[sc,"CSCO++",s]["metrics"]["disruption_audit"]["revealed_at_us"]/DAY_US-210)*24
        for s in SEEDS),2) for sc in expected_shock_leads] == [3.27,3.16,7.95]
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

    advances=events["disruption_round_progress"]
    by_tag={r["tag"]:r for r in pc.values()}
    assert advances["rounds_checked"]==len(by_tag)==120
    assert len(advances["idle_advances"])==len({e["tag"] for e in advances["idle_advances"]})==9
    after=[]
    for e in advances["idle_advances"]:
        entry=by_tag[e["tag"]]
        a=entry["metrics"]["disruption_audit"]
        assert e["start_s"]<e["end_s"]
        elapsed=a["revealed_at_us"]-a["onset_us"]
        assert e["start_s"]*1_000_000<=elapsed
        wait=e["end_s"]*1_000_000-elapsed
        if wait>0:
            after.append((entry["scenario"][:2],entry["policy"],entry["seed"],round(wait/3_600_000_000,2)))
    assert after==[("S1","CSCO_PGB++",303,11.35)]

    # >50 d counts of excess dwell across 24 stress runs per arm
    gt50_pgb = sum(pc[(sc, "CSCO_PGB++", s)]["metrics"]["dwell"]["count_gt50"] for sc in ("S1_crane48h", "S2_delay5d", "S3_compound") for s in SEEDS)
    gt50_pp = sum(pc[(sc, "CSCO++", s)]["metrics"]["dwell"]["count_gt50"] for sc in ("S1_crane48h", "S2_delay5d", "S3_compound") for s in SEEDS)
    assert gt50_pgb == 0 and gt50_pp == 1
    print("[PASS] Suite 5: Panel C 120/120 blind-onset recoveries, 8/8 shock leads, 50/36/221 ms solver medians including retries, and excess dwell counts verified.")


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

    # Changing the comparison set can change the sign of a small timing difference.
    both = sorted(set(adapt) & set(casc))
    times = [adapt[k]["completion_days"] - casc[k]["completion_days"] for k in both]
    assert len(both) == 39 and round(statistics.mean(times),3) == -.014
    assert (sum(t<0 for t in times), times.count(0), sum(t>0 for t in times)) == (15,11,13)
    assert round(statistics.mean(idx[t,s,"CSCO-Cascade"]["open_days"] for t,s in joint),3) == 21.206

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

    levels = json.loads((pe_dir / "pool_levels.json").read_text())
    assert len(levels)==12 and all(z["pool"]==i for i,z in enumerate(levels,1))
    for z,w in zip(levels,full):
        assert 0<=z["fixed_us"]<=z["fixed_or_one_us"]<=z["physical_us"]==w["physical_lb0_us"]
    assert [r["pool"] for r in levels if r["fixed_us"]==r["physical_us"]]==[9,10,11,12]
    assert [r["pool"] for r in levels if r["fixed_us"]<r["physical_us"]==r["fixed_or_one_us"]]==[5]
    assert {r["pool"]:r["physical_us"]-r["fixed_or_one_us"] for r in levels
            if r["physical_us"]>r["fixed_or_one_us"]}=={
                **{i:250_000_000 for i in [1,2,3]},4:823_000_000,6:334_681_478,7:334_681_478,8:31_141_000_000}
    multi = json.loads((pe_dir/"multi_results.json").read_text())["cases"]
    assert sorted((a["cranes"],r["audit_passed"]) for a in multi for r in a["runs"]) == [
        (3,True),(4,False),(5,False),(6,True),(6,True)]
    probes = json.loads((pe_dir/"probe_results.json").read_text())["cases"]
    assert sorted((a["N"],r["audit_passed"]) for a in probes for r in a["runs"]) == [(8,False),(12,True)]
    mr = json.loads((pe_dir / "all_base_model_M_ranges.json").read_text(encoding="utf-8"))
    assert mr["exact_domain_formula_violations"] == 0

    hr = json.loads((pe_dir / "rolling_round_headroom.json").read_text(encoding="utf-8"))["regimes"]
    g = hr["gated_csco_plus"]
    assert (g["total"], g["singleton"], g["R1"], g["R2"]["n"], g["R2"]["exact_zero_J0_headroom"], g["R2"]["positive_cap_carry_ge4"]) == (1557, 800, 383, 374, 291, 55)
    u = hr["ungated_csco"]
    assert (u["total"], u["singleton"], u["R1"], u["R2"]["n"], u["R2"]["exact_zero_J0_headroom"], u["R2"]["positive_cap_carry_ge4"]) == (1859, 1221, 357, 281, 217, 40)
    print("[PASS] Suite 7: Panel E 6 full-motion + 4 additional restricted = 10/12 solver closures, 12/12 including two timing refinements, archived audit counts for 12,437 witness rows (0 violations) and big-M checks, and rolling headroom verified.")


def verify_residence() -> None:
    """Check time accounting against the independent, rounded programme ledger."""
    roster = json.loads((DATA / "panels_abc_sanitized.json").read_text())["records"]
    inputs = {(r["policy"],r["seed"]):r["metrics"] for r in roster
              if r["certified"] and r["panel"] == "runs_panel_a"}
    rows = json.loads((DATA / "residence.json").read_text())["records"]
    arms = {(r["policy"],r["seed"]):r for r in rows}
    assert len(rows) == len(arms) == 64 and arms.keys() == inputs.keys()
    base, cap, dated = "CSCO", "CSCO_CAP50", "CSCO+"
    for key, r in arms.items():
        m = inputs[key]
        assert r["n"] == 927 == m["yard"]["finite_occupancies"]
        assert 0 <= r["open_before"] <= r["n"] and r["required"] == 11064 * DAY_US
        assert all(type(v) is int and v >= 0 for k,v in r.items() if k != "policy")
        assert r["singleton_selected"] == r["singleton_feasible"] <= r["singleton_attempts"]
        assert r["singleton_completed"]<=r["singleton_selected"]<=m["total_rounds"]
        assert r["phase_retry"]<=r["phase_over_30"]<=m["total_rounds"]
        assert r["sum_retry"]<=r["sum_over_30"]<=r["phase_over_30"]
        assert r["pre"] == r["overlap"] + r["early_surplus"]
        assert r["post"] == r["remaining"] + r["after_surplus"]
        assert r["required"] == r["remaining"] + r["overlap"]
        assert r["wip"] == r["pre"] + r["post"]
        assert abs(r["wip"]/DAY_US - m["yard"]["occupied_block_days"]) <= .00500001
        assert r["wip"] >= r["required"] + (m["dwell"]["mean_excess_days"]-.00005)*927*DAY_US
        long = m["long_dwell_entries"]
        assert sorted(item["req_dwell_d"] for item in long) == [50]*16+[60]*2
        # Entry dates in the earlier ledger were printed to four decimals in days
        # from second-resolution timestamps. Clipping a time is 1-Lipschitz.
        pre = sum(min(g["req_dwell_d"],max(0,m["node_time_us"].get("N"+str(g["batch"]-1),0)/DAY_US
                                               -g["first_entry_d"])) for g in long)
        assert abs(pre - r["long_overlap"]/DAY_US) <= len(long)*(.00005 + 1/86400)
        assert 0 <= r["long_overlap"] <= min(920*DAY_US,r["overlap"])
        assert 920*DAY_US <= r["long_wip"] <= r["wip"]-10144*DAY_US
        assert r["long_wip"]/DAY_US >= 920 + sum(g["excess_d"] for g in long)-len(long)*(.00005+1/86400)
        triple = r["policy"] in (base, cap, dated)
        assert ("common_overlap" in r) == ("common_pre" in r) == triple
        if triple:
            assert r["common_overlap"] <= min(r["common_pre"],r["overlap"])
            assert r["common_pre"] <= r["pre"]
            assert r["common_pre"]-r["common_overlap"] <= r["early_surplus"]

    for p, totals in [(base,(14773,5780,271)),(cap,(12349,3047,138)),
                      ("CSCO_PGB+",(12820,5244,235)),(dated,(12619,6458,228)),
                      ("CSCO_PGB++",(10537,1340,134)),("CSCO++",(10713,2121,191))]:
        keys = [k for k in arms if k[0]==p]
        assert (sum(inputs[k]["total_rounds"] for k in keys),
                sum(arms[k]["singleton_attempts"] for k in keys),
                sum(arms[k]["singleton_feasible"] for k in keys)) == totals

    assert tuple(sum(r[k] for r in rows) for k in (
        "phase_over_30","phase_retry","sum_over_30","sum_retry"))==(1024,694,1023,693)
    assert sum(m["total_rounds"] for m in inputs.values())==110854
    selected=[r for r in rows if r["policy"] in (base,cap,dated,"CSCO++","CSCO_PGB+","CSCO_PGB++")]
    assert len(selected)==46 and sum(r["singleton_completed"] for r in selected)==1197
    # A round may start with a single lift and reach the out-of-pool route afterwards.
    assert sum(inputs[r["policy"],r["seed"]]["total_rounds"] for r in selected)==73811
    for r in selected:
        assert 0<=r["pool_first_singleton_successes"]<=r["pool_first_singleton_rounds"]
        assert r["pool_first_singleton_rounds"]<=min(r["pool_singleton_calls"],
                inputs[r["policy"],r["seed"]]["total_rounds"])
    assert tuple(sum(r[k] for r in selected) for k in (
        "pool_first_singleton_rounds","pool_first_singleton_successes",
        "pool_singleton_calls","singleton_attempts"))==(33380,32356,59250,23990)
    for p,n,success in [(base,8343,8101),(cap,4725,4606),("CSCO_PGB+",5759,5553),
                        (dated,5622,5439),("CSCO_PGB++",4354,4236),("CSCO++",4577,4421)]:
        assert tuple(sum(r[k] for r in selected if r["policy"]==p) for k in (
            "pool_first_singleton_rounds","pool_first_singleton_successes"))==(n,success)
    assert all(r["singleton_completed"]==r["singleton_feasible"] for r in selected)
    assert [(k,r["singleton_selected"],r["singleton_completed"]) for k,r in arms.items()
            if r["singleton_selected"]!=r["singleton_completed"]]==[(("CSCO_PGB",73),53,52)]
    def inventory(p,s):
        return arms[p,s]["wip"]/inputs[p,s]["node_time_us"]["N8"]
    assert [round(statistics.mean(inventory(p,s) for s in SEEDS),2) for p in (base,cap,dated)]==[45.18,41.15,42.09]
    assert sum(inventory(dated,s)>inventory(cap,s) for s in SEEDS)==6
    assert [round(statistics.mean(inputs[p,s]["yard"]["peak_area_pct"] for s in SEEDS),2)
            for p in (base,cap,dated)]==[83.29,82.44,84.12]
    def contrasts(a, b, field):
        return [(arms[a,i][field]-arms[b,i][field])/DAY_US for i in SEEDS]

    for a, b, expected in [(cap,base,(-1405.60,-766.04,-464.61,-940.99)),
                           (dated,base,(-1644.49,133.87,-646.59,-997.91)),
                           (dated,cap,(-238.90,899.90,-181.98,-56.92))]:
        for field, target in zip(("wip","overlap","early_surplus","after_surplus"), expected):
            assert round(statistics.mean(contrasts(a,b,field)),2) == target
    assert sum(d>0 for d in contrasts(dated,base,"overlap")) == 6
    assert min(contrasts(dated,cap,"overlap")) > 0
    assert max(contrasts(cap,base,"overlap")) < 0
    assert sum(d<0 for d in contrasts(dated,cap,"wip")) == 5
    for k,long,short in (("overlap",114.91,784.99), ("wip",55.94,-294.84)):
        ldiff = contrasts(dated,cap,"long_"+k)
        sdiff = [v-u for v,u in zip(contrasts(dated,cap,k),ldiff)]
        assert round(statistics.mean(ldiff),2)==long and round(statistics.mean(sdiff),2)==short
        assert min(ldiff)>0
    # A necessary early start for each 60-day assembly, using only the realised stage duration.
    for p in (base,cap,dated):
        for j in (6,7):
            minimum,elapsed=[],[]
            for s in SEEDS:
                m=inputs[p,s]
                a,=(u["first_entry_d"] for u in m["long_dwell_entries"]
                    if u["batch"]==j and u["req_dwell_d"]==60)
                u=m["node_time_us"][f"N{j-1}"]/DAY_US
                d=m["node_time_us"][f"N{j}"]/DAY_US-u
                assert 0<d<60 and 60-d <= min(60,u-a) + .00005 + 1/86400
                minimum.append(60-d)
                elapsed.append(min(60,u-a))
            if p==dated:
                assert (round(statistics.mean(minimum),2),round(statistics.mean(elapsed),2)) == (
                    (14.70,19.14) if j==6 else (7.68,14.35))
    tails = [inputs[p,s] for p in (base,cap,dated) for s in SEEDS]
    assert sum(m["dwell"]["count_gt50"] for m in tails)==81
    assert max(g["excess_d"] for m in tails for g in m["long_dwell_entries"]) < 50
    common = contrasts(dated,cap,"common_overlap")
    assert min(common)>0 and round(statistics.mean(common),2) == 2175.79
    assert max(contrasts(cap,base,"common_overlap")) < 0 < min(contrasts(dated,base,"common_overlap"))
    for p, sign in [(cap,1),(dated,-1)]:
        for seed in SEEDS:
            def starts(policy):
                times = inputs[policy,seed]["long_dwell_entries"]
                assert sorted(g["req_dwell_d"] for g in times) == [50]*16+[60]*2
                return statistics.mean(g["first_entry_d"] for g in times)
            assert (starts(p)-starts(base))*sign>0
    for a,b,target in ((cap,base,7.25),(dated,base,-4.99),(dated,cap,-12.25)):
        shifts = [statistics.mean(e["first_entry_d"] for e in inputs[a,s]["long_dwell_entries"])
                  - statistics.mean(e["first_entry_d"] for e in inputs[b,s]["long_dwell_entries"])
                  for s in SEEDS]
        assert round(statistics.mean(shifts),2) == target
    shared = [s for s in SEEDS if ("CSCO++",s) in inputs]
    assert len(shared)==7
    for j,expected in ((6,(-17.03,-16.18)),(7,(-14.83,-14.44))):
        def block(p,s):
            item, = (r for r in inputs[p,s]["long_dwell_entries"] if r["batch"]==j and r["req_dwell_d"]==60)
            return item
        for field,target in zip(("first_entry_d","carry_start_d"),expected):
            times = [block("CSCO++",s)[field]-block(dated,s)[field] for s in shared]
            assert max(times)<0 and round(statistics.mean(times),2)==target
        assert sum(inputs["CSCO++",s]["node_time_us"][f"N{j}"] <
                   inputs[dated,s]["node_time_us"][f"N{j}"] for s in shared)==2
    print("[PASS] Suite 8: 64 run aggregates for 59,328 reservations, dwell decomposition, "
          "eight paired contrasts, common cutoffs and long-assembly timing checked.")


def verify_changeover_screen() -> None:
    """Recompute the cross-policy screen and the lower bound from the 18 released histories."""
    d = json.loads((DATA/"changeover_bounds.json").read_text(encoding="utf-8"))
    records = json.loads((DATA/"panels_abc_sanitized.json").read_text(encoding="utf-8"))["records"]
    nominal = {(r["policy"],r["seed"]):r["metrics"] for r in records
               if r["panel"]=="runs_panel_a" and r["certified"]}
    screens = {(r["policy"],r["seed"]):r["stages"] for r in d["records"]}
    paths = d["long_paths"]
    assert d["schema"]=="changeover-screen/1" and d["time_unit"]=="microseconds"
    assert len(paths)==18 and len(screens)==len(d["records"])==64 and nominal.keys()==screens.keys()
    for path in paths.values():
        assert path["service_us"] + path["loaded_min_us"] + path["tail_us"] == path["delta_us"]
        assert min(path.values())>=0
        if path["batch"] in (6,7):
            assert path["delta_us"]==371_280_000_000
    floors = d["maximum_path_by_configuration"]
    assert len(floors)==8 and min(floors)>0
    durations, reduced, remaining = {}, {}, {}
    # Entry and erection dates have four printed decimals in days after truncation to seconds.
    # Use exact fractions and the resulting absolute error bound in microseconds.
    err = DAY_US//20_000 + 1_000_000
    for key,m in nominal.items():
        times = [0]+[m["node_time_us"][f"N{b}"] for b in range(1,9)]
        assert all(t%1_000_000==0 for t in times)
        assert [r["b"] for r in screens[key]]==list(range(1,9))
        history = m["long_dwell_entries"]
        assert len(history)==18 and {i["anon_key"] for i in history}==set(paths)
        for b,row in enumerate(screens[key],1):
            u=times[b-1]
            length=times[b]-u
            durations[key,b]=length
            assert 0<=row["lower_long"]<=row["lower"]<=length
            assert 0<=row["lower_dwell"]<=row["lower"] and row["lower"]>=floors[b-1]
            assert length-row["lower"]>2_000_000
            assert 0<=row["forced_zero"]<=row["forced"]<=927
            assert (row["forced"]>0)==(row["area_m2"]>0)==(row["forced_dwell"]>0)
            assert 0<=row["area_m2"]<=d["capacity_m2"]
            if b==1:
                assert row["forced"]==0
            long_bound=mandatory=forced=long_dwell=0
            for i in history:
                if i["batch"]!=b:
                    continue
                w=i["req_dwell_d"]*DAY_US
                a=Fraction(str(i["first_entry_d"]))*DAY_US
                t=Fraction(str(i["carry_start_d"]))*DAY_US
                path=paths[i["anon_key"]]
                delta=path["delta_us"]
                assert path["batch"]==b and t+delta<=times[b]+err
                credit=min(w,max(0,u-a))
                assert w+delta-credit<=length+err
                long_bound=max(long_bound,w+delta-credit)
                long_dwell=max(long_dwell,w-credit)
                mandatory+=max(0,w+delta-length)
                forced+=int(w+delta>length)
            assert abs(long_bound-row["lower_long"])<=err
            assert row["forced_dwell"]>=mandatory and row["forced_long"]==forced<=row["forced"]
            reduced[key,b]=long_bound
            remaining[key,b]=long_dwell

    base,cap,dated="CSCO","CSCO_CAP50","CSCO+"
    for p,q,counts in [(base,cap,(1,2,0)),(base,dated,(2,4,0)),(cap,base,(6,2,0)),
                       (dated,base,(6,1,0)),(cap,dated,(7,3,3)),(dated,cap,(1,1,1))]:
        failures=[]
        dwell_count=0
        for b in range(2,9):
            count=0
            for seed in SEEDS:
                target=durations[(q,seed),b]
                gap=screens[p,seed][b-1]["lower"]-target
                gap18=reduced[(p,seed),b]-target
                # A timestamp stored in microseconds is truncated to whole seconds.
                # Truncation changes each interval and each full bound by <1 s.
                # A long-block start reconstructed in days adds at most 4.32 s.
                assert abs(gap)>2_000_000 and abs(gap18)>err+1_000_000
                assert min(abs(gap),abs(gap18))>3_060_000_000
                gap0=screens[p,seed][b-1]["lower_dwell"]-target
                gap0_18=remaining[(p,seed),b]-target
                assert abs(gap0)>2_000_000 and abs(gap0_18)>err+1_000_000
                assert (gap0>0)==(gap0_18>0) and gap0<=gap
                dwell_count+=int(gap0>0)
                # The long-block subset alone identifies exactly the same exclusions.
                assert (gap>0)==(gap18>err) and (gap>0 or gap18+err<=0)
                if gap>0:
                    failures.append((seed,b,gap))
                    count+=1
            assert count==(0 if b<=5 else counts[b-6])
        if (p,q)==(cap,dated):
            assert dwell_count==2
            assert {seed for seed,b,gap in failures}==set(SEEDS)
            assert sum(1 for seed,b,gap in failures)==13
            assert round(min(v for _,_,v in failures)/DAY_US,3)==.057
            assert round(max(v for _,_,v in failures)/DAY_US,3)==10.807
        if (p,q)==(dated,cap):
            assert len(failures)==3 and dwell_count==1

    # In configuration 6 the 60-day block makes the path decisive on seed 17.
    state6=screens[cap,17][5]
    length6=durations[(dated,17),6]
    assert state6["lower_dwell"]<length6<state6["lower"]
    assert state6["lower"]-state6["lower_dwell"]==371_280_000_000
    assert [round(x/DAY_US,3) for x in (state6["lower_dwell"],length6,state6["lower"])]==[41.737,42.608,46.034]

    example=d["example"]
    assert example["policy"]==dated and example["batch"]==2 and example["count"]==8
    assert example["dwell"]==10*DAY_US and 0<example["delta_min"]<=example["delta_max"]
    assert example["dwell"]+example["delta_min"]-58*DAY_US==63_095_000_000
    assert [round(example[k]/DAY_US,2) for k in ("delta_min","delta_max")]==[48.73,50.41]
    for seed in SEEDS:
        rows=screens[dated,seed]
        assert example["delta_max"]<=durations[(dated,seed),2]<example["delta_min"]+example["dwell"]
        assert example["area_m2"]==rows[1]["area_m2"]
        assert sum(r["forced_zero"] for r in rows)==8
        assert rows[1]["forced"]==8 and rows[1]["forced_long"]==0
        assert rows[1]["area_m2"]==10906.45
    counts=[sum(r["forced"] for r in screens[dated,s]) for s in SEEDS]
    assert (min(counts),max(counts))==(52,69)
    for b,expected in [(6,18.99),(7,11.97)]:
        starts=[60+(371_280_000_000-durations[(dated,s),b])/DAY_US for s in SEEDS]
        assert round(statistics.mean(starts),2)==expected
    print("[PASS] Suite 9: 512 changeover bounds checked against the recorded durations. "
          "All six directions of the paired screen reproduced from the 18 long blocks, "
          "including 13 versus 3 exclusions with path lengths and 2 versus 1 from dwell alone.")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run with assertions enabled (omit -O).")
    verify_manifest()
    stages = verify_bounds_and_rational_lps()
    verify_panels_abc(stages)
    verify_panel_d()
    verify_panel_e()
    verify_residence()
    verify_changeover_screen()
    print("\nALL 10 VERIFICATION SUITES PASSED WITH ZERO ERRORS.")


if __name__ == "__main__":
    main()
