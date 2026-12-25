#!/usr/bin/env python3
"""Pure-stdlib verifier and 15/15 fail-closed tamper suite for PC-004205."""

import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

EXPECTED_SOLVE_MD5 = "09cf10e29988011193c770e57b33f8a9"
EXPECTED_SOLVE_FIXED_SHA256 = "4acc9c386da312da3aa7c02324c03504040efe5c2616f355c3dd0a98579fb36e"
B0S = (0.15, 0.22, 0.30, 0.40)
NXS = (128, 256)
NY = 64
DX = 0.1
DT = 0.023
BETA = 0.01
NS = 5.0
DELTA = 0.65
PERT = 0.08
E_2D_BUG = 1.15
MI_ME = 64

LOG_LO = [-7.0 + k / 8.0 for k in range(80)]
E_LO = [10.0 ** a for a in LOG_LO]
E_HI = [10.0 ** (a + 0.125) for a in LOG_LO]
E_MID = [10.0 ** (a + 0.0625) for a in LOG_LO]
DE = [b - a for a, b in zip(E_LO, E_HI)]


def mean_se(xs: List[float]) -> Tuple[float, float]:
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else 0.0
    return m, math.sqrt(v / n)


def welch_z(a: List[float], b: List[float]) -> float:
    ma, sea = mean_se(a)
    mb, seb = mean_se(b)
    se = math.sqrt(sea * sea + seb * seb)
    return (mb - ma) / se if se > 0 else 0.0


def exact_eb0_analytic(nx: int, ny: int, dx: float, b0: float, delta: float = DELTA,
                       pert: float = PERT, e_fac: float = E_2D_BUG) -> float:
    """Exact Parseval Eb(0) for tanh Harris + single (1,1) div-free seed after FFT projection."""
    kx = 2.0 * math.pi / (nx * dx)
    ky = 2.0 * math.pi / (ny * dx)
    # 1D DFT of Bx0(y) = b0 * tanh(cos(ky*j*dx)/(ky*delta)) (only i=0 modes, already div-free!)
    bx0 = [b0 * math.tanh(math.cos(ky * j * dx) / (ky * delta)) for j in range(ny)]
    eb_harris = 0.0
    for q in range(ny // 2 + 1):
        if q == ny // 2:
            continue
        re = sum(bx0[j] * math.cos(2.0 * math.pi * q * j / ny) for j in range(ny)) / ny
        im = -sum(bx0[j] * math.sin(2.0 * math.pi * q * j / ny) for j in range(ny)) / ny
        w = 0.5 if q == 0 else 1.0
        eb_harris += w * (re * re + im * im)
    # Perturbation is pure (m_x=+-1, m_y=+-1) mode orthogonal to i=0 Harris modes!
    ax = pert * e_fac * (ky / kx)
    ay = pert * e_fac
    eb_pert = 0.125 * b0 * b0 * (ax * ax + ay * ay)
    return eb_harris + eb_pert


def verify_data_manifest(manifest: dict, data_dir: Path) -> Tuple[str, str]:
    assert manifest.get("schema") == "pc-data-manifest-v1", "bad data manifest schema"
    assert manifest.get("problem_id") == "PC-004205", "bad data manifest problem_id"
    files = manifest["files"]
    expected = {
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
        "controls.json.gz",
    }
    assert set(files.keys()) == expected, f"unexpected data files: {set(files.keys())}"
    tot_gz = tot_raw = 0
    solve_md5 = ""
    solve_fixed_sha = ""
    for name in sorted(expected):
        meta = files[name]
        p = data_dir / name
        assert p.is_file(), f"missing {name}"
        gb = p.read_bytes()
        assert len(gb) == meta["gz_bytes"], f"gz_bytes mismatch for {name}"
        assert hashlib.sha256(gb).hexdigest() == meta["gz_sha256"], f"gz_sha256 mismatch for {name}"
        rb = gzip.decompress(gb)
        assert len(rb) == meta["raw_bytes"], f"raw_bytes mismatch for {name}"
        rsha = hashlib.sha256(rb).hexdigest()
        assert rsha == meta["raw_sha256"], f"raw_sha256 mismatch for {name}"
        tot_gz += len(gb)
        tot_raw += len(rb)
        if name == "solve.cpp.gz":
            solve_md5 = hashlib.md5(rb).hexdigest()
            assert solve_md5 == EXPECTED_SOLVE_MD5, f"unexpected solve.cpp md5: {solve_md5}"
        elif name == "solve_fixed.cpp.gz":
            solve_fixed_sha = rsha
            assert solve_fixed_sha == EXPECTED_SOLVE_FIXED_SHA256, f"unexpected solve_fixed.cpp sha256: {solve_fixed_sha}"
            txt = rb.decode("utf-8")
            for tok in ("fix_e", "pert_mode", "fix_jpert", "salt_case", "sample_mj",
                        "work_exact", "work_epar", "work_eperp", "max_work_err",
                        "By_m0", "By_m1", "Ez_X", "spec_ds", "spec_orig_up", "cross_ds_ion"):
                assert tok in txt, f"missing patch token {tok}"
    assert tot_gz == manifest["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == manifest["total_raw_bytes"], "total_raw_bytes mismatch"
    return solve_md5, solve_fixed_sha


def check_archive(shards: List[dict], summary: dict) -> dict:
    assert len(shards) == 4, "expected 4 shards"
    cases: List[dict] = []
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-4205", f"bad problem in shard {idx}"
        assert sh.get("task") == idx, f"bad task in shard {idx}"
        assert sh.get("failed") == 0, f"nonzero failed in shard {idx}"
        assert len(sh.get("cases", [])) == 128, f"expected 128 cases in shard {idx}"
        cases.extend(sh["cases"])
    assert len(cases) == 512, f"expected 512 cases, got {len(cases)}"

    seen = set()
    by_key: Dict[Tuple[int, int], List[dict]] = {}
    eb0_cache: Dict[Tuple[int, float], float] = {}
    n_snaps = 0
    max_gauss = max_divb = max_etot_res = max_rand_res = max_dp = max_eb0_err = 0.0
    h0_min, h0_max = 1e9, -1e9
    ky = 2.0 * math.pi / (NY * DX)
    dens_mean_analytic = sum(
        1.0 + NS * (1.0 - math.tanh(math.cos(2.0 * math.pi * j / 4096.0) / (ky * DELTA)) ** 2)
        for j in range(4096)
    ) / 4096.0

    for c in cases:
        assert c.get("complete") is True, f"incomplete case {c.get('case')} rep {c.get('seed_pair')}"
        cid, rep, ppc = c["case"], c["seed_pair"], c["ppc"]
        assert (cid, rep) not in seen, f"duplicate (case, rep)=({cid},{rep})"
        seen.add((cid, rep))
        assert ppc == (32 if rep % 2 else 16), "bad ppc parity"
        assert c["mi_me"] == MI_ME and c["beta"] == BETA and c["guide"] == 0, "unexpected physics params"
        assert c["dx"] == DX and c["dt"] == DT, "unexpected dx/dt"
        exp_b0 = B0S[cid % 4]
        exp_nx = NXS[cid // 4]
        assert abs(c["B0"] - exp_b0) < 1e-12 and c["grid"] == [exp_nx, NY, 1], "case mapping mismatch"
        ser = c["series"]
        assert len(ser) == 33, f"expected 33 snapshots, got {len(ser)}"
        s0 = ser[0]
        p0 = s0["P"]
        if (exp_nx, exp_b0) not in eb0_cache:
            eb0_cache[(exp_nx, exp_b0)] = exact_eb0_analytic(exp_nx, NY, DX, exp_b0)
        eb_err = abs(s0["Eb"] - eb0_cache[(exp_nx, exp_b0)])
        assert eb_err < 1e-9, f"Eb(0) mismatch: {eb_err}"
        max_eb0_err = max(max_eb0_err, eb_err)
        hsum = sum(s0["species"][0]["spectrum"])
        assert abs(hsum - dens_mean_analytic) < 2e-3, f"t=0 spectrum density sum mismatch: {hsum}"
        h0_min = min(h0_min, hsum)
        h0_max = max(h0_max, hsum)
        for s in ser:
            n_snaps += 1
            for k in ("t", "Eb", "Ee", "gauss", "divB", "flux_range", "Ez_sheet_mean", "Etot"):
                assert math.isfinite(s[k]), f"nonfinite {k}"
            assert s["gauss"] < 1e-15 and s["divB"] < 1e-15, "field constraint violation"
            max_gauss = max(max_gauss, s["gauss"])
            max_divb = max(max_divb, s["divB"])
            er = abs(s["Etot"] - (s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]))
            assert er < 1e-9, f"Etot identity violation: {er}"
            max_etot_res = max(max_etot_res, er)
            for sp in s["species"]:
                rr = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                assert rr < 1e-9, f"random energy identity violation: {rr}"
                max_rand_res = max(max_rand_res, rr)
            for ax in range(3):
                max_dp = max(max_dp, abs(s["P"][ax] - p0[ax]))
        by_key.setdefault((cid, ppc), []).append(c)

    integ = summary["integrity"]
    assert integ["n_cases"] == 512 and integ["n_complete"] == 512 and integ["n_failed"] == 0
    assert integ["n_snapshots"] == n_snaps == 16896 and integ["n_nonfinite"] == 0
    assert abs(integ["max_gauss"] - max_gauss) < 1e-22
    assert abs(integ["max_divB"] - max_divb) < 1e-22
    assert abs(integ["max_eb0_analytic_err"] - max_eb0_err) < 1e-12
    assert abs(integ["h0_sum_analytic"] - dens_mean_analytic) < 1e-10

    # Verify overlap geometry analytically
    for key, ny_val in (("Ly64", 64), ("Ly128", 128)):
        ky_v = 2.0 * math.pi / (ny_val * DX)
        th_v = math.tanh(1.0 / (ky_v * DELTA))
        a_mid = 1.0 - th_v * th_v
        n_mid = 1.0 + NS * a_mid
        t_mid = (BETA * 0.25 + a_mid * 0.25) / n_mid
        beta_tot_mid = 4.0 * n_mid * t_mid / (th_v * th_v)
        sig_eff_ratio = (th_v * th_v) / n_mid
        og = summary["overlap_geometry"][key]
        assert abs(og["a_mid"] - a_mid) < 1e-12
        assert abs(og["Bx_mid_B0"] - th_v) < 1e-12
        assert abs(og["n_mid"] - n_mid) < 1e-12
        assert abs(og["beta_tot_eff_mid"] - beta_tot_mid) < 1e-12
        assert abs(og["sigma_eff_mid_over_B02"] - sig_eff_ratio) < 1e-12

    # Verify Challenge #4549 analytic shift formula
    for row in summary["challenge_4549_analytic"]:
        x = row["x_E_over_mc2"]
        dp = -1.0 / ((x + 1.0) * (x + 2.0))
        vc = math.sqrt(x * (x + 2.0)) / (x + 1.0)
        assert abs(row["delta_p_flux_minus_census"] - dp) < 1e-14
        assert abs(row["v_over_c"] - vc) < 1e-14

    # Cross-check all 8 cases x 2 ppc against summary.json
    case_report = []
    for cid in range(8):
        c16, c32 = by_key[(cid, 16)], by_key[(cid, 32)]
        assert len(c16) == 32 and len(c32) == 32
        sc = summary["archive_cases"][cid]
        assert sc["case"] == cid
        for name, fn in [
            ("Eb0", lambda x: x["series"][0]["Eb"]),
            ("dEb", lambda x: x["series"][-1]["Eb"] - x["series"][0]["Eb"]),
            ("dEe", lambda x: x["series"][-1]["Ee"] - x["series"][0]["Ee"]),
            ("dEtot", lambda x: x["series"][-1]["Etot"] - x["series"][0]["Etot"]),
            ("dEki", lambda x: x["series"][-1]["species"][0]["kinetic"] - x["series"][0]["species"][0]["kinetic"]),
            ("dEke", lambda x: x["series"][-1]["species"][1]["kinetic"] - x["series"][0]["species"][1]["kinetic"]),
            ("fr0", lambda x: x["series"][0]["flux_range"]),
            ("frf", lambda x: x["series"][-1]["flux_range"]),
            ("ti0", lambda x: x["series"][0]["species"][0]["tail_frame"]),
            ("jet_max_i", lambda x: max(s["species"][0]["jet_max"] for s in x["series"])),
            ("JdEi", lambda x: sum(0.5 * (x["series"][k]["species"][0]["JdotE"] + x["series"][k + 1]["species"][0]["JdotE"]) * (x["series"][k + 1]["t"] - x["series"][k]["t"]) for k in range(len(x["series"]) - 1))),
        ]:
            v16 = [fn(x) for x in c16]
            v32 = [fn(x) for x in c32]
            m16, _ = mean_se(v16)
            m32, _ = mean_se(v32)
            z = welch_z(v16, v32)
            assert abs(sc["metrics"][name]["p16"] - m16) < 1e-11, f"{cid} {name} p16 mismatch"
            assert abs(sc["metrics"][name]["p32"] - m32) < 1e-11, f"{cid} {name} p32 mismatch"
            assert abs(sc["metrics"][name]["z"] - z) < 1e-7, f"{cid} {name} z mismatch"

        # Check electron last-bin ppc ratio
        el = sc["electron_last_bin_ppc"]
        kl = el["k_last"]
        e32 = sum(x["series"][-1]["species"][1]["spectrum"][kl] for x in c32) / 32.0
        e16 = sum(x["series"][-1]["species"][1]["spectrum"][kl] for x in c16) / 32.0
        assert abs(el["f32_over_f16"] - (e32 / e16)) < 1e-10, f"electron ratio mismatch c={cid}"

        # Check proton spectrum fit monotonicity & absence of >=1 dec power law
        fits = sc["fits"]
        assert fits["Harris_t0_boosted_chi2"] < 20.0, f"t=0 boosted Harris failed c={cid}"
        assert fits["Harris_t0_unboosted_chi2"] > 20000.0
        assert fits["Kappa"]["kappa"] > fits["Kappa_t0"]["kappa"], f"kappa did not increase c={cid}"
        assert fits["MJ2"]["AIC"] < fits["MJ"]["AIC"] - 200.0
        assert fits["MJ2"]["AIC"] < fits["Kappa"]["AIC"] - 40.0
        # Verify maximum local-slope plateau (|dp|<=1.0, p>=0.5) on well-sampled bins is 0.375 dec
        sl = [s for s in fits["slopes"] if s["p_tf"] >= 0.5]
        best_len = 0
        for i in range(len(sl)):
            for j in range(i, len(sl)):
                ps = [s["p_tf"] for s in sl[i:j + 1]]
                if max(ps) - min(ps) <= 1.0 and (j - i + 1) > best_len:
                    best_len = j - i + 1
        assert best_len * 0.125 <= 0.375 + 1e-12, f"unexpected plateau {best_len*0.125} c={cid}"

        # Verify perturbation energy
        b0 = c32[0]["B0"]
        nx = c32[0]["grid"][0]
        ax_b0 = PERT * E_2D_BUG * (nx / NY)
        ay_b0 = PERT * E_2D_BUG
        eb_pert = 0.125 * b0 * b0 * (ax_b0 * ax_b0 + ay_b0 * ay_b0)
        assert abs(sc["pert_and_fe"]["eb_pert"] - eb_pert) < 1e-12

        case_report.append({
            "case": cid, "b0": b0, "nx": nx,
            "dEtot_ratio_16_32": sc["metrics"]["dEtot"]["p16"] / sc["metrics"]["dEtot"]["p32"],
            "dEtot32_pct": sc["metrics"]["dEtot"]["p32"] / abs(sc["metrics"]["dEb"]["p32"]) * 100.0,
            "fe_raw32": sc["pert_and_fe"]["fe_raw32"],
            "fe_sub32": sc["pert_and_fe"]["fe_sub32"],
            "kap_t0": fits["Kappa_t0"]["kappa"],
            "kap_tf": fits["Kappa"]["kappa"],
            "mj2_t2": fits["MJ2"]["T2_Tsh"],
            "elec_f32_16": el["f32_over_f16"],
            "plateau_dec": best_len * 0.125,
        })

    # Verify CRN coincidence across c=5,6,7 at t=0 kmax bin
    nz_sets = []
    for cid, kbin in ((5, 44), (6, 46), (7, 48)):
        c32 = sorted(by_key[(cid, 32)], key=lambda x: x["seed_pair"])
        nz_sets.append({x["seed_pair"] for x in c32 if x["series"][0]["species"][0]["spectrum"][kbin] > 0})
    assert len(nz_sets[0] & nz_sets[1] & nz_sets[2]) >= 10, "CRN coincidence check failed"

    return {
        "n_snaps": n_snaps,
        "max_gauss": max_gauss,
        "max_divb": max_divb,
        "max_etot_res": max_etot_res,
        "max_rand_res": max_rand_res,
        "max_dp": max_dp,
        "max_eb0_err": max_eb0_err,
        "h0_min": h0_min,
        "h0_max": h0_max,
        "dens_mean_analytic": dens_mean_analytic,
        "case_report": case_report,
    }


def check_controls(ctrl: dict, summary: dict) -> dict:
    assert ctrl.get("problem") == "PC-4205" and ctrl.get("solver") == "solve_fixed"
    assert ctrl.get("failed") == 0, "nonzero failed in controls"
    runs = ctrl["runs"]
    assert len(runs) == 104, f"expected 104 control runs, got {len(runs)}"
    ov = summary["controls_overview"]
    assert ov["n_runs"] == 104 and ov["n_complete"] == 104 and ov["n_failed"] == 0
    max_werr = max_g = max_db = 0.0
    max_epar_bias = 0.0
    for i, r in enumerate(runs):
        assert r.get("complete") is True, f"incomplete control run {i}"
        assert r["max_work_err"] < 2e-20, f"Boris work identity exceeded: {r['max_work_err']}"
        max_werr = max(max_werr, r["max_work_err"])
        s0, sf = r["series"][0], r["series"][-1]
        for s in r["series"]:
            assert s["gauss"] < 1e-15 and s["divB"] < 1e-15
            max_g = max(max_g, s["gauss"])
            max_db = max(max_db, s["divB"])
        for sp_idx in (0, 1):
            dek = sf["species"][sp_idx]["kinetic"] - s0["species"][sp_idx]["kinetic"]
            wex = sf["species"][sp_idx]["work_exact"]
            assert abs(dek - wex) < 1e-9, f"work_exact mismatch run {i} sp {sp_idx}: {dek} vs {wex}"
            ep_diff = abs(sf["species"][sp_idx]["work_epar_pre"] - sf["species"][sp_idx]["work_epar"])
            max_epar_bias = max(max_epar_bias, ep_diff)
        sr = summary["controls_runs"][i]
        assert abs(sr["dEb"] - (sf["Eb"] - s0["Eb"])) < 1e-12
        assert abs(sr["dEtot"] - (sf["Etot"] - s0["Etot"])) < 1e-12
        assert abs(sr["max_work_err"] - r["max_work_err"]) < 1e-24
        assert abs(sr["By2_max"][0] - max(s["By_m0"][1] for s in r["series"])) < 1e-10

    # Check Challenge #4549 numeric crossing/census flatness (time-matched average census!)
    cands = [r for r in runs if not r["uniform"] and r["case"] == 7 and r["grid"] == [256, 128, 1] and r["ppc"] == 32 and r["mj_init"] == 0]
    assert len(cands) == 2
    cross = [sum(sum(s["cross_ds_ion"][k] for s in r["series"][1:]) for r in cands) for k in range(80)]
    cens = [sum(sum(s["species"][0]["spec_ds"][k] for s in r["series"][1:]) / len(r["series"][1:]) for r in cands) / len(cands) for k in range(80)]
    v_e = [math.sqrt(e * (e + 2.0)) / (1.0 + e) for e in E_MID]
    ok_k = [k for k in range(80) if cross[k] > 0 and cens[k] > 0 and 2e-4 <= E_MID[k] <= 5e-2]
    raw_r = [cross[k] / cens[k] for k in ok_k]
    vcor_r = [cross[k] / (cens[k] * v_e[k]) for k in ok_k]
    raw_span = max(raw_r) / min(raw_r)
    vcor_span = max(vcor_r) / min(vcor_r)
    assert raw_span > 12.0 and vcor_span < 1.35, f"4549 check failed: raw_span={raw_span}, vcor_span={vcor_span}"

    # Check uniform thermal 1/ppc scaling (c=101..104)
    u_cold = sorted([r for r in runs if r["uniform"] and 101 <= r["case"] <= 104], key=lambda x: x["ppc"])
    det_ppc = [(r["series"][-1]["Etot"] - r["series"][0]["Etot"]) * r["ppc"] for r in u_cold]
    assert max(det_ppc) / min(det_ppc) < 1.25

    # Check sigma_i=1.0, t=96 run reaches E >= m_p c^2 with dEtot/|dEb| < 0.05%
    sig1 = [r for r in runs if not r["uniform"] and r["B0"] == 1.0 and r["tend"] == 96.0][0]
    s0, sf = sig1["series"][0], sig1["series"][-1]
    assert abs((sf["Etot"] - s0["Etot"]) / (sf["Eb"] - s0["Eb"])) < 5e-4
    f_oup = [sf["species"][0]["spec_orig_up"][k] / DE[k] for k in range(80)]
    p_plateau = [-(math.log10(f_oup[k + 1]) - math.log10(f_oup[k])) / 0.125 for k in range(42, 47)]
    assert all(1.0 <= p <= 1.35 for p in p_plateau), f"unexpected sig1 p_oup plateau: {p_plateau}"

    assert abs(ov["max_work_err"] - max_werr) < 1e-24
    return {
        "n_runs": len(runs),
        "max_werr": max_werr,
        "max_g": max_g,
        "max_db": max_db,
        "max_epar_bias": max_epar_bias,
        "c4549_raw_span": raw_span,
        "c4549_vcor_span": vcor_span,
    }


def run_tamper_tests(manifest: dict, shards: List[dict], ctrl: dict, summary: dict) -> int:
    def must_fail(name: str, fn) -> None:
        try:
            fn()
        except Exception:
            return
        raise AssertionError(f"tamper test did not fail: {name}")

    def t_manifest_sha():
        m = copy.deepcopy(manifest)
        h = m["files"]["solve.cpp.gz"]["gz_sha256"]
        m["files"]["solve.cpp.gz"]["gz_sha256"] = ("0" if h[0] != "0" else "1") + h[1:]
        verify_data_manifest(m, DATA)

    def t_manifest_extra():
        m = copy.deepcopy(manifest)
        m["files"]["bogus.gz"] = m["files"]["solve.cpp.gz"]
        verify_data_manifest(m, DATA)

    def t_manifest_pid():
        m = copy.deepcopy(manifest)
        m["problem_id"] = "PC-004206"
        verify_data_manifest(m, DATA)

    def t_shard_failed():
        sh = copy.deepcopy(shards)
        sh[0]["failed"] = 1
        check_archive(sh, summary)

    def t_shard_incomplete():
        sh = copy.deepcopy(shards)
        sh[1]["cases"][0]["complete"] = False
        check_archive(sh, summary)

    def t_shard_etot():
        sh = copy.deepcopy(shards)
        sh[2]["cases"][0]["series"][5]["Etot"] += 1e-6
        check_archive(sh, summary)

    def t_shard_gauss():
        sh = copy.deepcopy(shards)
        sh[3]["cases"][0]["series"][3]["gauss"] = 1e-10
        check_archive(sh, summary)

    def t_shard_spec_sum():
        sh = copy.deepcopy(shards)
        sh[0]["cases"][0]["series"][0]["species"][0]["spectrum"][30] += 0.05
        check_archive(sh, summary)

    def t_shard_eb0():
        sh = copy.deepcopy(shards)
        sh[0]["cases"][0]["series"][0]["Eb"] += 1e-6
        sh[0]["cases"][0]["series"][0]["Etot"] += 1e-6
        check_archive(sh, summary)

    def t_summary_detot():
        su = copy.deepcopy(summary)
        su["archive_cases"][0]["metrics"]["dEtot"]["p32"] += 1e-7
        check_archive(shards, su)

    def t_summary_4549():
        su = copy.deepcopy(summary)
        su["challenge_4549_analytic"][0]["delta_p_flux_minus_census"] += 0.01
        check_archive(shards, su)

    def t_summary_overlap():
        su = copy.deepcopy(summary)
        su["overlap_geometry"]["Ly64"]["beta_tot_eff_mid"] = 0.01
        check_archive(shards, su)

    def t_ctrl_failed():
        ct = copy.deepcopy(ctrl)
        ct["failed"] = 1
        check_controls(ct, summary)

    def t_ctrl_work_err():
        ct = copy.deepcopy(ctrl)
        ct["runs"][0]["max_work_err"] = 1e-12
        check_controls(ct, summary)

    def t_ctrl_by2():
        ct = copy.deepcopy(ctrl)
        ct["runs"][20]["series"][-1]["By_m0"][1] += 0.05
        check_controls(ct, summary)

    tests = [
        ("manifest_gz_sha256", t_manifest_sha),
        ("manifest_extra_file", t_manifest_extra),
        ("manifest_problem_id", t_manifest_pid),
        ("shard_nonzero_failed", t_shard_failed),
        ("shard_incomplete_case", t_shard_incomplete),
        ("shard_etot_identity", t_shard_etot),
        ("shard_gauss_bound", t_shard_gauss),
        ("shard_spectrum_sum", t_shard_spec_sum),
        ("shard_eb0_analytic", t_shard_eb0),
        ("summary_dEtot_mismatch", t_summary_detot),
        ("summary_4549_formula", t_summary_4549),
        ("summary_overlap_beta", t_summary_overlap),
        ("controls_failed_flag", t_ctrl_failed),
        ("controls_boris_work_err", t_ctrl_work_err),
        ("controls_By_m2_mismatch", t_ctrl_by2),
    ]
    for name, fn in tests:
        must_fail(name, fn)
    return len(tests)


def main() -> int:
    dman = json.loads((DATA / "manifest.json").read_text())
    solve_md5, solve_fixed_sha = verify_data_manifest(dman, DATA)
    shards = [json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes())) for i in range(4)]
    ctrl = json.loads(gzip.decompress((DATA / "controls.json.gz").read_bytes()))
    summary = json.loads((ROOT / "summary.json").read_text())

    ares = check_archive(shards, summary)
    cres = check_controls(ctrl, summary)
    nt = run_tamper_tests(dman, shards, ctrl, summary)

    print("PC-004205 VERIFICATION PASSED")
    print(f"data_manifest: {len(dman['files'])} files, {dman['total_gz_bytes']} gz bytes / {dman['total_raw_bytes']} raw bytes")
    print(f"solve.cpp md5: {solve_md5}")
    print(f"solve_fixed.cpp sha256: {solve_fixed_sha}")
    print(f"archive: 512/512 complete, failed=0, {ares['n_snaps']} snapshots, nonfinite=0")
    print(f"archive_invariants: max_gauss={ares['max_gauss']:.6e} max_divB={ares['max_divb']:.6e} max_etot_resid={ares['max_etot_res']:.6e} max_rand_resid={ares['max_rand_res']:.6e} max_dP={ares['max_dp']:.6e} max_eb0_err={ares['max_eb0_err']:.6e}")
    print(f"t0_spectrum_sum: [{ares['h0_min']:.6f}, {ares['h0_max']:.6f}] vs analytic {ares['dens_mean_analytic']:.6f}")
    og64 = summary["overlap_geometry"]["Ly64"]
    og128 = summary["overlap_geometry"]["Ly128"]
    print(f"overlap_Ly64: a_mid={og64['a_mid']:.6f} Bx_mid/B0={og64['Bx_mid_B0']:.6f} n_mid={og64['n_mid']:.6f} beta_tot_mid={og64['beta_tot_eff_mid']:.6f} sigma_eff/B02={og64['sigma_eff_mid_over_B02']:.6f}")
    print(f"overlap_Ly128: a_mid={og128['a_mid']:.6f} Bx_mid/B0={og128['Bx_mid_B0']:.6f} n_mid={og128['n_mid']:.6f} beta_tot_mid={og128['beta_tot_eff_mid']:.6f} sigma_eff/B02={og128['sigma_eff_mid_over_B02']:.6f}")
    for r in ares["case_report"]:
        print(
            f"case={r['case']} B0={r['b0']:.2f} nx={r['nx']:3d} "
            f"dEt16/32={r['dEtot_ratio_16_32']:.4f} dEt32/|dEb|={r['dEtot32_pct']:.2f}% "
            f"fe_raw32={r['fe_raw32']:.3f} fe_sub32={r['fe_sub32']:.3f} "
            f"kap={r['kap_t0']:.1f}->{r['kap_tf']:.1f} T2/Tsh={r['mj2_t2']:.4f} "
            f"e_f32/16={r['elec_f32_16']:.3f} plat={r['plateau_dec']:.3f}dec"
        )
    print(f"controls: {cres['n_runs']}/{cres['n_runs']} complete, failed=0, max_work_err={cres['max_werr']:.6e}, max_gauss={cres['max_g']:.6e}, max_divB={cres['max_db']:.6e}, max_epar_pre_bias={cres['max_epar_bias']:.6e}")
    print(f"challenge_4549_numeric: raw_j_over_n_span={cres['c4549_raw_span']:.3f} v_corrected_span={cres['c4549_vcor_span']:.3f}")
    print(f"tamper_tests: {nt}/{nt} rejected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
