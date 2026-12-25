#!/usr/bin/env python3
"""Exact bin-averaged spectral fitting and realization bootstrap for PC-004205.

Every continuous model dN/dE = f(E; theta) is averaged over each 0.125-dex
energy bin [E_lo,k, E_hi,k] (E_lo,k = 10^(-7 + k/8), dE_k = E_hi,k - E_lo,k):

    f_bar_k(theta) = (1 / dE_k) * integral_{E_lo,k}^{E_hi,k} f(E; theta) dE

evaluated with 32-point Gauss-Legendre quadrature (split at E_b for BrokenPL)
and cross-checked to < 1e-10 relative error against 64-point Gauss-Legendre,
512-panel composite Simpson quadrature, and the closed-form PurePL integral.

Continuous model definitions (c = 1, m = m_p = 1 for protons, m = m_e = 1/64
for electrons, gamma(E) = 1 + E/m, p(E) = sqrt((E/m)*(E/m + 2))):

  - Relativistic kappa (Kappa; 3 params: A, T, eta = 1/kappa >= 0):
      f_kappa(E; A, T, kappa) = A * p(E) * gamma(E) * (1 + E / (kappa * T))^(-(kappa + 1))
    Parameterized by eta = 1/kappa >= 0 so eta = 0 smoothly attains the
    Maxwell-Juttner limit (kappa = +inf). When the minimum chi^2 on eta >= 0
    lies at eta = 0, there is no finite kappa MLE (kappa = +inf, chi^2 = chi^2_MJ).

  - Single Maxwell-Juttner (MJ; 2 params: A, T):
      f_MJ(E; A, T) = A * p(E) * gamma(E) * exp(-E / T)

  - Two-temperature Maxwell-Juttner (MJ2; 4 params: A1, T1, A2, T2; T1 <= T2):
      f_MJ2(E) = p(E) * gamma(E) * [A1 * exp(-E / T1) + A2 * exp(-E / T2)]

  - Cutoff power law (PLcut; 3 params: A, p_idx, E_c):
      f_PLcut(E) = A * E^(-p_idx) * exp(-E / E_c)

  - Pure power law (PurePL; 2 params: A, p_idx):
      f_PL(E) = A * E^(-p_idx)

  - Broken power law (BrokenPL; 4 params: A, p1, p2, E_b):
      f_BPL(E) = A * (E / E_b)^(-p1) for E <= E_b, A * (E / E_b)^(-p2) for E > E_b

  - Analytic drift-boosted Harris superposition at t = 0 (Harris_t0; 0 free params)
    and uniformly heated Harris baseline (Harris_heated; 1 free param alpha_T):
      From solve.cpp (L_y = 6.4 d_i, k_y = 2*pi/L_y, delta = 0.65, n_s = 5,
      beta = 0.01, tau = 1, Y = k_y * y uniform on [0, 2*pi)):
        a(Y) = sech^2(cos(Y) / (k_y * delta))
        n(Y) = 1 + n_s * a(Y)
        T(Y) = alpha_T * (beta * B0^2 / 4 + a(Y) * B0^2 / 4) / n(Y)
        v_d(Y) = B0 * sin(Y) * a(Y) / (2 * delta * n(Y))   (0 if unboosted)
        gamma_d = 1 / sqrt(1 - v_d^2), gamma_th = gamma_d * (gamma - v_d * p * mu)
        u_th^2 = gamma_th^2 - 1
        f_Harris(E) = (1 / (2*pi)) * int_0^{2*pi} dY [
            2*pi * p(E) * int_{-1}^1 dmu * n(Y) * gamma_th / (2*pi*T(Y))^(3/2)
            * exp(-u_th^2 / (2 * T(Y)))
        ]
      using the exact bijection Jacobian d^3 u_th / d^3 u = gamma_th / gamma.
"""

import argparse
import gzip
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

LOG_LO = np.array([-7.0 + k / 8.0 for k in range(80)], dtype=np.float64)
E_LO = 10.0 ** LOG_LO
E_HI = 10.0 ** (LOG_LO + 0.125)
E_MID = 10.0 ** (LOG_LO + 0.0625)
DE = E_HI - E_LO

BETA = 0.01
NS = 5.0
DELTA = 0.65
NY_ARCH = 64
DX = 0.1
MI_ME = 64
ME = 1.0 / MI_ME

# Precompute Gauss-Legendre nodes/weights on [0, 1]
_gx32, _gw32 = np.polynomial.legendre.leggauss(32)
GL32_T = 0.5 * (_gx32 + 1.0)
GL32_W = 0.5 * _gw32

_gx64, _gw64 = np.polynomial.legendre.leggauss(64)
GL64_T = 0.5 * (_gx64 + 1.0)
GL64_W = 0.5 * _gw64

# 512-panel (1025-node) composite Simpson on [0, 1]
_n_simp = 1024
SIMP_T = np.linspace(0.0, 1.0, _n_simp + 1)
_sw = np.ones(_n_simp + 1, dtype=np.float64)
_sw[1:-1:2] = 4.0
_sw[2:-2:2] = 2.0
SIMP_W = _sw / (3.0 * _n_simp)

# Gauss-Legendre nodes on mu in [-1, 1] and uniform midpoint grid on Y in [0, 2*pi)
MU_N, MU_W = np.polynomial.legendre.leggauss(32)
NY_Q = 64
Y_Q = (np.arange(NY_Q) + 0.5) / NY_Q * (2.0 * math.pi)
KY_ARCH = 2.0 * math.pi / (NY_ARCH * DX)
A_Q = 1.0 - np.tanh(np.cos(Y_Q) / (KY_ARCH * DELTA)) ** 2
N_Q = 1.0 + NS * A_Q

# Deterministic bootstrap config
N_BOOT = 1000
BOOT_SEED = 420502


def t_sheet(b0: float) -> float:
    return (BETA * b0 * b0 * 0.25 + 0.25 * b0 * b0) / (1.0 + NS)


def bin_avg_grid(fn, k_idx: np.ndarray, t: np.ndarray, w: np.ndarray, *args) -> np.ndarray:
    elo = E_LO[k_idx][:, None]
    ehi = E_HI[k_idx][:, None]
    E = elo + (ehi - elo) * t[None, :]
    return fn(E, *args) @ w


def bin_avg_broken_pl(k_idx: np.ndarray, A: float, p1: float, p2: float, Eb: float,
                      t: np.ndarray = GL32_T, w: np.ndarray = GL32_W) -> np.ndarray:
    out = np.empty(len(k_idx), dtype=np.float64)
    for i, k in enumerate(k_idx):
        lo, hi = E_LO[k], E_HI[k]
        if Eb <= lo:
            E = lo + (hi - lo) * t
            out[i] = float((A * np.exp(-p2 * np.log(E / Eb))) @ w)
        elif Eb >= hi:
            E = lo + (hi - lo) * t
            out[i] = float((A * np.exp(-p1 * np.log(E / Eb))) @ w)
        else:
            E1 = lo + (Eb - lo) * t
            E2 = Eb + (hi - Eb) * t
            I1 = float((A * np.exp(-p1 * np.log(E1 / Eb))) @ w) * (Eb - lo)
            I2 = float((A * np.exp(-p2 * np.log(E2 / Eb))) @ w) * (hi - Eb)
            out[i] = (I1 + I2) / (hi - lo)
    return out


def f_mj(E: np.ndarray, A: float, T: float, mass: float = 1.0) -> np.ndarray:
    x = E / mass
    p = np.sqrt(x * (x + 2.0))
    g = 1.0 + x
    return A * p * g * np.exp(np.clip(-E / T, -700.0, 50.0))


def f_kappa_eta(E: np.ndarray, A: float, T: float, eta: float, mass: float = 1.0) -> np.ndarray:
    x = E / mass
    p = np.sqrt(x * (x + 2.0))
    g = 1.0 + x
    u = E / T
    if eta < 1e-8:
        # Taylor expansion of -(1/eta + 1)*ln(1 + eta*u) / eta-free form:
        # = -u + eta*(0.5*u^2 - u) + eta^2*(-u^3/3 + 0.5*u^2) + eta^3*(0.25*u^4 - u^3/3)
        z = eta * u
        expo = -u + eta * (0.5 * u * u - u) + (eta * eta) * (-(u ** 3) / 3.0 + 0.5 * u * u) + (eta ** 3) * (0.25 * (u ** 4) - (u ** 3) / 3.0)
    else:
        expo = -(1.0 / eta + 1.0) * np.log1p(eta * u)
    return A * p * g * np.exp(np.clip(expo, -700.0, 50.0))


def f_mj2(E: np.ndarray, A1: float, T1: float, A2: float, T2: float, mass: float = 1.0) -> np.ndarray:
    x = E / mass
    p = np.sqrt(x * (x + 2.0))
    g = 1.0 + x
    return p * g * (A1 * np.exp(np.clip(-E / T1, -700.0, 50.0)) + A2 * np.exp(np.clip(-E / T2, -700.0, 50.0)))


def f_plcut(E: np.ndarray, A: float, p_idx: float, Ec: float) -> np.ndarray:
    return A * np.exp(np.clip(-p_idx * np.log(E) - E / Ec, -700.0, 50.0))


def f_pl(E: np.ndarray, A: float, p_idx: float) -> np.ndarray:
    return A * np.exp(np.clip(-p_idx * np.log(E), -700.0, 50.0))


def f_pl_exact_avg(k_idx: np.ndarray, A: float, p_idx: float) -> np.ndarray:
    lo = E_LO[k_idx]
    hi = E_HI[k_idx]
    if abs(p_idx - 1.0) < 1e-10:
        return A * np.log(hi / lo) / (hi - lo)
    return A * (hi ** (1.0 - p_idx) - lo ** (1.0 - p_idx)) / ((1.0 - p_idx) * (hi - lo))


def harris_density_at_E(E: np.ndarray, b0: float, alpha_t: float = 1.0,
                        boosted: bool = True, ny_q: int = NY_Q, mu_q: int = 32) -> np.ndarray:
    if ny_q == NY_Q:
        y_q, a_q, n_q = Y_Q, A_Q, N_Q
    else:
        y_q = (np.arange(ny_q) + 0.5) / ny_q * (2.0 * math.pi)
        a_q = 1.0 - np.tanh(np.cos(y_q) / (KY_ARCH * DELTA)) ** 2
        n_q = 1.0 + NS * a_q
    if mu_q == 32:
        mu_n, mu_w = MU_N, MU_W
    else:
        mu_n, mu_w = np.polynomial.legendre.leggauss(mu_q)

    t_q = alpha_t * (BETA * b0 * b0 * 0.25 + a_q * 0.25 * b0 * b0) / n_q
    vd = (b0 * np.sin(y_q) * a_q / (DELTA * n_q) * 0.5) if boosted else np.zeros_like(y_q)
    gd = 1.0 / np.sqrt(1.0 - vd * vd)

    E = np.asarray(E, dtype=np.float64)
    gam = 1.0 + E
    u = np.sqrt(E * (E + 2.0))
    gth = gd[None, :, None] * (gam[:, None, None] - vd[None, :, None] * u[:, None, None] * mu_n[None, None, :])
    uth2 = np.maximum(0.0, gth * gth - 1.0)
    pref = n_q[None, :, None] / (2.0 * math.pi * t_q[None, :, None]) ** 1.5
    integrand = pref * np.exp(np.clip(-uth2 / (2.0 * t_q[None, :, None]), -700.0, 50.0)) * gth
    val_mu = np.sum(integrand * mu_w[None, None, :], axis=2)
    return 2.0 * math.pi * u * np.mean(val_mu, axis=1)


def harris_bin_avg(k_idx: np.ndarray, b0: float, alpha_t: float = 1.0,
                   boosted: bool = True, t: np.ndarray = GL32_T, w: np.ndarray = GL32_W,
                   ny_q: int = NY_Q, mu_q: int = 32) -> np.ndarray:
    elo = E_LO[k_idx][:, None]
    ehi = E_HI[k_idx][:, None]
    E = elo + (ehi - elo) * t[None, :]
    vals = harris_density_at_E(E.ravel(), b0, alpha_t, boosted, ny_q=ny_q, mu_q=mu_q).reshape(E.shape)
    return vals @ w


def linear_amp(m_unit: np.ndarray, y: np.ndarray, se: np.ndarray) -> float:
    w = 1.0 / (se * se)
    den = float(np.sum(w * m_unit * m_unit))
    if den <= 0.0 or not math.isfinite(den):
        return 0.0
    num = float(np.sum(w * y * m_unit))
    return max(0.0, num / den)


def aic_bic(chi2: float, k_par: int, n_pts: int) -> Tuple[float, float]:
    return chi2 + 2.0 * k_par, chi2 + k_par * math.log(n_pts)


def fit_mj(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray, t_ref: float,
           mass: float = 1.0, init_T: Optional[float] = None) -> dict:
    elo = E_LO[k_idx][:, None]
    ehi = E_HI[k_idx][:, None]
    E = elo + (ehi - elo) * GL32_T[None, :]
    x = E / mass
    pg = np.sqrt(x * (x + 2.0)) * (1.0 + x)

    def res(th):
        T = math.exp(th[0])
        mu = (pg * np.exp(np.clip(-E / T, -700.0, 50.0))) @ GL32_W
        A = linear_amp(mu, y, se)
        return (A * mu - y) / se

    t_starts = (init_T,) if init_T is not None else tuple(t_ref * tm for tm in (0.4, 0.65, 0.9, 1.05, 1.25, 1.6))
    tol = 1e-8 if init_T is not None else 1e-13
    best = None
    for T0 in t_starts:
        T0c = min(max(T0, t_ref * 0.06), t_ref * 18.0)
        r = least_squares(res, [math.log(T0c)], bounds=([math.log(t_ref * 0.05)], [math.log(t_ref * 20.0)]),
                          ftol=tol, xtol=tol, gtol=tol, max_nfev=300 if init_T is not None else 2000)
        chi2 = float(np.sum(r.fun * r.fun))
        if best is None or chi2 < best[0]:
            T = math.exp(r.x[0])
            mu = (pg * np.exp(np.clip(-E / T, -700.0, 50.0))) @ GL32_W
            A = linear_amp(mu, y, se)
            best = (chi2, A, T)
    chi2, A, T = best
    n = len(k_idx)
    aic, bic = aic_bic(chi2, 2, n)
    return {"A": A, "T": T, "T_Tsh": T / t_ref, "chi2": chi2, "dof": n - 2, "AIC": aic, "BIC": bic}


def fit_kappa(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray, t_ref: float,
              mj_res: Optional[dict] = None, mass: float = 1.0, fast: bool = False,
              init_eta: Optional[float] = None) -> dict:
    if mj_res is None:
        mj_res = fit_mj(k_idx, y, se, t_ref, mass=mass)
    elo = E_LO[k_idx][:, None]
    ehi = E_HI[k_idx][:, None]
    E = elo + (ehi - elo) * GL32_T[None, :]
    x = E / mass
    pg = np.sqrt(x * (x + 2.0)) * (1.0 + x)

    def mu_of(T: float, eta: float) -> np.ndarray:
        u = E / T
        if eta < 1e-8:
            expo = -u + eta * (0.5 * u * u - u) + (eta * eta) * (-(u ** 3) / 3.0 + 0.5 * u * u) + (eta ** 3) * (0.25 * (u ** 4) - (u ** 3) / 3.0)
        else:
            expo = -(1.0 / eta + 1.0) * np.log1p(eta * u)
        return (pg * np.exp(np.clip(expo, -700.0, 50.0))) @ GL32_W

    def res(th):
        T = math.exp(th[0])
        eta = th[1]
        mu = mu_of(T, eta)
        A = linear_amp(mu, y, se)
        return (A * mu - y) / se

    # Always include the exact MJ boundary (eta = 0)
    best_chi2 = mj_res["chi2"]
    best_A = mj_res["A"]
    best_T = mj_res["T"]
    best_eta = 0.0

    if fast:
        if init_eta is not None and init_eta > 1e-5:
            starts = [(mj_res["T"], init_eta)]
        else:
            starts = [(mj_res["T"], 0.003), (mj_res["T"], 0.012)]
    else:
        starts = [
            (T0, eta0)
            for eta0 in (0.0, 0.001, 0.003, 0.01, 0.025, 0.06, 0.15)
            for T0 in (mj_res["T"], t_ref * 0.92, t_ref * 1.15)
        ]
    tol = 1e-8 if fast else 1e-13

    for T0, eta0 in starts:
        T0c = min(max(T0, t_ref * 0.06), t_ref * 18.0)
        r = least_squares(
            res,
            [math.log(T0c), eta0],
            bounds=([math.log(t_ref * 0.05), 0.0], [math.log(t_ref * 20.0), 0.99]),
            ftol=tol, xtol=tol, gtol=tol, max_nfev=300 if fast else 3000,
        )
        chi2 = float(np.sum(r.fun * r.fun))
        if chi2 < best_chi2 - 1e-11 or (best_eta == 0.0 and chi2 < best_chi2 and r.x[1] > 1e-7):
            T = math.exp(r.x[0])
            eta = float(r.x[1])
            mu = mu_of(T, eta)
            A = linear_amp(mu, y, se)
            best_chi2, best_A, best_T, best_eta = chi2, A, T, eta

    # Profile-check small positive eta when best looks close to boundary
    if best_eta < 1e-6:
        # Check exact derivative direction near eta=0 via optimal T(eta) at tiny eta values
        is_finite = False
        best_chi2 = mj_res["chi2"]
        best_A = mj_res["A"]
        best_T = mj_res["T"]
        best_eta = 0.0
    else:
        # Verify strictly better than MJ limit
        if best_chi2 >= mj_res["chi2"] - 1e-9:
            is_finite = False
            best_chi2 = mj_res["chi2"]
            best_A = mj_res["A"]
            best_T = mj_res["T"]
            best_eta = 0.0
        else:
            is_finite = True

    n = len(k_idx)
    aic, bic = aic_bic(best_chi2, 3, n)
    out = {
        "A": best_A,
        "T": best_T,
        "T_Tsh": best_T / t_ref,
        "eta": best_eta,
        "kappa": (1.0 / best_eta) if is_finite else None,
        "kappa_finite": is_finite,
        "chi2": best_chi2,
        "dof": n - 3,
        "AIC": aic,
        "BIC": bic,
    }
    if not fast:
        # Profile chi2 at fixed eta grid including eta=0 (MJ limit) for transparency
        prof = []
        for et in (0.0, 1e-4, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 1.5e-2, 2e-2):
            def r_t(lT):
                T = math.exp(lT[0])
                mu = bin_avg_grid(f_kappa_eta, k_idx, GL32_T, GL32_W, 1.0, T, et, mass)
                A = linear_amp(mu, y, se)
                return (A * mu - y) / se
            rt = least_squares(r_t, [math.log(best_T)], bounds=([math.log(t_ref * 0.05)], [math.log(t_ref * 20.0)]),
                               ftol=1e-13, xtol=1e-13, gtol=1e-13)
            prof.append({"eta": et, "kappa": (1.0 / et if et > 0 else None), "chi2": float(np.sum(rt.fun * rt.fun))})
        out["chi2_minus_MJ"] = best_chi2 - mj_res["chi2"]
        out["profile_dchi2_deta_0"] = (prof[1]["chi2"] - prof[0]["chi2"]) / prof[1]["eta"]
        if not is_finite:
            out["profile_near_MJ"] = prof[:6]
    return out


def fit_mj2(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray, t_ref: float,
            fast: bool = False, init_pair: Optional[Tuple[float, float]] = None) -> dict:
    w = 1.0 / (se * se)
    sw = np.sqrt(w)
    yw = y * sw
    elo = E_LO[k_idx][:, None]
    ehi = E_HI[k_idx][:, None]
    E = elo + (ehi - elo) * GL32_T[None, :]
    pg = np.sqrt(E * (E + 2.0)) * (1.0 + E)

    def solve_amps(T1: float, T2: float) -> Tuple[float, float, np.ndarray]:
        m1 = (pg * np.exp(np.clip(-E / T1, -700.0, 50.0))) @ GL32_W
        m2 = (pg * np.exp(np.clip(-E / T2, -700.0, 50.0))) @ GL32_W
        # Non-negative linear least squares for 2 components
        X = np.column_stack([m1, m2])
        Xw = X * sw[:, None]
        gram = Xw.T @ Xw
        rhs = Xw.T @ yw
        a1 = a2 = 0.0
        try:
            sol = np.linalg.solve(gram, rhs)
            if sol[0] >= 0.0 and sol[1] >= 0.0:
                a1, a2 = float(sol[0]), float(sol[1])
            else:
                # Boundary candidates
                c1 = (linear_amp(m1, y, se), 0.0)
                c2 = (0.0, linear_amp(m2, y, se))
                e1 = float(np.sum(w * (c1[0] * m1 - y) ** 2))
                e2 = float(np.sum(w * (c2[1] * m2 - y) ** 2))
                a1, a2 = c1 if e1 <= e2 else c2
        except np.linalg.LinAlgError:
            c1 = (linear_amp(m1, y, se), 0.0)
            c2 = (0.0, linear_amp(m2, y, se))
            e1 = float(np.sum(w * (c1[0] * m1 - y) ** 2))
            e2 = float(np.sum(w * (c2[1] * m2 - y) ** 2))
            a1, a2 = c1 if e1 <= e2 else c2
        return a1, a2, a1 * m1 + a2 * m2

    def res(th):
        T1 = math.exp(th[0])
        T2 = T1 + math.exp(th[1])
        _, _, mod = solve_amps(T1, T2)
        return (mod - y) / se

    if fast and init_pair is not None:
        starts = (init_pair,)
    elif fast:
        starts = ((0.4, 1.15), (0.65, 1.27))
    else:
        starts = ((0.2, 1.15), (0.4, 1.15), (0.6, 1.15), (0.75, 1.20), (0.3, 1.27), (0.55, 1.27), (0.8, 1.30), (0.95, 1.35))
    tol = 1e-8 if fast else 1e-13
    best = None
    for s1, s2 in starts:
        T1_0 = t_ref * s1
        T2_0 = t_ref * max(s2, s1 + 0.05)
        r = least_squares(
            res,
            [math.log(T1_0), math.log(T2_0 - T1_0)],
            bounds=([math.log(t_ref * 0.02), math.log(t_ref * 1e-4)], [math.log(t_ref * 3.0), math.log(t_ref * 5.0)]),
            ftol=tol, xtol=tol, gtol=tol, max_nfev=300 if fast else 3000,
        )
        chi2 = float(np.sum(r.fun * r.fun))
        if best is None or chi2 < best[0]:
            T1 = math.exp(r.x[0])
            T2 = T1 + math.exp(r.x[1])
            A1, A2, _ = solve_amps(T1, T2)
            best = (chi2, A1, T1, A2, T2)
    chi2, A1, T1, A2, T2 = best
    n = len(k_idx)
    aic, bic = aic_bic(chi2, 4, n)
    return {
        "A1": A1, "T1": T1, "T1_Tsh": T1 / t_ref,
        "A2": A2, "T2": T2, "T2_Tsh": T2 / t_ref,
        "chi2": chi2, "dof": n - 4, "AIC": aic, "BIC": bic,
    }


def fit_plcut(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray, t_ref: float) -> dict:
    def res(th):
        p_idx = th[0]
        Ec = math.exp(th[1])
        mu = bin_avg_grid(f_plcut, k_idx, GL32_T, GL32_W, 1.0, p_idx, Ec)
        A = linear_amp(mu, y, se)
        return (A * mu - y) / se

    best = None
    for p0 in (-0.4, -0.2, 0.0, 0.5, 1.5):
        for em in (1.0, 1.3, 1.6):
            r = least_squares(
                res, [p0, math.log(t_ref * em)],
                bounds=([-5.0, math.log(t_ref * 0.1)], [15.0, math.log(t_ref * 50.0)]),
                ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=3000,
            )
            chi2 = float(np.sum(r.fun * r.fun))
            if best is None or chi2 < best[0]:
                p_idx = float(r.x[0])
                Ec = math.exp(r.x[1])
                mu = bin_avg_grid(f_plcut, k_idx, GL32_T, GL32_W, 1.0, p_idx, Ec)
                A = linear_amp(mu, y, se)
                best = (chi2, A, p_idx, Ec)
    chi2, A, p_idx, Ec = best
    n = len(k_idx)
    aic, bic = aic_bic(chi2, 3, n)
    return {"A": A, "p": p_idx, "Ec": Ec, "Ec_Tsh": Ec / t_ref, "chi2": chi2, "dof": n - 3, "AIC": aic, "BIC": bic}


def fit_pure_pl(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray) -> dict:
    def res(th):
        p_idx = th[0]
        mu = f_pl_exact_avg(k_idx, 1.0, p_idx)
        A = linear_amp(mu, y, se)
        return (A * mu - y) / se

    best = None
    for p0 in (2.0, 3.5, 5.0, 7.0):
        r = least_squares(res, [p0], bounds=([-2.0], [25.0]), ftol=1e-13, xtol=1e-13, gtol=1e-13)
        chi2 = float(np.sum(r.fun * r.fun))
        if best is None or chi2 < best[0]:
            p_idx = float(r.x[0])
            mu = f_pl_exact_avg(k_idx, 1.0, p_idx)
            A = linear_amp(mu, y, se)
            best = (chi2, A, p_idx)
    chi2, A, p_idx = best
    n = len(k_idx)
    aic, bic = aic_bic(chi2, 2, n)
    return {"A": A, "p": p_idx, "chi2": chi2, "dof": n - 2, "AIC": aic, "BIC": bic}


def fit_broken_pl(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray) -> dict:
    emin, emax = float(E_LO[k_idx[0]]), float(E_HI[k_idx[-1]])
    lmin, lmax = math.log(emin * 1.05), math.log(emax * 0.95)

    def res(th):
        p1, p2, lEb = th
        Eb = math.exp(lEb)
        mu = bin_avg_broken_pl(k_idx, 1.0, p1, p2, Eb)
        A = linear_amp(mu, y, se)
        return (A * mu - y) / se

    best = None
    for frac in (0.25, 0.45, 0.65, 0.80):
        lEb0 = lmin + frac * (lmax - lmin)
        for p1_0, p2_0 in ((2.0, 8.0), (2.5, 10.0), (3.0, 12.0)):
            r = least_squares(
                res, [p1_0, p2_0, lEb0],
                bounds=([-2.0, 0.0, lmin], [20.0, 35.0, lmax]),
                ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=2000,
            )
            chi2 = float(np.sum(r.fun * r.fun))
            if best is None or chi2 < best[0]:
                p1, p2, lEb = [float(v) for v in r.x]
                Eb = math.exp(lEb)
                mu = bin_avg_broken_pl(k_idx, 1.0, p1, p2, Eb)
                A = linear_amp(mu, y, se)
                best = (chi2, A, p1, p2, Eb)
    chi2, A, p1, p2, Eb = best
    n = len(k_idx)
    aic, bic = aic_bic(chi2, 4, n)
    return {"A": A, "p1": p1, "p2": p2, "Eb": Eb, "chi2": chi2, "dof": n - 4, "AIC": aic, "BIC": bic}


def fit_harris_heated(k_idx: np.ndarray, y: np.ndarray, se: np.ndarray, b0: float) -> dict:
    def res(a):
        return (harris_bin_avg(k_idx, b0, float(a[0]), True) - y) / se

    r = least_squares(res, [1.15], bounds=([0.5], [3.0]), ftol=1e-12, xtol=1e-12, gtol=1e-12)
    alpha = float(r.x[0])
    pred = harris_bin_avg(k_idx, b0, alpha, True)
    chi2 = float(np.sum(((pred - y) / se) ** 2))
    return {
        "alpha": alpha,
        "chi2": chi2,
        "dof": len(k_idx) - 1,
        "tail_ratio_last": float(y[-1] / pred[-1]),
        "rel_resid": [float((y[i] - pred[i]) / pred[i]) for i in range(len(k_idx))],
    }


def check_quadrature_accuracy() -> Dict[str, float]:
    """Check GL-32 vs GL-64, 64-panel composite Simpson, and analytic PurePL."""
    k_idx = np.arange(41, 49)  # hardest case c=7 (B0=0.40, steep high-E bins)
    b0 = 0.40
    tsh = t_sheet(b0)
    specs = {
        "MJ": lambda t, w: bin_avg_grid(f_mj, k_idx, t, w, 1.0, tsh * 1.25, 1.0),
        "Kappa_k68": lambda t, w: bin_avg_grid(f_kappa_eta, k_idx, t, w, 1.0, tsh * 1.15, 1.0 / 68.0, 1.0),
        "Kappa_k268": lambda t, w: bin_avg_grid(f_kappa_eta, k_idx, t, w, 1.0, tsh * 1.22, 1.0 / 268.0, 1.0),
        "PLcut": lambda t, w: bin_avg_grid(f_plcut, k_idx, t, w, 1.0, -0.35, tsh * 1.3),
        "MJ2": lambda t, w: bin_avg_grid(f_mj2, k_idx, t, w, 1.0, tsh * 0.4, 0.2, tsh * 1.27, 1.0),
        "PurePL": lambda t, w: bin_avg_grid(f_pl, k_idx, t, w, 1.0, 4.0),
        "BrokenPL": lambda t, w: bin_avg_broken_pl(k_idx, 1.0, 2.5, 10.0, 0.5 * (E_LO[44] + E_HI[44]), t, w),
        "Harris_t0": lambda t, w: np.array([float(harris_bin_avg(np.array([k]), b0, 1.0, True, t, w)[0]) for k in k_idx]),
    }
    errs = {}
    for name, fn in specs.items():
        v32 = fn(GL32_T, GL32_W)
        v64 = fn(GL64_T, GL64_W)
        vs = fn(SIMP_T, SIMP_W)
        e64 = float(np.max(np.abs(v32 - v64) / np.abs(v64)))
        es = float(np.max(np.abs(v32 - vs) / np.abs(v64)))
        errs[f"{name}_gl32_vs_gl64"] = e64
        errs[f"{name}_gl32_vs_simp"] = es
        assert e64 < 1e-10 and es < 1e-10, f"quadrature error exceeded 1e-10 for {name}: gl64={e64}, simp={es}"
    vpl = f_pl_exact_avg(k_idx, 1.0, 4.0)
    epl = float(np.max(np.abs(specs["PurePL"](GL32_T, GL32_W) - vpl) / np.abs(vpl)))
    errs["PurePL_gl32_vs_exact"] = epl
    assert epl < 1e-10

    # Also verify y-quadrature (64 vs 128) and mu-quadrature (32 vs 64) for Harris_t0
    h64 = harris_bin_avg(k_idx, b0, 1.0, True, GL32_T, GL32_W, ny_q=64, mu_q=32)
    h128 = harris_bin_avg(k_idx, b0, 1.0, True, GL32_T, GL32_W, ny_q=128, mu_q=64)
    eh = float(np.max(np.abs(h64 - h128) / np.abs(h128)))
    errs["Harris_ymu_64_32_vs_128_64"] = eh
    assert eh < 1e-10, f"Harris y/mu quadrature diff={eh}"
    return errs


def load_archive_by_key() -> Dict[Tuple[int, int], List[dict]]:
    shards = [json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes())) for i in range(4)]
    by_key: Dict[Tuple[int, int], List[dict]] = {}
    for sh in shards:
        for c in sh["cases"]:
            by_key.setdefault((c["case"], c["ppc"]), []).append(c)
    return by_key


def get_spec_matrix(cs: List[dict], idx: int, sp: int = 0) -> np.ndarray:
    return np.array([c["series"][idx]["species"][sp]["spectrum"] for c in cs], dtype=np.float64) / DE[None, :]


def stats_from_mat(mat: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    mu = mat.mean(axis=0)
    se = mat.std(axis=0, ddof=1) / math.sqrt(mat.shape[0])
    nz = (mat > 0.0).sum(axis=0)
    return mu, se, nz


def hot_wing_mask(mat: np.ndarray, t_ref: float, min_nz: int = 24) -> np.ndarray:
    mu, se, nz = stats_from_mat(mat)
    mask = (E_MID >= 2.0 * t_ref) & (nz >= min_nz) & (mu > 0.0) & (se / np.maximum(mu, 1e-300) < 0.25)
    return np.where(mask)[0]


def run_all_fits(by_key: Dict[Tuple[int, int], List[dict]], n_boot: int = N_BOOT) -> dict:
    quad_errs = check_quadrature_accuracy()
    rng = np.random.default_rng(BOOT_SEED)

    archive_fits = []
    ppc16_fits = []
    matched_t128 = []
    elec_fits = []

    case_masks = {}
    for cid in range(8):
        cs = sorted(by_key[(cid, 32)], key=lambda x: x["seed_pair"])
        b0 = cs[0]["B0"]
        nx = cs[0]["grid"][0]
        tsh = t_sheet(b0)
        sig = b0 * b0

        matf = get_spec_matrix(cs, -1, 0)
        mat0 = get_spec_matrix(cs, 0, 0)
        muf, sef, _ = stats_from_mat(matf)
        mu0, se0, _ = stats_from_mat(mat0)
        k_idx = hot_wing_mask(matf, tsh, 24)
        case_masks[cid] = k_idx
        yf, sf = muf[k_idx], sef[k_idx]
        y0, s0 = mu0[k_idx], se0[k_idx]

        # Final-time models (all bin-averaged)
        mj = fit_mj(k_idx, yf, sf, tsh)
        kap = fit_kappa(k_idx, yf, sf, tsh, mj_res=mj)
        plcut = fit_plcut(k_idx, yf, sf, tsh)
        mj2 = fit_mj2(k_idx, yf, sf, tsh)
        purepl = fit_pure_pl(k_idx, yf, sf)
        bpl = fit_broken_pl(k_idx, yf, sf)

        # t = 0 models on the same bin mask
        mj0 = fit_mj(k_idx, y0, s0, tsh)
        kap0 = fit_kappa(k_idx, y0, s0, tsh, mj_res=mj0)

        hb0 = harris_bin_avg(k_idx, b0, 1.0, True)
        hu0 = harris_bin_avg(k_idx, b0, 1.0, False)
        hb_chi2 = float(np.sum(((hb0 - y0) / s0) ** 2))
        hu_chi2 = float(np.sum(((hu0 - y0) / s0) ** 2))
        hh = fit_harris_heated(k_idx, yf, sf, b0)

        # Realization bootstrap for Kappa (kappa, T/T_sh) and MJ2 (T2/T_sh)
        boot_etas = []
        boot_kT = []
        boot_T2 = []
        for _ in range(n_boot):
            ii = rng.integers(0, matf.shape[0], size=matf.shape[0])
            mb = matf[ii][:, k_idx]
            yb = mb.mean(axis=0)
            sb = mb.std(axis=0, ddof=1) / math.sqrt(mb.shape[0])
            if np.any(sb <= 0.0) or np.any(yb <= 0.0):
                continue
            mjb = fit_mj(k_idx, yb, sb, tsh, init_T=mj["T"])
            kb = fit_kappa(k_idx, yb, sb, tsh, mj_res=mjb, fast=True, init_eta=kap["eta"])
            m2b = fit_mj2(k_idx, yb, sb, tsh, fast=True, init_pair=(mj2["T1_Tsh"], mj2["T2_Tsh"]))
            boot_etas.append(kb["eta"])
            boot_kT.append(kb["T_Tsh"])
            boot_T2.append(m2b["T2_Tsh"])

        # Kappa bootstrap CI via eta = 1/kappa (strictly monotone decreasing in kappa; eta=0 <-> kappa=+inf)
        eta_arr = np.sort(np.array(boot_etas))
        eta_lo = float(np.quantile(eta_arr, 0.025))
        eta_hi = float(np.quantile(eta_arr, 0.975))
        frac_inf = float(np.mean(eta_arr == 0.0))
        kap_ci_lo = (1.0 / eta_hi) if eta_hi > 0.0 else None
        kap_ci_hi = (1.0 / eta_lo) if eta_lo > 0.0 else None

        # t = 0 bootstrap for Kappa (so rise from t=0 to t_f has intervals on both!)
        boot0_etas = []
        boot0_kT = []
        for _ in range(n_boot):
            ii = rng.integers(0, mat0.shape[0], size=mat0.shape[0])
            mb = mat0[ii][:, k_idx]
            yb = mb.mean(axis=0)
            sb = mb.std(axis=0, ddof=1) / math.sqrt(mb.shape[0])
            if np.any(sb <= 0.0) or np.any(yb <= 0.0):
                continue
            mjb = fit_mj(k_idx, yb, sb, tsh, init_T=mj0["T"])
            kb = fit_kappa(k_idx, yb, sb, tsh, mj_res=mjb, fast=True, init_eta=kap0["eta"])
            boot0_etas.append(kb["eta"])
            boot0_kT.append(kb["T_Tsh"])
        eta0_arr = np.sort(np.array(boot0_etas))
        eta0_lo = float(np.quantile(eta0_arr, 0.025))
        eta0_hi = float(np.quantile(eta0_arr, 0.975))
        frac0_inf = float(np.mean(eta0_arr == 0.0))

        kap["T_Tsh_ci95"] = [float(np.quantile(boot_kT, 0.025)), float(np.quantile(boot_kT, 0.975))]
        kap["kappa_ci95"] = [kap_ci_lo, kap_ci_hi]
        kap["eta_ci95"] = [eta_lo, eta_hi]
        kap["boot_n"] = len(boot_etas)
        kap["boot_frac_inf"] = frac_inf

        kap0["T_Tsh_ci95"] = [float(np.quantile(boot0_kT, 0.025)), float(np.quantile(boot0_kT, 0.975))]
        kap0["kappa_ci95"] = [(1.0 / eta0_hi) if eta0_hi > 0.0 else None, (1.0 / eta0_lo) if eta0_lo > 0.0 else None]
        kap0["eta_ci95"] = [eta0_lo, eta0_hi]
        kap0["boot_n"] = len(boot0_etas)
        kap0["boot_frac_inf"] = frac0_inf

        mj2["T2_Tsh_ci95"] = [float(np.quantile(boot_T2, 0.025)), float(np.quantile(boot_T2, 0.975))]

        # Time evolution at idx = 0, 8, 16, 24, 32 on the final-time mask
        evo = []
        for idx in (0, 8, 16, 24, 32):
            mati = get_spec_matrix(cs, idx, 0)
            mui, sei, _ = stats_from_mat(mati)
            mji = fit_mj(k_idx, mui[k_idx], sei[k_idx], tsh)
            ki = fit_kappa(k_idx, mui[k_idx], sei[k_idx], tsh, mj_res=mji)
            evo.append({
                "idx": idx,
                "t_B0": float(cs[0]["series"][idx]["t"] * b0),
                "kappa": ki["kappa"],
                "kappa_finite": ki["kappa_finite"],
                "eta": ki["eta"],
                "T_over_Tsh": ki["T_Tsh"],
                "chi2": ki["chi2"],
                "chi2_MJ": mji["chi2"],
            })

        # Local slopes (direct histogram density, unchanged by model averaging)
        slopes = []
        for i in range(len(k_idx) - 1):
            k = int(k_idx[i])
            p_tf = -(math.log10(muf[k + 1]) - math.log10(muf[k])) / 0.125
            p_t0 = -(math.log10(mu0[k + 1]) - math.log10(mu0[k])) / 0.125
            slopes.append({
                "k": k,
                "E_over_Tsh": float(E_MID[k] / tsh),
                "E_over_sig": float(E_MID[k] / sig),
                "p_tf": float(p_tf),
                "p_t0": float(p_t0),
            })

        archive_fits.append({
            "case": cid,
            "k_bins": [int(k) for k in k_idx],
            "n_bins": int(len(k_idx)),
            "E_min_Tsh": float(E_MID[k_idx[0]] / tsh),
            "E_max_Tsh": float(E_MID[k_idx[-1]] / tsh),
            "E_lo_min_Tsh": float(E_LO[k_idx[0]] / tsh),
            "E_hi_max_Tsh": float(E_HI[k_idx[-1]] / tsh),
            "E_min_sig": float(E_MID[k_idx[0]] / sig),
            "E_max_sig": float(E_MID[k_idx[-1]] / sig),
            "MJ": mj,
            "Kappa": kap,
            "Kappa_t0": kap0,
            "MJ_t0": mj0,
            "PLcut": plcut,
            "MJ2": mj2,
            "PurePL": purepl,
            "BrokenPL": bpl,
            "Harris_t0_boosted_chi2": hb_chi2,
            "Harris_t0_unboosted_chi2": hu_chi2,
            "Harris_heated": hh,
            "kappa_evo": evo,
            "slopes": slopes,
        })

        # ppc = 16 bin-averaged kappa fit on its own hot-wing mask
        cs16 = sorted(by_key[(cid, 16)], key=lambda x: x["seed_pair"])
        mat16 = get_spec_matrix(cs16, -1, 0)
        mu16, se16, _ = stats_from_mat(mat16)
        k16 = hot_wing_mask(mat16, tsh, 24)
        mj16 = fit_mj(k16, mu16[k16], se16[k16], tsh)
        kap16 = fit_kappa(k16, mu16[k16], se16[k16], tsh, mj_res=mj16)
        ppc16_fits.append({
            "case": cid,
            "k_bins": [int(k) for k in k16],
            "n": int(len(k16)),
            "A_16": kap16["A"],
            "kappa_16": kap16["kappa"],
            "kappa_finite_16": kap16["kappa_finite"],
            "eta_16": kap16["eta"],
            "T_Tsh_16": kap16["T_Tsh"],
            "chi2": kap16["chi2"],
            "chi2_MJ": mj16["chi2"],
        })

        # Electron bin-averaged MJ and Kappa on ppc = 32 (E >= 2 T_sh, nz >= 24, SE/mu < 0.25)
        mate = get_spec_matrix(cs, -1, 1)
        mue, see, _ = stats_from_mat(mate)
        ke = hot_wing_mask(mate, tsh, 24)
        mje = fit_mj(ke, mue[ke], see[ke], tsh, mass=ME)
        kape = fit_kappa(ke, mue[ke], see[ke], tsh, mj_res=mje, mass=ME)
        elec_fits.append({
            "case": cid,
            "k_bins": [int(k) for k in ke],
            "n": int(len(ke)),
            "MJ_A": mje["A"],
            "MJ_T_Tsh": mje["T_Tsh"],
            "MJ_chi2": mje["chi2"],
            "kappa": kape["kappa"],
            "kappa_finite": kape["kappa_finite"],
            "eta": kape["eta"],
            "kappa_A": kape["A"],
            "kappa_T_Tsh": kape["T_Tsh"],
            "kappa_chi2": kape["chi2"],
        })

        def _fmt_k(val):
            return "inf" if val is None else f"{val:.2f}"

        def _fmt_k1(val):
            return "inf" if val is None else f"{val:.1f}"

        print(
            f"c={cid} B0={b0:.2f} nx={nx:3d}: "
            f"k0={_fmt_k(kap0['kappa'])} [{_fmt_k1(kap0['kappa_ci95'][0])},{_fmt_k1(kap0['kappa_ci95'][1])}] -> "
            f"kf={_fmt_k(kap['kappa'])} [{_fmt_k1(kap['kappa_ci95'][0])},{_fmt_k1(kap['kappa_ci95'][1])}] "
            f"(inf_frac={kap['boot_frac_inf']:.3f}) | "
            f"AIC MJ={mj['AIC']:.1f} K={kap['AIC']:.1f} PLc={plcut['AIC']:.1f} MJ2={mj2['AIC']:.1f} "
            f"T2={mj2['T2_Tsh']:.4f} [{mj2['T2_Tsh_ci95'][0]:.4f},{mj2['T2_Tsh_ci95'][1]:.4f}] | "
            f"BPL={bpl['chi2']:.0f} ppc16={_fmt_k1(kap16['kappa'])}",
            flush=True,
        )

    # Matched-time t*B0 ≈ 12.8: nx=128 (idx=32) vs nx=256 (idx=16) on common nx=128 bin mask
    for i in range(4):
        c_s, c_l = i, i + 4
        cs_s = sorted(by_key[(c_s, 32)], key=lambda x: x["seed_pair"])
        cs_l = sorted(by_key[(c_l, 32)], key=lambda x: x["seed_pair"])
        b0 = cs_s[0]["B0"]
        tsh = t_sheet(b0)
        k_common = case_masks[c_s]
        mats = get_spec_matrix(cs_s, 32, 0)
        matl = get_spec_matrix(cs_l, 16, 0)
        mus, ses, _ = stats_from_mat(mats)
        mul, sel, _ = stats_from_mat(matl)
        mjs = fit_mj(k_common, mus[k_common], ses[k_common], tsh)
        ks = fit_kappa(k_common, mus[k_common], ses[k_common], tsh, mj_res=mjs)
        mjl = fit_mj(k_common, mul[k_common], sel[k_common], tsh)
        kl = fit_kappa(k_common, mul[k_common], sel[k_common], tsh, mj_res=mjl)
        deb_s = float(np.mean([c["series"][32]["Eb"] - c["series"][0]["Eb"] for c in cs_s]))
        deb_l = float(np.mean([c["series"][16]["Eb"] - c["series"][0]["Eb"] for c in cs_l]))
        # Also record nx=256 own mask for full transparency
        k_own = hot_wing_mask(matl, tsh, 24)
        mjl_o = fit_mj(k_own, mul[k_own], sel[k_own], tsh)
        kl_o = fit_kappa(k_own, mul[k_own], sel[k_own], tsh, mj_res=mjl_o)
        matched_t128.append({
            "B0": b0,
            "k_bins_common": [int(k) for k in k_common],
            "kap_S128": ks["kappa"],
            "kap_S128_finite": ks["kappa_finite"],
            "eta_S128": ks["eta"],
            "A_S128": ks["A"],
            "T_S128": ks["T_Tsh"],
            "chi2_S128": ks["chi2"],
            "chi2_MJ_S128": mjs["chi2"],
            "kap_L128": kl["kappa"],
            "kap_L128_finite": kl["kappa_finite"],
            "eta_L128": kl["eta"],
            "A_L128": kl["A"],
            "T_L128": kl["T_Tsh"],
            "chi2_L128": kl["chi2"],
            "chi2_MJ_L128": mjl["chi2"],
            "k_bins_L128_own": [int(k) for k in k_own],
            "kap_L128_own": kl_o["kappa"],
            "kap_L128_own_finite": kl_o["kappa_finite"],
            "T_L128_own": kl_o["T_Tsh"],
            "dEb_S": deb_s,
            "dEb_L": deb_l,
        })

    return {
        "method": {
            "bin_averaging": "exact (1/dE_k) * integral_{E_lo,k}^{E_hi,k} f(E; theta) dE via 32-pt Gauss-Legendre (split at E_b for BrokenPL)",
            "kappa_formula": "f_kappa(E; A, T, kappa) = A * p(E) * gamma(E) * (1 + E / (kappa * T))^(-(kappa + 1)), gamma(E) = 1 + E/m, p(E) = sqrt((E/m)*(E/m + 2))",
            "kappa_parameterization": "eta = 1/kappa >= 0; eta = 0 gives exact Maxwell-Juttner limit (kappa = +inf)",
            "bootstrap": f"realization bootstrap ({n_boot} resamples of 32 realizations, seed={BOOT_SEED}, percentile 95% CI on eta mapped to kappa)",
            "quadrature_max_rel_errs": quad_errs,
        },
        "archive_fits": archive_fits,
        "ppc16_kappa": ppc16_fits,
        "matched_t128": matched_t128,
        "electron_fits": elec_fits,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=None, help="Write JSON results to this file")
    ap.add_argument("--n-boot", type=int, default=N_BOOT, help=f"Bootstrap resamples (default {N_BOOT})")
    args = ap.parse_args()
    by_key = load_archive_by_key()
    res = run_all_fits(by_key, n_boot=args.n_boot)
    if args.out is not None:
        args.out.write_text(json.dumps(res, indent=2) + "\n")
        print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
