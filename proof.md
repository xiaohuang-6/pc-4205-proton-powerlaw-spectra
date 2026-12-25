# Audit, Solver Fixes, Controlled Verification, and Spectral Assessment of `PC-004205`

**Problem:** `PC-004205` — *Existence and functional form of nonthermal proton power-law spectra in semirelativistic electron-proton reconnection* (`https://openrsi.foundation/openrsi-physics/commons/p/PC-004205/`).

**Claim:** **Partial result** (machine-verified deep audit of the 512-run archived PIC dataset, full identification and patching of `!wave` solver and diagnostic defects in `data/solve_fixed.cpp.gz`, 104 completed patched/controlled runs including `ppc` self-heating, Maxwell-Jüttner, `pert = 0`, `L_y = 12.8 d_i`, `L_x = 51.2 d_i`, `m_i/m_e = 100, 256`, `dx = 0.05 d_i`, and `sigma_i = 0.36–1.00` probes, explicit compliance check against upheld Challenge `#4549`, and a single unified `t = 0`-baseline power-law criterion applied to every archive and control reconnection run and all three proton populations). **Under this criterion, no candidate `>= 1.0`-decade nonthermal proton power law appears within the box sizes, mass ratios, and reconnection stages actually sampled; the lone `sigma_i = 1.00, t = 96` shoulder rests on a single late-stage realization (`31.54%` magnetic energy released) and cannot be attributed to `sigma_i` alone. Full `PC-004205` (macroscopic 2D sheet-length asymptotics at physical `m_p/m_e = 1836` and low `beta` across `m_e/m_p << sigma_i <=~ 1`) remains open.**

---

## 1. Shared Solver Lineage Disclosure

The archived solver `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is **byte-identical** to the shared `fam03` spectral-Maxwell periodic PIC solver used across sibling submissions:

- `PC-8963` (`#7317`),
- `PC-755` (`#7336`),
- `PC-4227` (`#7345`),
- `PC-3172` (`#7366`, `!wave` reconnection branch fixes), and
- `PC-4850` (`#7368`, `!wave` relativistic drift dilution and `t = 0` CIC bulk jump).

All `PC-4205` runs execute the `!wave` (`wave = false`, `guide = 0`, `tau = 1`, `beta = 0.01`, `ns = 5`, `delta = 0.65`, `ratio = 64`, `dx = 0.1`, `dt = 0.023`, `pert = 0.08`) double Harris-sheet reconnection branch with `B_0 in {0.15, 0.22, 0.30, 0.40}` (`sigma_i = B_0^2 in {0.0225, 0.0484, 0.0900, 0.1600}`), `nx in {128, 256}` (`L_x in {12.8, 25.6} d_i`), `ny = 64` (`L_y = 6.4 d_i`), `nz = 1`, and `t_end = min(210, L_x / B_0)`. Unlike `PC-755` and `PC-4227` (`wave = true`), the `wave = true` `J = curl(delta B)` / `div E = 0` `E_y`-stripping initialization bug does **not** activate here. Instead, the `!wave` branch carries its own severe initialization, geometry, sampling, and diagnostic bugs documented and fixed below.

---

## 2. Executive Summary of Findings

1. **Complete archive integrity verified (`512/512`):** 4 shards (`results_0..3.json.gz`), `512/512` complete, `failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`, `max_gauss = 3.471141e-18`, `max_divB = 2.109175e-17`, `max_etot_resid = 1.820e-10`, `max_random_resid = 1.000e-10`, `max_dP = 3.346e-05`, `max_eb0_analytic_err = 4.888e-11` (exact discrete Parseval FFT match including the unintended `e = 1.15` and `pert*(k_y/k_x)` factors), and `t = 0` proton spectrum density sum in `[3.305364, 3.306720]` vs analytic `3.306043`.
2. **No nonthermal proton power law in the `PC-4205` archive (`8/8` cases):**
   - Naive single-Maxwellian fits fail massively (`chi^2/dof = 296/5` to `3,155/6`) **solely** because even `t = 0` is a multi-temperature Harris superposition boosted by the current-sheet drift (`|v_z| <= 0.0513 c`). An exact drift-boosted Harris superposition reproduces **`t = 0` across all 8 cases with `chi^2 = 3.5/7` to `11.4/8`** (omitting the `v_z` drift inflates `t = 0` `chi^2` to `28,406–70,451`!).
   - Fitting a relativistic kappa distribution on the hot wing (`E >= 2 T_sh`, `SE/mu < 0.25`, `>= 24/32` nonzero realizations at `ppc = 32`) shows that **effective `kappa` increases from `t = 0` to `t_f` in 8/8 cases** — from `38.9–48.4` (`t = 0`) to `53.5–103.2` (`nx = 128`) and `48.2–194.4` (`nx = 256`), becoming **more thermal**, not more power-law-like!
   - Across all 8 cases, a two-temperature Maxwell-Jüttner (`MJ2`) strongly outperforms single `MJ` (`Delta AIC = 291–3,142`), `Kappa` (`Delta AIC = 48–804`), and `PurePL` (`chi^2 = 1.90e5–9.72e5`). Under the **single unified `t = 0`-baseline power-law criterion** `L_enh` defined in Sec. 5.3 (`f(t_f) >= 10^{-5} max f(t_f)`, `f(t_f) > f(t = 0)`, `p_loc >= 0.5`, `Delta p_loc <= 1.0`, contiguous bins), every archive case (`8/8` at both `ppc = 16` and `ppc = 32`, full box) yields **`L_enh = 0.250` decades** (well below the `1.0`-decade threshold; un-gated `L_raw` gives `0.375` decades identically at `t = 0` and `t_f`). Tail curvature `d p_loc / d log10 E` is strongly positive (`+3.3` to `+21.3` per decade), and the far wing (`E / T_sh = 12.2–17.2`) sits **below** a uniformly heated boosted Harris baseline (`tf/HH = 0.767–0.966`).
   - Proton energies never approach `E = m_p c^2` in the archive: well-sampled bins stop at `E/sigma_i = 0.541–0.754` (`E <= 0.115 m_p c^2` at `B_0 = 0.40`).
   - In the **apparent** electron spectrum, doubling `ppc` from `16` to `32` drops the highest well-sampled bin by **`f_32/f_16 = 0.345–0.703`** across all 8 cases, proving the apparent `kappa = 18.1–58.5` electron wing is heavily contaminated by `O(1/ppc)` PIC noise heating.
3. **Six major `!wave` defects identified and quantified (and patched in `data/solve_fixed.cpp.gz`):**
   - **Defect A — Overlapping Harris sheets (`L_y = 6.4 d_i`):** Nominal `beta = 0.01`, `n_up = 1`, `sigma_i = B_0^2` are **never attained anywhere in the box**. At the lobe midplane `y = 0`, `a_mid = sech^2(1/(k_y delta)) = 0.1599`, giving `B_x(0) = 0.9166 B_0`, `n_mid = 1.800`, `T_mid = 9.442 T_nom`, **total plasma beta `beta_tot,mid = 0.2023` (`20.23x` nominal `0.01`!)**, and **`sigma_i,eff,mid = 0.4668 B_0^2` (`0.0105–0.0747`, less than half of nominal)**. `97.88%` of initial thermal energy resides in the Harris sheets.
   - **Defect B — `L_x`-dependent seed blowup (`pert*(k_y/k_x)`), accidental 2D `e = 1.15`, and missing `J_{z,pert}`:** Legacy line 62 sets `e = 1 + 0.15 cos(0) = 1.15` for `nz = 1`, and line 63 scales `B_{x,pert} = B_0 pert e (k_y/k_x)`, inflating `B_{x,pert}/B_0` to **`0.184` (`nx = 128`) and `0.368` (`nx = 256`)** — injecting `20.7%–34.8%` of total `|dEb|` as perturbation magnetic energy! Fixing `e = 1`, constant `B_{x,pert} = 0.08 B_0` (`pert_mode = 1`), and `J_{z,pert} = (curl B_pert)_z` (`fix_jpert = 1`) collapses the apparent `2.37x` `L_x` jump in `|dEb|` (`-0.00410 -> -0.00971` at `B_0 = 0.40`) down to **`1.09x` (`-0.00166 -> -0.00181`)** and exposes that true `dEtot/|dEb|` in `c = 0` (`B_0 = 0.15, ppc = 32`) is **`114.9%–119.0%`** (and **`225%–436%`** in `c = 4`!) rather than `27%–36%`.
   - **Defect C — Non-Jüttner Gaussian-in-`u` electron pressure deficit & relativistic drift dilution:** At the sheet center (`m_i/m_e = 64`), `Theta_e = T_sh / m_e` reaches `0.0606–0.4309`, creating a **`-11.75%` to `-40.02%` electron pressure deficit** relative to Maxwell-Jüttner. Replacing Gaussian-in-`u` with exact Maxwell-Jüttner (`mj_init = 1`) in `c = 3, 7` (`e1pm1j1`) **cuts `|dEb|` by `2.1x–2.2x`** (`-0.00166 -> -0.00076`, `-0.00181 -> -0.00088`) and **`dEke` by `6x–10x`** (`+0.00042 -> +0.000045`), and at `m_i/m_e = 256` (`Theta_e = 1.724`) cuts `|dEb|` by `3.0x` (`-0.00215 -> -0.00071`). Separately, boosting an isotropic thermal draw without the Lorentz-invariant Jacobian weight `1 + v_d u_{th,z}/gamma_{th}` dilutes electron `<v_z>/v_drift` to `0.8388–0.9526` (`m_i/m_e = 64`, net `J_z` deficit `-2.42%` to `-8.38%`) and `0.7503–0.8784` (`m_i/m_e = 256`, `-6.12%` to `-12.81%`).
   - **Defect D — `O(1/ppc)` self-heating, thermal field emission, and opposite-pair `t = 0` CIC jump:** In the archive, `dEtot(16)/dEtot(32) = 1.984–2.044` and `dEe(16)/dEe(32) = 1.853–2.022` (`dEtot(32)/|dEb| = 36.05%` at `c = 0`, `26.85%` at `c = 4`, `dx/lambda_{De,nom} = 5.00–13.33`, `dx/lambda_{De,mid} = 2.18–5.82`). Subtracting `dEtot` from `dEke` collapses the apparent low-`B_0` rise in `f_e = dEke/(dEki+dEke)` (`0.242 -> 0.470`) onto a nearly flat **`0.236–0.283`** matching Werner et al. (2018)'s semirelativistic `f_e ≈ 0.25`. Uniform thermal controls (`64 x 32`, `ppc = 16, 32, 64, 128`) and fixed-perturbation `c = 0, 3, 7` scans (`ppc = 32, 64, 128`) confirm exact `1/ppc` scaling down to `ppc = 128`, with `dEtot` flowing preferentially into electrons (`23x–35x` `dEki` at `B_0 = 0.15, T_up`). The `t = 0 -> idx = 1` jump in `bulk_i` matches the 2D CIC opposite-pair noise-cancellation law `(2/3)<n T_s>/ppc` (`16 - 32` ratios `0.806–0.946`).
   - **Defect E — Legacy diagnostics & CRN seeding:** `flux_range` misses secondary `m = 2` plasmoids (`By_m[1]` reaches **`0.032–0.062 B_0`** in legacy runs while `flux_range` moves only `4–5%`); `Ez_sheet_mean` cancels X- and O-points (often wrong sign and `> 20x` below `Ez_rms`/`Ez_max`); single-cell `jet_max` carries strong `O(1/sqrt(ppc))` shot noise (`z = -14.9` to `-19.6` for `32 - 16`, `1.6x–1.8x` above `jet_sm_max`); staggered `JdotE_i` underestimates `dEki` by up to `7x` (`c = 0, ppc = 16`); `rng(4205*987654 + rep)` omits `case`, inducing CRN correlation across all 8 cases and propagating a single `~1.9 sigma` `even-rep` (`ppc = 16`) `t = 0` tail deficit into `ti_0(32)/ti_0(16) = 2.34–4.13x`. In `data/solve_fixed.cpp.gz`, the exact midpoint Boris work identity holds to **`max_work_err <= 1.04e-20`** across all `104/104` runs (with pre-rotation `v_-` bias `<= 6.27e-08` at `guide = 0`).
   - **Defect F — Challenge `#4549` sampling protocol:** The archived spectrum is a simultaneous initial-upstream-frame **full-box** census — avoiding the crossing-flux `v(E)` bias (`Delta p = -1/[(x+1)(x+2)]`), **but** failing the post-`#4549` requirement to isolate the downstream region and exclude initially sheet-supporting protons (as in Ball et al. 2018, Secs. III.1–2). Our patched solver adds simultaneous `spec_ds` (`|y - y_s| < 0.8 d_i`), `spec_orig_up` (`a_init <= 0.25`), and stationary planar crossing `cross_ds_ion`, numerically confirming #4549's kinematic weighting: across `E in [2.05e-4, 4.87e-2]` (`2.38` decades), `raw(j/n_ds)` spans **`12.665x`**, collapsing to **`1.317x`** after dividing by `v(E)` (with time-matched average census).
4. **High-`sigma_i`, extended-`L_x`, and higher-`m_i/m_e` controls (`104/104` complete; `88` reconnection + `16` uniform thermal):**
   - At `B_0 = 0.40`: `m_i/m_e = 64 -> 100 -> 256`, `dx = 0.05 d_i` (resolving `d_e = 0.0625 d_i`), `L_y = 12.8 d_i` (`beta_tot,mid = 0.0177`, `sigma_i,eff = 0.956 B_0^2`), `L_x = 51.2 d_i`, and `t = 128` all remain strictly steepening within the limited stages sampled (`<= 9.45%` of `E_b(0)` released across all `68` `pert_mode = 1` runs at `B_0 <= 0.40`; `60/68` end before `1.0 t_A`, and `L_x = 51.2 d_i, L_y = 12.8 d_i` ends at `0.580 t_A`, below Ball et al. 2018's `~0.8 t_A` proton-tail onset), with `E_max / sigma_i = 0.541–0.722` and `0/88` runs reaching `L_enh >= 1.0` decade in any population (`spectrum`, `spec_ds`, `spec_orig_up`). Opening the lobe to `L_y = 12.8 d_i` with `mj_init = 1` doubles `|dEb|` (`-0.00088 -> -0.00169` to `-0.00171`) and raises `f_e` from `0.11–0.14` to `0.282`.
   - Extending to **`sigma_i = 0.36, 0.64, 1.00`** (`B_0 = 0.60, 0.80, 1.00`, `256 x 128`, `mj_init = 1`, `dEtot/|dEb| <= 0.63%`): **we do not claim a `sigma_i`-driven transition to a spectral shoulder.** The `sigma_i = 0.36, t = 64` runs release `4.50–4.67%` of `E_b(0)`, the `sigma_i = 0.64, t = 64` runs release `7.66–8.89%`, and **all three `sigma_i = 1.00, t = 48` runs** (two `m_i/m_e = 64`, one `m_i/m_e = 100`, releasing `6.60–7.38%`) likewise remain smoothly steepening with **no shoulder** (`L_enh <= 0.250` dec in `spec_orig_up`). Only the **single realization** at **`sigma_i = 1.00, t = 96`** (`rep = 1, m_i/m_e = 64, dEtot/|dEb| = 0.02%, dEb = -0.12419, f_e = 0.385, dPsi = [0.880, 1.020]`) releases `31.54%` of `E_b(0)`: protons reach `E_max = 1.155 m_p c^2` (electrons `55.4 m_e c^2`), `spec_orig_up` jumps `236.4x` at `E = 0.365 m_p c^2`, and a hard shoulder emerges between `t = 48` and `t = 72–96` (`p_oup = 1.13–1.24` over `0.015–0.087 m_p c^2`, `1.13–1.19` over `0.021–0.087 m_p c^2`, before steepening `1.42 -> 6.05` over `0.087–0.866 m_p c^2`). Under the unified `t = 0`-baseline criterion, `L_enh = 0.625` dec (`0.0365–0.1540 m_p c^2`, `p_loc = 1.13–1.98`, `L_enh2 = 0.375` dec, `L_exc = 0.250` dec) — still `< 1.0` decade (whereas the flawed un-gated `L_raw` rule gave `1.375` dec over `0.0049–0.1155 m_p c^2` by including the depleted `t = 0` thermal wing `f/f_0 = 0.73–0.87`). The present data point to **reconnection stage (released magnetic-energy fraction) rather than `sigma_i`**.

---

## 3. Archive Integrity, Geometry, and Initial-State Diagnostics

### 3.1 Shard & Conservation Invariants

Verified independently by pure-stdlib `verify.py` (`data/manifest.json`: `11,953,295` bytes gz / `36,784,452` bytes raw, 8 `.gz` files):

| Check | Result |
|---|---:|
| Completed / total archive cases | `512 / 512` (`failed = 0`) |
| Snapshots checked (`33` per run) | `16,896` (`nonfinite = 0`) |
| `max |gauss|` | `3.471141e-18` |
| `max |div B|` | `2.109175e-17` |
| `max |Etot - (Eb + Ee + Ek_i + Ek_e)|` | `1.820000e-10` |
| `max |random - (kinetic - bulk)|` | `1.000000e-10` |
| `max |P(t) - P(0)|` | `3.345884e-05` |
| `max |Eb(0) - Eb_analytic(e=1.15)|` | `4.888080e-11` |
| `t = 0` proton spectrum sum vs analytic | `[3.305364, 3.306720]` vs `3.306043` |

### 3.2 Sheet Overlap Geometry (`L_y = 6.4 d_i` Archive vs `L_y = 12.8 d_i` Control)

With `delta = 0.65 d_i`, `ns = 5`, `beta_tot,nom = 0.01`, `tau = 1`, `k_y = 2 pi / L_y`:

| Quantity at lobe midplane `y = 0` | Archive `L_y = 6.4 d_i` (`ny = 64`) | Control `L_y = 12.8 d_i` (`ny = 128`) |
|---|---:|---:|
| `a_mid = sech^2(1/(k_y delta))` | `0.159922` | `0.007553` |
| `B_x(0) / B_0` | `0.916557` | `0.996216` |
| `n_mid / n_0` | `1.799612` | `1.037767` |
| `T_mid / T_nom` | `9.442x` | `1.691x` |
| Total `beta_tot,eff(0) = 4 n T_i / B_x^2` | **`0.202270` (`20.23x` nominal)** | `0.017687` (`1.77x` nominal) |
| Species `beta_i,eff(0) = beta_e,eff(0)` | `0.101135` | `0.008844` |
| `sigma_i,eff(0) / B_0^2` | **`0.466810`** (`0.0105–0.0747`) | `0.956329` |
| Fraction of initial thermal energy in sheets | `97.88%` | — |

### 3.3 Relativistic Electron Pressure Deficit & Drift Dilution (`m_i/m_e = 64, 256`)

Because `solve.cpp` draws Gaussian proper velocity `u_th ~ N(0, (T/m) I_3)` and boosts `u_z = (u_{th,z} + v_d gamma_{th})/sqrt(1-v_d^2)` without the Lorentz-invariant Jacobian weight `w_fac = 1 + v_d u_{th,z}/gamma_{th}`:

| `m_i/m_e` | `B_0` | `Theta_e` (sheet ctr) | `P_gauss / (n T)` | Pressure deficit | `<v_z>/v_d` (e) | `J_z,init / J_z,Amp` |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 0.15 | 0.0606 | 0.8825 | `-11.75%` | 0.9526 | 0.9758 (`-2.42%`) |
| 64 | 0.22 | 0.1304 | 0.7942 | `-20.58%` | 0.9168 | 0.9574 (`-4.26%`) |
| 64 | 0.30 | 0.2424 | 0.6996 | `-30.04%` | 0.8785 | 0.9374 (`-6.26%`) |
| 64 | 0.40 | 0.4309 | 0.5998 | **`-40.02%`** | **0.8388** | **0.9162 (`-8.38%`)** |
| 256 | 0.40 | 1.7237 | — | — | **0.7503** | **0.8719 (`-12.81%`)** |

Analytic identity: multiplying each particle weight by `1 + v_d u_{th,z}/gamma_{th}` yields `<v_z> = v_d` identically for every `v_d < 1` and every symmetric `f_0(u_th)`.

---

## 4. Archive Ensemble Results (`ppc = 16` vs `32`, `32` Realizations Each)

| `c` | `B_0` | `nx` | `t_f` | `dx/l_De` (nom/mid) | `B_x,pert/B_0` | `Eb_pert/|dEb|` | `dEb(32)` | `dEtot(32)` (`% |dEb|`) | `dEt16/32` | `f_e,raw32` | `f_e,sub32` | `jet16 / jet32` (`z`) | `ti0(32/16)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.15 | 128 | 85.33 | 13.33 / 5.82 | 0.184 | 27.8% | `-0.000429` | `+0.000155` (`36.05%`) | 2.0036 | 0.470 | 0.258 | `0.0294 / 0.0238` (`-16.5`) | 2.34x |
| 1 | 0.22 | 128 | 58.19 | 9.09 / 3.97 | 0.184 | 24.9% | `-0.001030` | `+0.000084` (`8.14%`) | 2.0037 | 0.340 | 0.283 | `0.0437 / 0.0352` (`-18.2`) | 2.49x |
| 2 | 0.30 | 128 | 42.66 | 6.67 / 2.91 | 0.184 | 22.5% | `-0.002114` | `+0.000051` (`2.41%`) | 2.0359 | 0.293 | 0.275 | `0.0604 / 0.0486` (`-19.1`) | 3.27x |
| 3 | 0.40 | 128 | 31.99 | 5.00 / 2.18 | 0.184 | 20.7% | `-0.004081` | `+0.000036` (`0.88%`) | 2.0436 | 0.265 | 0.258 | `0.0789 / 0.0656` (`-19.6`) | 3.29x |
| 4 | 0.15 | 256 | 170.66 | 13.33 / 5.82 | 0.368 | 34.8% | `-0.001163` | `+0.000312` (`26.85%`) | 1.9839 | 0.426 | 0.264 | `0.0396 / 0.0343` (`-15.9`) | 2.87x |
| 5 | 0.22 | 256 | 116.36 | 9.09 / 3.97 | 0.368 | 32.6% | `-0.002669` | `+0.000173` (`6.49%`) | 2.0329 | 0.311 | 0.265 | `0.0593 / 0.0510` (`-15.0`) | 3.09x |
| 6 | 0.30 | 256 | 85.33 | 6.67 / 2.91 | 0.368 | 31.1% | `-0.005212` | `+0.000109` (`2.08%`) | 2.0294 | 0.268 | 0.252 | `0.0802 / 0.0698` (`-14.9`) | 3.85x |
| 7 | 0.40 | 256 | 64.01 | 5.00 / 2.18 | 0.368 | 29.6% | `-0.009718` | `+0.000080` (`0.82%`) | 2.0219 | 0.242 | 0.236 | `0.1063 / 0.0931` (`-15.6`) | 4.13x |

Notes:
- **Opposite-pair `t = 0` bulk noise-cancellation jump:** In 2D CIC, separating opposite-twin pairs adds `(2/3)<n T_s>/ppc` to `bulk_s`. The observed `16 - 32` jump in `dBulk_i(0 -> idx=1)` matches this formula at `0.829, 0.806, 0.946, 0.915` across `c = 0, 3, 4, 7`.
- **CRN `ti_0(32/16)` anomaly explained:** Because `rng(4205*987654 + rep)` omits `case`, `c = 5, 6, 7` share identical nonzero `rep` sets at `k_max` (`ppc = 16: {3, 22, 27}`; `ppc = 32: 11` shared reps). Direct `g++` replay across `rep = 0..63`, `1000..1063`, and `2000..2063` yielded `k_48` counts `3, 14, 7` (`ppc = 16`, expected `12.4`/block) and `22, 20, 18` (`ppc = 32`, expected `24.8`/block), confirming a `~1.9 sigma` `even-rep` Poisson deficit amplified across all 8 cases by unsalted CRN seeding.
- **Legacy `JdotE_i` bias:** At `c = 0, ppc = 16`, integrated `JdotE_i = +0.000043` vs `dEki = +0.000299` (`7.0x` underestimate); at `c = 0, ppc = 32`, `+0.000134` vs `+0.000288` (`2.1x`).

---

## 5. Proton and Electron Spectral Model Selection

### 5.1 Proton High-Energy Wing (`ppc = 32`, `E >= 2 T_sh`, `SE/mu < 0.25`, `>= 24/32` nonzero)

| `c` | `B_0` | `nx` | `t=0` Harris `chi^2/n` (boosted / unboosted) | `kappa` (`t=0 -> t_f`, 95% BS CI) | `MJ` `AIC` | `Kappa` `AIC` | `PLcut` `AIC` | `MJ2` `AIC` (`T_2/T_sh` 95% CI) | `PurePL` `chi^2` | `tail/HH` | `L_enh` (dec) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.15 | 128 | `7.7/8` / `36,083` | `40.2 -> 53.5` `[48.6, 60.1]` | 864.8 | 119.0 | 13.8 | **12.5** (`1.125 [1.118, 1.137]`) | `3.22e5` | 0.879 | 0.250 |
| 1 | 0.22 | 128 | `3.5/7` / `28,406` | `43.6 -> 69.0` `[60.9, 78.9]` | 423.7 | 58.5 | 10.7 | **10.8** (`1.123 [1.113, 1.136]`) | `1.90e5` | 0.805 | 0.250 |
| 2 | 0.30 | 128 | `4.8/7` / `32,565` | `44.6 -> 74.8` `[66.2, 86.5]` | 437.1 | 89.4 | 17.5 | **8.9** (`1.114 [1.107, 1.121]`) | `2.34e5` | 0.773 | 0.250 |
| 3 | 0.40 | 128 | `4.8/7` / `33,145` | `48.4 -> 103.2` `[91.9, 123.1]` | 299.6 | 83.7 | 23.8 | **9.0** (`1.104 [1.100, 1.110]`) | `2.57e5` | 0.767 | 0.250 |
| 4 | 0.15 | 256 | `11.4/8` / `68,210` | `38.9 -> 48.2` `[43.6, 55.4]` | 3158.7 | 821.4 | 150.3 | **17.1** (`1.271 [1.266, 1.275]`) | `8.26e5` | 0.966 | 0.250 |
| 5 | 0.22 | 256 | `5.1/8` / `55,861` | `42.6 -> 76.7` `[68.9, 88.8]` | 1163.1 | 374.9 | 111.2 | **12.7** (`1.270 [1.266, 1.275]`) | `7.59e5` | 0.914 | 0.250 |
| 6 | 0.30 | 256 | `5.7/8` / `69,789` | `43.6 -> 99.2` `[86.9, 119.8]` | 768.2 | 330.6 | 123.5 | **12.0** (`1.268 [1.265, 1.271]`) | `8.10e5` | 0.824 | 0.250 |
| 7 | 0.40 | 256 | `7.2/8` / `70,451` | `47.2 -> 194.4` `[149.9, 314.0]` | 444.6 | 323.2 | 180.8 | **31.7** (`1.264 [1.261, 1.266]`) | `9.72e5` | 0.776 | 0.250 |

*(Column `L_enh` uses the single unified `t = 0`-baseline criterion defined in Sec. 5.3; for reference, un-gated `L_raw(t = 0) = L_raw(t_f) = 0.375` dec in all `8/8` cases at both `ppc = 16` and `ppc = 32`.)*

Key takeaways:
- `PLcut` always gives **negative** `p = -0.18` to `-0.39` (just the 3D thermal phase-space rise `p gamma ~ sqrt(E)`), and `BrokenPL` fails with `chi^2 = 18,795–32,145`.
- `T_2 / T_sh` is virtually independent of `sigma_i` (`1.104–1.125` at `nx = 128`, `1.264–1.271` at `nx = 256`).
- At **matched time `t B_0 = 12.8`**, `nx = 256` (`idx = 16`) is even **more thermal** than `nx = 128` (`idx = 32`): `kappa = 64.0, 84.1, 91.6, 171.6` vs `53.5, 69.0, 74.8, 103.2`.
- In `c = 4..7`, `kappa` peaks at `t B_0 = 12.8–19.2` (`64.0, 93.9, 120.1, 328.8`) before dipping slightly at `t B_0 = 25.6` (`48.2, 76.7, 99.2, 194.4`), remaining strictly above `t = 0` (`38.9–47.2`).
- `ppc = 16` proton `kappa` matches `ppc = 32` qualitatively (`50.2, 66.1, 68.4, 92.2, 49.1, 90.1, 101.7, 225.8`).
- In the archive, `E > 0.5 sigma_i` contains only `1.02e-4–5.22e-4` of protons and `8.81e-4–3.96e-3` of kinetic energy (`c = 0, 3, 4, 7`), with local slope already plunging at `p_loc = 8–14`.

### 5.2 Electron `O(1/ppc)` Tail Artifact

For electrons (`m_e = 1/64`, `sigma_e,sim = 1.44–10.24`), doubling `ppc = 16 -> 32` slashes the highest well-sampled bin in every case: `f_32/f_16 = 0.703 (c=0), 0.619 (1), 0.481 (2), 0.519 (3), 0.559 (4), 0.538 (5), 0.345 (6), 0.457 (7)`, while the Gaussian-in-`u` deficit leaves `c = 3, 7` electrons sub-Maxwellian relative to `T_sh` (`MJ T/T_sh = 0.538, 0.630`).

### 5.3 Unified Power-Law Criterion (Including `t = 0` Baseline) Across All Runs and Populations

The un-gated local-slope rule used in the initial draft (`|Delta p_loc| <= 1.0`, `p_loc >= 0.5` on `f >= 10^{-5} max f`, denoted `L_raw`) fails to separate a reconnection-accelerated power law from the initial thermal mixture:

- On all `24/88` `L_y = 12.8 d_i` control reconnection runs, the bimodal cold-upstream plus hot-sheet **`t = 0` full-box spectrum** already produces `L_raw(t = 0) = 1.000` decade (`p_loc = 0.50–1.61`), and `L_raw(t_f) = 1.125–1.250` decades.
- On `sigma_i = 1.00, t = 96` (`spec_orig_up`), `L_raw(t_f) = 1.375` decades (`k = 37..48`, `E = 0.0049–0.1155 m_p c^2`, `p_loc = 0.56–1.42`) solely because the lower half (`k = 37..43`, `0.0049–0.0274 m_p c^2`) is the **depleted** `t = 0` thermal wing (`f(t_f)/f(t = 0) = 0.73–0.87 < 1`).

To apply **one consistent criterion throughout**, define `f(E_k; t) = N_k(t) / Delta E_k` (`8` bins/decade, `Delta log10 E = 0.125`) and `p_loc(k; t) = -log10[f(E_{k+1}; t) / f(E_k; t)] / 0.125`. Let **`L_enh`** be the length (in decades, `0.125 * (b - a)`) of the longest contiguous interval `[E_a, E_b]` such that: (1) `f(E_k; t_f) >= 10^{-5} max_j f(E_j; t_f)` for all `k in [a, b]`; (2) **`f(E_k; t_f) > f(E_k; t = 0)`** for all `k in [a, b]` (baseline gate excluding unheated/depleted `t = 0` wings and the initial thermal mixture bridge); (3) `p_loc(k; t_f) >= 0.5` for all `k in [a, b-1]`; and (4) `max p_loc - min p_loc <= 1.0` across `[a, b-1]`. A spectrum qualifies as a candidate nonthermal power law iff **`L_enh >= 1.0` decade**. In `verify.py`, a synthetic positive control (`f_0` exponential plus `E^{-2}` tail above `t = 0`) passes with `L_enh >= 1.5` decades, proving the rule is non-vacuous. Companion sensitivity checks (`L_enh2` requiring `f(t_f) >= 2 f(t = 0)`, `L_exc` applying rules 1/3/4 directly to `max(0, f(t_f) - f(t = 0)) >= 10^{-5} max f(t_f)`, and `L_enh(Delta p <= 0.5)`) are evaluated identically and stored per run and per population in `summary.json`:

| Dataset & Population | `n` | `L_raw(t=0)` (`n>=1`) | `L_raw(t_f)` (`n>=1`) | **`L_enh` (`n>=1`)** | `L_enh2` (`n>=1`) | `L_exc` (`n>=1`) | `L_enh(dp<=0.5)` (`n>=1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Archive `c=0..7`, `ppc=16,32`, `spectrum` | 16 | `0.375` (`0`) | `0.375` (`0`) | **`0.250` (`0`)** | `0.000–0.125` (`0`) | `0.125` (`0`) | `0.125–0.250` (`0`) |
| Controls recon, `spectrum` (full box) | 88 | `0.375–1.000` (`24`) | `0.375–1.250` (`24`) | **`0.250–0.375` (`0`)** | `0.000–0.250` (`0`) | `0.125–0.375` (`0`) | `0.125–0.250` (`0`) |
| Controls recon, `spec_ds` (downstream) | 88 | `0.250–0.375` (`0`) | `0.250–0.500` (`0`) | **`0.125–0.375` (`0`)** | `0.000–0.250` (`0`) | `0.125–0.375` (`0`) | `0.125–0.250` (`0`) |
| Controls recon, `spec_orig_up` (non-sheet) | 88 | `0.250–0.750` (`0`) | `0.250–1.375` (`1`) | **`0.125–0.625` (`0`)** | `0.000–0.375` (`0`) | `0.125–0.500` (`0`) | `0.125–0.500` (`0`) |

Key results across all `16` archive `(case, ppc)` spectra and all `88 x 3 = 264` control reconnection population spectra:

- **`0/16` archive and `0/264` control population spectra** meet `L_enh >= 1.0` decade (or `L_enh2`, `L_exc`, or `L_enh(dp <= 0.5) >= 1.0` decade).
- The maximum `L_enh` anywhere in the entire archive or control suite is **`0.625` decades** — attained uniquely by `sigma_i = 1.00, t = 96` (`spec_orig_up`, `k = 44..49`, `E = 0.0365–0.1540 m_p c^2`, `p_loc = 1.13–1.98`, `f(t_f)/f(t = 0) = 1.01–10.00`). Under `L_enh2`, that run gives `0.375` dec (`0.0866–0.2054 m_p c^2`, `p_loc = 1.42–2.35`); under `L_exc`, `0.250` dec (`0.0866–0.1540 m_p c^2`, `p_loc = 0.64–1.54`).
- The secondary `L_enh = 0.500`-decade values in `spec_orig_up` at `B_0 = 0.40, 0.60` (`idx = 56, 59, 60, 67, 80, 81`) sit just above the cold upstream thermal peak (`E = 0.0009–0.0027` or `0.0021–0.0065 m_p c^2`) with `f(t_f)/f(t = 0) = 1.00–1.04x`, and drop to `<= 0.125–0.250` decades under `L_enh2` and `L_exc`.
- The lone `L_exc = 0.500`-decade entry in `spec_orig_up` (`idx = 51`, `B_0 = 0.40, 128 x 128, t = 64`) likewise sits at `E = 0.0005–0.0015 m_p c^2` (thermal heating near `T_up`).

*(Note: `verify.py` also enforces strict bin-index contiguity on both the `E >= 2 T_sh` summary-slope check and `compute_plateau`.)*

---

## 6. Patched Solver Verification & 104-Run Control Suite (`data/solve_fixed.cpp.gz`, `data/controls.json.gz`)

`data/solve_fixed.cpp.gz` (`sha256 = 4acc9c386da312da3aa7c02324c03504040efe5c2616f355c3dd0a98579fb36e`) implements: (1) `fix_e = 1` (`e = 1.0` in 2D), (2) `pert_mode = 1` (fixed `B_{x,pert} = pert B_0`), (3) `fix_jpert = 1` (`J_{z,pert} = (curl B_pert)_z`), (4) `salt_case = 1`, (5) `mj_init = 1` (exact Sobol/Canfield gamma-mixture Maxwell-Jüttner rejection sampler), (6) exact midpoint Boris work identity (`max_work_err <= 1.04e-20`, `max |work_epar_pre - work_epar| <= 6.27e-08` at `guide = 0`), (7) filtered `Eb_filt, Ee_filt`, (8) both-sheet `dPsi`, `By_m[1..4]`, `Ez_X`, `Ez_O`, `Ez_max`, `Ez_rms`, and smoothed/quantile `jet_sm_max`, `jet_p95`, and (9) Challenge `#4549`-compliant `spec_ds`, `spec_orig_up`, and `cross_ds_ion`.

All **`104 / 104`** runs completed in a single 128-core CPU batch run (`22:37`, `failed = 0`, `max_work_err = 1.042410e-20`, `max_gauss = 3.576224e-18`, `max_divB = 1.265606e-16`):

- **Exact archive parity (`e0, pm0, j0, salt0, rep=1`):** `|Eb0 - aEb0| = 0.00e+00`, `|dEb - adEb| = 1.22e-6` to `2.34e-6` across `c = 0, 3, 4, 7`.
- **Uniform thermal `1/ppc` controls (`64 x 32`, `ppc = 16..128`):** `dEtot * ppc` is invariant to within `1.22x` across `8x` in `ppc` (`B_0 = 0.15, T_up`: `1.51e-4, 1.85e-4, 1.81e-4, 1.55e-4`), with `dEke / dEki = 23x–35x` at `B_0 = 0.15, T_up`, directly confirming that `dEtot` heats electrons. At `B_0 = 0.40, T_mid`, spontaneous thermal field emission raises `dEe = +4.16e-5 -> +5.29e-6` while draining `dEke = -5.49e-5 -> -8.00e-6`.
- **Ablation of `!wave` bugs (`c = 0, 3, 4, 7`, `ppc = 32`):**
  - `c = 0`: `e0pm0j0` (`dEb = -0.00043`, `dEt/|dEb| = 36.5%`, `By2 = 0.033–0.036`) -> `e1pm1j1` (`-0.00014`, **`114.9–119.0%`**, `By2 = 0.006–0.008`) -> `ppc = 64` (`58.9–60.3%`) -> `ppc = 128` (`28.8%`).
  - `c = 3`: `e0pm0j0` (`-0.00410`, `By2 = 0.042`) -> `e1pm1j1` (`-0.00166`, `By2 = 0.008–0.011`) -> `e1pm1j1, mj1` (`-0.00076`, `dEke = +0.000045`, `f_e = 0.07–0.08`). `ppc = 32 -> 64 -> 128` gives `dEtot/|dEb| = 2.06% -> 0.95% -> 0.49%` (`dEt*ppc = 0.93–1.11e-3`).
  - `c = 7`: `e0pm0j0` (`-0.00971`, `By2 = 0.061`) -> `e1pm1j1` (`-0.00181`, `By2 = 0.005`) -> `e1pm1j1, mj1` (`-0.00088`, `dEke = +0.000085`, `f_e = 0.11–0.14`) -> **`ny = 128, mj1`** (`-0.00169`, `f_e = 0.282`).
  - **`pert = 0` (`mj = 0`, `c = 3`):** `dEb = -0.00069` at `t = 32` (`-0.00097` at `t = 96`), isolating the 1D non-Jüttner sheet-collapse energy!
- **Higher mass ratio (`m_i/m_e = 100, 256`) & `dx = 0.05 d_i` (`d_e = 0.0625 d_i` resolved):** At `c = 3, e1pm1j1, mj0`, `dEb = -0.00179` (`m=100`), `-0.00212` (`m=256, dx=0.1`), `-0.00215` (`m=256, dx=0.05, ny=128`), with `E_max/sigma_i = 0.541` throughout and `mj1` at `m=256` collapsing `dEb` to `-0.00071`.
- **Challenge `#4549` numeric verification (`c = 7, 256 x 128, ppc = 32, mj = 0`):** Over `E in [2.05e-4, 4.87e-2]` (`20` bins), `raw(j/n_ds)` spans **`12.665x`**, while dividing by `v(E)` (against time-matched average `spec_ds`) collapses the span to **`1.317x`**, empirically confirming the `v(E)/4` crossing-flux weighting (residual `1.32x` reflects exhaust-jet anisotropy `<|cos theta|>`).
- **Extended `L_x = 51.2 d_i` & high-`sigma_i` probes (`L_y = 12.8 d_i, mj_init = 1, e1pm1j1`):**
  - `B_0 = 0.40, 512 x 128, t = 80` (`0.580 t_A`, `1.54%` released): `dEb = -0.00097`, `E_max/sigma_i = 0.722`, purely steepening (`p_ds: 0.04 -> 9.46`, `p_oup: 0.09 -> 8.07` from peak to `10^{-5} f_max`; `L_enh = 0.375 / 0.375 / 0.500` for `spectrum / spec_ds / spec_orig_up`).
  - **Stage-matched comparison of all 8 high-`sigma_i` runs (`256 x 128, dx = 0.1, ppc = 16, mj_init = 1`, `t_A = L_x / v_A` with `v_A / c = sqrt(sigma_i / (1 + sigma_i))`):**

| `sigma_i` (`B_0`) | `rep` | `m_i/m_e` | `t` | `t / t_A` | `|dEb|/E_b(0)` | `dEtot/|dEb|` | `f_e` | `dPsi` | `E_max` (`spec_ds` / `oup`) | `oup max(t_f/t_0)` | `oup L_raw` / `L_enh` | Shoulder? |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.36 (0.60) | 1 | 64 | 64 | 1.286 | `4.50%` | `0.63%` | 0.290 | `[0.102, 0.072]` | `0.205 / 0.115` | `4.3x @ 0.115` | `0.625 / 0.500*` | No |
| 0.36 (0.60) | 2 | 64 | 64 | 1.286 | `4.67%` | `0.62%` | 0.298 | `[0.083, 0.086]` | `0.205 / 0.115` | `3.1x @ 0.000` | `0.625 / 0.500*` | No |
| 0.64 (0.80) | 1 | 64 | 64 | 1.562 | `8.89%` | `0.05%` | 0.367 | `[0.293, 0.237]` | `0.487 / 0.205` | `11.3x @ 0.205` | `0.750 / 0.250` | No |
| 0.64 (0.80) | 2 | 64 | 64 | 1.562 | `7.66%` | `0.09%` | 0.366 | `[0.201, 0.261]` | `0.487 / 0.205` | `4.5x @ 0.205` | `0.750 / 0.250` | No |
| **1.00 (1.00)** | **1** | **64** | **48** | **1.326** | **`6.60%`** | **`0.01%`** | **0.387** | **`[0.191, 0.218]`** | **`0.649 / 0.274`** | **`3.4x @ 0.000`** | **`0.750 / 0.125`** | **No** |
| **1.00 (1.00)** | **2** | **64** | **48** | **1.326** | **`7.38%`** | **`-0.02%`** | **0.385** | **`[0.203, 0.313]`** | **`0.649 / 0.274`** | **`4.9x @ 0.274`** | **`0.750 / 0.250`** | **No** |
| **1.00 (1.00)** | **1** | **100** | **48** | **1.326** | **`7.00%`** | **`0.03%`** | **0.387** | **`[0.254, 0.223]`** | **`0.649 / 0.365`** | **`2.9x @ 0.000`** | **`0.750 / 0.250`** | **No** |
| 1.00 (1.00) | 1 | 64 | 96 | 2.652 | **`31.54%`** | `0.02%` | 0.385 | `[0.880, 1.020]` | `1.155 / 0.866` | `236.4x @ 0.365` | `1.375 / 0.625` | Single-rep shoulder |

*(`*` indicates `f(t_f)/f(t = 0) = 1.00–1.04x` thermal-peak broadening at `0.0021–0.0065 m_p c^2`; `L_enh2 <= 0.125` dec. Mean `dEb` and `f_e` for `sigma_i = 0.36` are `-0.00650` and `0.294`; for `sigma_i = 0.64`, `-0.02086` and `0.367`, with full-box `spectrum E_max/sigma_i = 0.570–0.571` and `spec_ds E_max/sigma_i = 0.570` / `0.761`.)*

  - **Time evolution of the single `sigma_i = 1.00, t = 96` realization (`rep = 1, m_i/m_e = 64`; its `t = 48` snapshot is bit-identical to the `t = 48, rep = 1, m_i/m_e = 64` row above):**

| `t` | `t / t_A` | `|dEb|/E_b(0)` | `dPsi` | `oup L_raw` | `oup L_enh` | `oup L_enh2` | `oup max(t_f/t_0)` | `p_oup` on `[0.021, 0.087] m_p c^2` (`k=42..46`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.000 | `0.00%` | `[0.000, 0.000]` | 0.750 | 0.000 | 0.000 | `1.0x` | `1.50, 1.68, 1.87, 2.22, 2.83` |
| 24 | 0.663 | `2.94%` | `[0.046, 0.037]` | 0.750 | 0.125 | 0.125 | `3.2x` | `1.65, 1.70, 1.91, 2.38, 2.81` |
| 48 | 1.326 | `6.60%` | `[0.191, 0.218]` | 0.750 | 0.125 | 0.125 | `3.4x` | `1.59, 1.82, 1.96, 2.18, 2.70` |
| 60 | 1.657 | `11.89%` | `[0.373, 0.431]` | 0.875 | 0.250 | 0.250 | `11.3x` | `1.61, 1.76, 1.78, 1.96, 2.10` |
| 72 | 1.989 | `20.66%` | `[0.579, 0.650]` | 1.250 | 0.375 | 0.250 | `84.0x` | `1.52, 1.56, 1.57, 1.43, 1.42` |
| 84 | 2.320 | `27.93%` | `[0.767, 0.856]` | 1.250 | 0.500 | 0.375 | `170.5x` | `1.35, 1.35, 1.33, 1.22, 1.23` |
| 96 | 2.652 | `31.54%` | `[0.880, 1.020]` | 1.375 | 0.625 | 0.375 | `236.4x` | `1.17, 1.19, 1.19, 1.13, 1.14` |

  - **Withdrawal of implied `sigma_i` contrast:** At comparable released magnetic-energy fraction (`4.50–8.89%`), `sigma_i = 0.36`, `sigma_i = 0.64`, and all three `sigma_i = 1.00, t = 48` runs (`p_oup` on `[0.021, 0.087]` = `1.59–2.70`, `1.63–2.43`, and `1.62–2.44`) all show smoothly steepening spectra with no shoulder. The shoulder in the single `sigma_i = 1.00, t = 96` realization (`rep = 1, m_i/m_e = 64`; `dEb = -0.12419`, `jet_sm_max = 0.360 c`, `E_max,e = 55.4 m_e c^2`, `p_oup = 1.13–1.24` over `0.015–0.087 m_p c^2` before steepening `1.42 -> 6.05` over `0.087–0.866 m_p c^2`) emerges only between `t = 48` (`6.60%` released) and `t = 72–96` (`20.66–31.54%` released). The present data therefore point to **reconnection stage (released magnetic-energy fraction / reconnected flux) rather than `sigma_i`**, and the shoulder rests on a **single realization**.

### 6.1 Crossing Times (`t / t_A`) and Released Magnetic-Energy Fractions

Using Ball et al. (2018, arXiv:1803.05556v1, Secs. II & III.2)'s relativistic Alfvén speed `v_A / c = sqrt(sigma_i / (1 + sigma_i))` (`sigma_i = B_0^2` in the cold upstream) and Alfvén crossing time `t_A = L_x / v_A`, every archive case (`512` runs) and every control reconnection run (`88` runs, `15` mutually exclusive groups) falls into the table below (nonrelativistic `t B_0 / L_x` used in `solve.cpp`'s `t_end` shown in parentheses):

| Run group | `n` | `t / t_A` (rel; `t B_0 / L_x`) | `n` with `t/t_A < 1` | Released `|dEb| / E_b(0)` |
|---|---:|---:|---:|---:|
| Archive `c=0..3` (`L_x=12.8, L_y=6.4, B_0=0.15–0.40`) | 256 | `0.928–0.989` (`1.000`) | 256 | `6.56–9.41%` (`ppc=32` mean `6.94–9.29%`) |
| Archive `c=4..7` (`L_x=25.6, L_y=6.4, B_0=0.15–0.40`)† | 256 | `0.929–0.989` (`1.000`) | 256 | `17.76–21.46%`† (`ppc=32` mean `17.98–21.13%`) |
| Controls: Legacy/ablation (`pert_mode=0, B_0<=0.40`)† | 12 | `0.928–0.989` (`1.000`) | 12 | `5.75–21.11%`† |
| Controls: Partial patch (`pert_mode=1, fix_jpert=0, B_0<=0.40`) | 2 | `0.929` (`1.000`) | 2 | `4.08–4.59%` |
| Controls: Patched `L_y=6.4, L_x<=25.6, B_0<=0.40, t_nr=1` (`dx=0.1`) | 36 | `0.928–0.989` (`1.000`) | 36 | `1.59–5.37%` |
| Controls: Patched `L_y=6.4, L_x=12.8, B_0=0.40, m=256, dx=0.05` | 2 | `0.929` (`1.000`) | 2 | `4.97%` |
| Controls: Patched `L_y=6.4, L_x=25.6, B_0=0.40, t=128` | 2 | `1.857` (`2.000`) | 0 | `7.18–8.02%` |
| Controls: Patched `pert=0` (1D collapse), `L_y=6.4, B_0=0.40` | 6 | `0.928–2.785` (`1.000–3.000`) | 4 | `1.52–2.29%` |
| Controls: Patched `L_y=12.8, L_x<=25.6, B_0<=0.40, t_nr=1` | 10 | `0.928–0.989` (`1.000`) | 10 | `2.69–6.24%` |
| Controls: Patched `L_y=12.8, L_x<=25.6, B_0=0.40, t_nr=1.5–2` | 4 | `1.393–1.857` (`1.500–2.000`) | 0 | `6.74–9.45%` |
| Controls: Patched `L_x=51.2, L_y=6.4, B_0=0.40, t=64` | 2 | `0.464` (`0.500`) | 2 | `2.82–2.83%` |
| Controls: Patched `L_x=51.2, L_y=6.4, B_0=0.40, t=128` | 2 | `0.928` (`1.000`) | 2 | `4.75–5.01%` |
| Controls: Patched `L_x=51.2, L_y=12.8, B_0=0.40, t=80` | 2 | **`0.580`** (`0.625`) | 2 | `1.54–3.08%` |
| Controls: High `sigma_i=0.36` (`B_0=0.60, 256x128, t=64`) | 2 | `1.286` (`1.500`) | 0 | `4.50–4.67%` |
| Controls: High `sigma_i=0.64` (`B_0=0.80, 256x128, t=64`) | 2 | `1.562` (`2.000`) | 0 | `7.66–8.89%` |
| Controls: High `sigma_i=1.00` (`B_0=1.00, 256x128, t=48`) | 3 | `1.326` (`1.875`) | 0 | `6.60–7.38%` |
| Controls: High `sigma_i=1.00` (`B_0=1.00, 256x128, t=96`) | 1 | `2.652` (`3.750`) | 0 | **`31.54%`** |

*(† In `pert_mode = 0` runs on `L_x = 25.6 d_i`, Defect B's `pert*(k_y/k_x)` inflates `B_{x,pert}/B_0 = 0.368`, driving rapid decay of injected perturbation energy rather than genuine reconnection dissipation; patched runs on the same box release only `1.84–4.34%`. Note also that in `L_y = 6.4 d_i` overlapping sheets, `n_mid = 1.800` and `B_x(0)/B_0 = 0.9166` reduce the effective midplane Alfvén speed to `v_{A,mid}/v_{A,nom} = 0.687–0.710`, lowering effective crossing times even further.)*

Rollups across the `B_0 <= 0.40` patched controls: **`60 / 68`** `pert_mode = 1` runs (**`58 / 66`** fully patched `fix_e = 1, pert_mode = 1, fix_jpert = 1` runs) end before `1.0 t_A`, and **none releases more than `9.45%`** of `E_b(0)`. In particular, the largest clean domain (`L_x = 51.2 d_i, L_y = 12.8 d_i, B_0 = 0.40`) ends at **`0.580 t_A`** — before the **`t ≈ 0.8 t_A`** proton-tail onset reported in Ball et al. (2018, arXiv:1803.05556v1, Sec. III.2: *"Starting at t ≈ 0.8 t_A, the spectrum develops a power-law-like tail"* / *"protons develop a non-thermal tail only after t ≈ 0.8 t_A, when the two reconnection fronts interact across the periodic boundaries"*).

---

## 7. Scope Limits (What Is Proved vs. Open)

This submission **establishes**: (i) archive integrity and exact invariants across all 512 runs; (ii) that **within the box sizes (`L_x <= 51.2 d_i`, `L_y <= 12.8 d_i`), mass ratios (`m_i/m_e <= 256`), and early-to-intermediate reconnection stages actually sampled** (`t/t_A <= 0.989` in all `512` archive runs; `60/68` `pert_mode = 1` runs at `B_0 <= 0.40` end before `1.0 t_A` with `<= 9.45%` of `E_b(0)` released; `L_x = 51.2 d_i, L_y = 12.8 d_i` ends at `0.580 t_A`, below Ball et al. 2018's `~0.8 t_A` onset), **zero** archive cases (`0/16`) and **zero** control reconnection runs (`0/88`) meet the unified `t = 0`-baseline power-law criterion `L_enh >= 1.0` decade in any proton population (`spectrum`, `spec_ds`, `spec_orig_up`); (iii) quantitative diagnosis and patching of all 6 `!wave` defects plus compliance verification of Challenge `#4549`; and (iv) that in the lone late-stage `sigma_i = 1.00, t = 96` realization (`31.54%` released, `2.652 t_A`), `spec_orig_up` jumps `236.4x` at `0.365 m_p c^2` with `L_enh = 0.625` dec (`0.0365–0.1540 m_p c^2`, `p_loc = 1.13–1.98`, still `< 1.0` dec), whereas the three `sigma_i = 1.00, t = 48` runs (`6.60–7.38%` released) show no shoulder — pointing to reconnection stage rather than `sigma_i`.

This submission does **not** prove the absence of a nonthermal proton power law at larger boxes, later reconnection stages (larger released magnetic-energy fraction / `t/t_A > 1`), or higher `m_i/m_e`, and does **not** settle `PC-004205`:
- Physical mass ratio `m_p/m_e = 1836` is not reached (max tested: `256`).
- Domain sizes (`L_x <= 51.2 d_i`, `L_y <= 12.8 d_i`), durations (`t <= 171 omega_{pi}^{-1}`), and released magnetic-energy fractions (`<= 9.45%` for all patched `B_0 <= 0.40` runs; `31.54%` in only one single-realization run) remain far below modern production reconnection studies (e.g., Bacchini et al. 2025 reach `180 x 360 x 180 d_i^3`, `t = 2000 omega_{pi}^{-1}` at `sigma_{i,0} = 10`).
- Matched-stage high-`sigma_i` ensembles (comparing `sigma_i = 0.36, 0.64, 1.00` at the same `~30%` released magnetic-energy fraction with multiple realizations) have not yet been run.
- Exact 1% upstream-tracer mixing-mask tracking (Ball et al. 2018, Secs. III.1–2) is approximated in `solve_fixed.cpp` by `a_init <= 0.25` and fixed spatial window `|y - y_s| < 0.8 d_i`; a charge-conserving Esirkepov current deposition and true relativistic `fix_jrel` Jacobian weighting are also recommended for follow-up production runs.
- Because the archive proton spectrum terminates well below `m_p c^2`, any asymptotic slope change across `E = m_p c^2` as a function of `sigma_i` remains open.

---

## 8. Verified References

Every reference below was opened and verified directly via the arXiv API/HTML/e-print and/or Crossref API (in Revision 1, `arXiv:1803.05556v1` e-print `recon_paper5_davidedits.tex` Secs. II & III.2 were re-opened directly to confirm `v_A = c sqrt(sigma/(1+sigma))`, `t_A = L_x / v_A`, and the `t ≈ 0.8 t_A` proton-tail onset quote):

1. G. R. Werner, D. A. Uzdensky, M. C. Begelman, B. Cerutti, and K. Nalewajko, *Non-thermal particle acceleration in collisionless relativistic electron–proton reconnection*, MNRAS **473**(4), 4840–4861 (2018; online 2017), https://doi.org/10.1093/mnras/stx2530, https://arxiv.org/abs/1612.04493.
2. M. E. Rowan, L. Sironi, and R. Narayan, *Electron and Proton Heating in Transrelativistic Magnetic Reconnection*, ApJ **850**, 29 (2017), https://doi.org/10.3847/1538-4357/aa9380, https://arxiv.org/abs/1708.04627.
3. D. Ball, L. Sironi, and F. Özel, *Electron and Proton Acceleration in Trans-relativistic Magnetic Reconnection: Dependence on Plasma Beta and Magnetization*, ApJ **862**, 80 (2018), https://doi.org/10.3847/1538-4357/aac820, https://arxiv.org/abs/1803.05556.
4. X. Li, F. Guo, and H. Li, *Particle Acceleration in Kinetic Simulations of Nonrelativistic Magnetic Reconnection with Different Ion–Electron Mass Ratios*, ApJ **879**, 5 (2019), https://doi.org/10.3847/1538-4357/ab223b, https://arxiv.org/abs/1905.08797.
5. H. Hakobyan, M. Petropoulou, A. Spitkovsky, and L. Sironi, *Secondary Energization in Compressing Plasmoids during Magnetic Reconnection*, ApJ **912**, 48 (2021), https://doi.org/10.3847/1538-4357/abedac, https://arxiv.org/abs/2006.12530.
6. H. Zhang, L. Sironi, and D. Giannios, *Fast Particle Acceleration in Three-dimensional Relativistic Reconnection*, ApJ **922**, 261 (2021), https://doi.org/10.3847/1538-4357/ac2e08, https://arxiv.org/abs/2105.00009.
7. F. Guo, O. French, Q. Zhang, X. Li, and J. Seo, *Particle Injection Problem in Magnetic Reconnection and Turbulence*, Space Science Reviews (2025), https://arxiv.org/abs/2506.19938.
8. F. Bacchini, G. R. Werner, C. Granier, and J. Vos, *Three-dimensional Dynamics of Strongly Magnetized Ion–Electron Relativistic Reconnection*, ApJL **991**, L9 (2025), https://doi.org/10.3847/2041-8213/ae0197, https://arxiv.org/abs/2507.12509.
9. Physics Commons Challenge `#4549` (upheld): https://github.com/OpenRSI-Foundation/physics-commons/issues/4549 and updated live statement https://openrsi.foundation/openrsi-physics/commons/p/PC-004205/.
