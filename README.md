# PC-004205: Nonthermal Proton Power-Law Spectra Audit, `!wave` Solver Fixes, and Controlled Verification

Partial, machine-verified audit, patched-solver verification, and spectral assessment for Physics Commons problem **`PC-004205`** (*Existence and functional form of nonthermal proton power-law spectra in semirelativistic electron-proton reconnection*).

## Headline Findings

1. **Shared `fam03` lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to sibling issues `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), `PC-3172` (`#7366`), and `PC-4850` (`#7368`).
2. **Complete 512-run archive verified:** 4 shards (`results_0..3.json.gz`), **512/512 complete**, `failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`, `max_gauss = 3.471141e-18`, `max_divB = 2.109175e-17`, `max_etot_resid = 1.820000e-10`, `max_random_resid = 1.000000e-10`, `max_dP = 3.345884e-05`, `max_eb0_err = 4.888080e-11`, and `t = 0` proton density sums in `[3.305364, 3.306720]` vs analytic `3.306043`.
3. **The `PC-4205` archive has too little energy range to test for a one-decade power law; bin-averaged fits show thermalizing hot wings (`8/8` cases):** All spectral models are averaged over each `0.125`-dex energy bin via 32-point Gauss-Legendre quadrature (cross-checked `< 3e-12` vs GL-64 and 512-panel composite Simpson; bundled in [`fit_spectra.py`](fit_spectra.py)), with relativistic `kappa` defined by `f_kappa(E; A, T, kappa) = A p gamma (1 + E/(kappa T))^(-(kappa+1))` (`gamma = 1 + E/m`, `p = sqrt((E/m)(E/m+2))`, parameterized by `eta = 1/kappa >= 0`). An exact bin-averaged drift-boosted Harris superposition reproduces `t = 0` with `chi^2 = 3.3/7` to `11.9/8` (vs `28,400–70,444` unboosted). From `t = 0` to `t_f`, effective `kappa` strictly **increases** in `8/8` archive cases with disjoint 1,000-resample bootstrap 95% CIs: `49.8–67.3 -> 78.9, 120.1, 140.0, 298.7, 67.7, 146.8, 268.1` (`c = 0–6`) and **no finite `kappa` (`+inf`, MJ limit `eta = 0`) for `c = 7`** (`95.6%` of bootstrap resamples at `+inf`, 95% CI `[5548.4, +inf]`). `MJ2` beats `MJ` (`Delta AIC = 80.5–1,858.7`), `Kappa` (`43.7–740.1`), `PLcut` (`10.8–223.2`), `BrokenPL` (`chi^2 = 5,504–28,873`), and `PurePL` (`chi^2 = 1.90e5–9.72e5`), though at `c = 6, 7` `MJ2` itself has `chi^2 = 51.1/4, 185.4/4` (`T_2/T_sh = 1.076–1.086` at `nx = 128`, `1.239–1.245` at `nx = 256`). Under the unified `t = 0`-baseline rule `L_enh >= 1.0` dec, conditions (1) and (2) alone leave at most **`L_avail = 0.750–0.875` dec in all `16/16` archive spectra** (`0/16` testable — **not** evidence against a power law!), **`86/88` full-box control spectra** (`0.500–1.125` dec, `2/88` testable), and **`58/88` `spec_ds` control spectra** (`0.125–1.125` dec, `30/88` testable), while **`84/88` `spec_orig_up` spectra** (`0.625–2.625` dec) are testable (`0/2`, `0/30`, `0/84` pass; max `L_enh = 0.250 / 0.375 / 0.375 / 0.625` dec). Protons terminate well below `m_p c^2` (`E / sigma_i <= 0.754`). Electron `f_32/f_16` drops to `0.345–0.703` in the highest well-sampled bin, exposing the apparent electron tail (`kappa = 19.4–204.1` for `c = 0, 1, 4, 5, 6`; `+inf` for `c = 2, 3, 7`) as a `O(1/ppc)` PIC noise artifact.
4. **All 6 `!wave` defects quantified and fixed in `data/solve_fixed.cpp.gz` (`sha256 = 4acc9c386da312da3aa7c02324c03504040efe5c2616f355c3dd0a98579fb36e`):**
   - `L_y = 6.4 d_i` overlapping sheets give `beta_tot,mid = 0.202270` (`20.23x` nominal `0.01`) and `sigma_i,eff,mid = 0.466810 B_0^2`.
   - `pert*(k_y/k_x)` + 2D `e = 1.15` + missing `J_{z,pert}` inject `20.7%–34.8%` of `|dEb|`; fixing them collapses the `2.37x` `L_x` jump in `|dEb|` at `B_0 = 0.40` to `1.09x` and reveals `dEtot/|dEb| = 114.9%–119.0%` at `c = 0, ppc = 32` (`58.9%–60.3%` at `ppc = 64`, `28.8%` at `ppc = 128`).
   - Non-Jüttner Gaussian-in-`u` electrons suffer a `-11.75%` to `-40.02%` sheet-center pressure deficit (`Theta_e = 0.061–0.431`) and `<v_z>/v_d = 0.8388–0.9526` drift dilution (`0.7503–0.8784` at `m_i/m_e = 256`); exact Maxwell-Jüttner initialization (`mj_init = 1`) cuts `|dEb|` by `2.1x–3.0x` and `dEke` by `6x–10x`.
   - Exact `O(1/ppc)` self-heating (`dEt16/32 = 1.984–2.044`, uniform thermal controls `ppc = 16..128`, `dEtot`-corrected `f_e = 0.236–0.283`), opposite-pair 2D CIC bulk jump `(2/3)<n T_s>/ppc`, legacy diagnostics (`m = 2` modes `By_m[1] = 0.032–0.062 B_0` missed by `flux_range`, cancelling `Ez_sheet_mean`, shot-noise `jet_max`, staggered `JdotE`, unsalted CRN `rng`), and Challenge `#4549` sampling (`raw(j/n_ds)` spans `12.665x` -> `v`-corrected `1.317x`).
5. **104/104 controlled runs completed (`88` reconnection + `16` uniform thermal; `max_work_err = 1.042410e-20`, `max_gauss = 3.576224e-18`, `max_divB = 1.265606e-16`):** Includes `L_y = 12.8 d_i` (`beta_tot,mid = 0.0177`), `L_x = 51.2 d_i`, `m_i/m_e = 100, 256`, `dx = 0.05 d_i` (`d_e` resolved), and `sigma_i = 0.36, 0.64, 1.00`. Within the box sizes and stages sampled, `60/68` `pert_mode = 1` runs (`58/66` fully patched) at `B_0 <= 0.40` end before `1.0 t_A` with `<= 9.45%` of `E_b(0)` released, and `L_x = 51.2 d_i, L_y = 12.8 d_i` ends at `0.580 t_A` (below Ball et al. 2018 Sec. III.2's `~0.8 t_A` proton-tail onset). At `sigma_i = 0.36` (`4.50–4.67%` released), `sigma_i = 0.64` (`7.66–8.89%` released), and all three `sigma_i = 1.00, t = 48` runs (`6.60–7.38%` released, including `m_i/m_e = 100`), no shoulder appears. Only the single realization at `sigma_i = 1.00, t = 96` (`31.54%` released, `dEtot/|dEb| = 0.02%`) reaches `1.155 m_p c^2` with `spec_orig_up` jumping `236.4x` at `0.365 m_p c^2` and `L_enh = 0.625` dec (`0.0365–0.1540 m_p c^2`, `p_loc = 1.13–1.98`, `L_enh2 = 0.375` dec), pointing to **reconnection stage rather than `sigma_i`**.

Full `PC-004205` (macroscopic 2D sheets at physical `m_p/m_e = 1836`, later reconnection stages, and matched-stage high-`sigma_i` ensembles) remains open. See [proof.md](proof.md) for full derivations, tables, scope limits, and 8 API-verified references.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with a positive `1.750`-decade synthetic power-law control, pure-stdlib Gauss-Legendre bin-averaged model checks (`max_rel_err = 6.312e-15`), `L_avail` testability checks, and **26/26 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `470dc6dc605e2b0dce9351e0810ff1c87a673e3723787516c75eaf63853d3b9d`

To reproduce the bin-averaged spectral fits and 1,000-resample bootstrap CIs (`numpy`/`scipy`):

```sh
PYTHONDONTWRITEBYTECODE=1 python3 fit_spectra.py --out fits.json
```

## Repository Contents

- `proof.md` — full technical report, derivations, bin-averaged model formulas, defect audit, unified criterion with `L_avail` testability limits, stage-matched and `t/t_A` tables, scope limits, and verified references
- `fit_spectra.py` — bin-averaged spectral fitting (GL-32 checked `< 3e-12` vs GL-64 and 512-panel composite Simpson) and 1,000-resample realization bootstrap code
- `verify.py` / `verify.sh` — pure-stdlib verifier, Gauss-Legendre fit cross-checks, positive synthetic control, `L_avail` checks, and 26/26 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable verified summary cross-checked by `verify.py`
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `results_0..3.json.gz`, `controls.json.gz` (104 runs), and `data/manifest.json` (`11,953,295` bytes gz / `36,784,452` bytes raw)
