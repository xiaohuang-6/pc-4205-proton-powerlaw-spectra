# PC-004205: Nonthermal Proton Power-Law Spectra Audit, `!wave` Solver Fixes, and Controlled Verification

Partial, machine-verified audit, patched-solver verification, and spectral assessment for Physics Commons problem **`PC-004205`** (*Existence and functional form of nonthermal proton power-law spectra in semirelativistic electron-proton reconnection*).

## Headline Findings

1. **Shared `fam03` lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to sibling issues `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), `PC-3172` (`#7366`), and `PC-4850` (`#7368`).
2. **Complete 512-run archive verified:** 4 shards (`results_0..3.json.gz`), **512/512 complete**, `failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`, `max_gauss = 3.471141e-18`, `max_divB = 2.109175e-17`, `max_etot_resid = 1.820000e-10`, `max_random_resid = 1.000000e-10`, `max_dP = 3.345884e-05`, `max_eb0_err = 4.888080e-11`, and `t = 0` proton density sums in `[3.305364, 3.306720]` vs analytic `3.306043`.
3. **No nonthermal proton power law in the archive (`8/8` cases):** An exact drift-boosted Harris superposition reproduces `t = 0` with `chi^2 = 3.5/7` to `11.4/8` (vs `28,406–70,451` without the `v_z` drift boost). From `t = 0` to `t_f`, effective relativistic `kappa` **increases** in 8/8 cases (`38.9–48.4 -> 48.2–194.4`), two-temperature Maxwell-Jüttner (`MJ2`) strongly beats `MJ` (`Delta AIC = 291–3,142`), `Kappa` (`Delta AIC = 48–804`), and `PurePL` (`chi^2 = 1.90e5–9.72e5`), the maximum local-slope plateau is `0.375` decades over the full spectrum (`0.250` decades on `E >= 2 T_sh`, identical to `t = 0`), and protons terminate well below `m_p c^2` (`E / sigma_i <= 0.754`). Electron `f_32/f_16` drops to `0.345–0.703` in the highest well-sampled bin, exposing the apparent electron tail as a `O(1/ppc)` PIC noise artifact.
4. **All 6 `!wave` defects quantified and fixed in `data/solve_fixed.cpp.gz` (`sha256 = 4acc9c386da312da3aa7c02324c03504040efe5c2616f355c3dd0a98579fb36e`):**
   - `L_y = 6.4 d_i` overlapping sheets give `beta_tot,mid = 0.202270` (`20.23x` nominal `0.01`) and `sigma_i,eff,mid = 0.466810 B_0^2`.
   - `pert*(k_y/k_x)` + 2D `e = 1.15` + missing `J_{z,pert}` inject `20.7%–34.8%` of `|dEb|`; fixing them collapses the `2.37x` `L_x` jump in `|dEb|` at `B_0 = 0.40` to `1.09x` and reveals `dEtot/|dEb| = 114.9%–119.0%` at `c = 0, ppc = 32` (`58.9%–60.3%` at `ppc = 64`, `28.8%` at `ppc = 128`).
   - Non-Jüttner Gaussian-in-`u` electrons suffer a `-11.75%` to `-40.02%` sheet-center pressure deficit (`Theta_e = 0.061–0.431`) and `<v_z>/v_d = 0.8388–0.9526` drift dilution (`0.7503–0.8784` at `m_i/m_e = 256`); exact Maxwell-Jüttner initialization (`mj_init = 1`) cuts `|dEb|` by `2.1x–3.0x` and `dEke` by `6x–10x`.
   - Exact `O(1/ppc)` self-heating (`dEt16/32 = 1.984–2.044`, uniform thermal controls `ppc = 16..128`, `dEtot`-corrected `f_e = 0.236–0.283`), opposite-pair 2D CIC bulk jump `(2/3)<n T_s>/ppc`, legacy diagnostics (`m = 2` modes `By_m[1] = 0.032–0.062 B_0` missed by `flux_range`, cancelling `Ez_sheet_mean`, shot-noise `jet_max`, staggered `JdotE`, unsalted CRN `rng`), and Challenge `#4549` sampling (`raw(j/n_ds)` spans `12.665x` -> `v`-corrected `1.317x`).
5. **104/104 controlled runs completed (`max_work_err = 1.042410e-20`, `max_gauss = 3.576224e-18`, `max_divB = 1.265606e-16`):** Includes `L_y = 12.8 d_i` (`beta_tot,mid = 0.0177`), `L_x = 51.2 d_i`, `m_i/m_e = 100, 256`, `dx = 0.05 d_i` (`d_e` resolved), and `sigma_i = 0.36, 0.64, 1.00`. At `sigma_i = 1.00, t = 96` (`dEtot/|dEb| = 0.02%`), protons reach `1.155 m_p c^2` and initially non-sheet protons (`spec_orig_up`) jump `237x` at `0.365 m_p c^2` with a `0.625`-decade `p = 1.13–1.24` shoulder before steepening `1.42 -> 6.05`.

Full `PC-004205` (macroscopic 2D sheets at physical `m_p/m_e = 1836`) remains open. See [proof.md](proof.md) for full derivations, tables, scope limits, and 8 API-verified references.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **15/15 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `1b19beea045676017d19ccf1f26642b936ed33b765d554fa897b48d111bc1983`

## Repository Contents

- `proof.md` — full technical report, derivations, defect audit, tables, scope limits, and verified references
- `verify.py` / `verify.sh` — pure-stdlib verifier and 15/15 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable verified summary cross-checked by `verify.py`
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `results_0..3.json.gz`, `controls.json.gz` (104 runs), and `data/manifest.json` (`11,953,295` bytes gz / `36,784,452` bytes raw)
