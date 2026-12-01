# Analysis chain (CSI / SCI / SIC): bugs found, possible causes, fixes

Status: 30 Nov 2026. All bugs below are fixed in the current project versions of
`contlim_modular_*.R`, `sigma_modular_{CSI,SCI}.R`, `integral_modular_*.R`,
`plot_rfacts_chosen.R` and `split_combined_rfact_tables.R`.

## 1. Continuum-limit scripts (`contlim_modular_CSI/SCI/SIC.R`)

| # | Bug | Effect | Possible cause |
|---|-----|--------|----------------|
| C1 | AIC weight used `length(fit1$x)` (always the total number of spacings) as N_points for every fit. | Fits that drop coarse spacings were not penalised for it, which favoured the constant (D,E) and linear (C,D,E) fits. arXiv:2504.06063 uses the number of points of each fit. | hadron's `bootstrap.nlsfit` puts the full, unmasked `x` back into the result after a masked fit, so `length(fit$x)` looks like a per-fit quantity but isn't. In the 3-spacing version all fits were written against `fit1`. |
| C2 | CSI: `dtot` used `sum(se*weights)` instead of `sum(se^2*weights)`. | Wrong total and systematic error; `sqrt(dtot^2 - se^2)` could even become NaN. | Typo when extending from 2 to 4 fits; SCI/SIC had the square. |
| C3 | `fit1$y[3]` was used as "finest point" for `pull` and `cutoff` (CSI mixed `y[3]` and `which.min(x)`). | With 4 spacings index 3 is D96, not E112, so pull, cutoff and dsys of the "linear" result referred to the wrong point. | Hard-coded index from the 3-spacing version. |
| C4 | CSI plot: only fits 1 and 2 drawn, labelled "linear"/"constant" although they were quadratic/linear; fit 2 drawn only if fit 4 succeeded; x-range from the superseded a = 0.07957 fm. | Misleading plots; quadratic-band opacity showed the wrong weight. | Plot code copied unchanged from the 3-spacing script. |
| C5 | Only the constant fit was wrapped in `try()`. | A failing linear (C,D,E) fit would stop the whole run. | Only the 2-point fit had been seen to fail. |
| C6 | `_linear` output in CSI was the linear fit through all four spacings. | Not comparable with the earlier B_s analysis (three coarsest). | Ambiguous meaning of "linear" once a fourth spacing exists. Now always B, C, D. |
| C7 | Weights computed as `exp(-chi2/2 ...)` without subtracting the minimum. | All weights underflow to 0 for large chi², giving NaN. | Numerical edge case; now `exp(-(IC - min IC)/2)`. |
| C8 | `contlim_SCI` read bootstrap samples from `analyse/tables/` but means from `analyse/tables_correctafm/`. | Samples and central values could come from different runs (old vs corrected a). | The a-correction was rerun into a new folder and only the table path was updated. Now both are read from `analyse/tables_fourlatticespacings/`. |
| C9 | `contlim_SIC`: `-i average` and `-i averagewithsyserr` read the same RDS; the integration systematic was only selected through `-e stat_int`. | Easy to run "with sys error" without the systematic. | Two mechanisms (`-i` and the error string) for the same switch. Now `-i averagewithsyserr` reads `_int.RDS`; `-e ..._int` is rejected. |
| C10 | `contlim_CSI` read input files without the mode prefix used by `sigma_SCI` (`_DMchosen_...`). | DM/DM2 modes read the DG files. | Prefix added only in the SCI script. |
| C11 | Number of a² bootstrap samples fixed to 1000. | Breaks if `nboot` ≠ 1000. | Hard-coded constant. |

## 2. Sigma scripts (`sigma_modular_CSI/SCI.R`)

| # | Bug | Effect | Possible cause |
|---|-----|--------|----------------|
| S1 | `sigma_SCI` converted σ as `eps/a·ħc`, missing the factor `mass` (eps is σ/M, mass is aM). | σ axis wrong by 1/(aM) (×1.24 for B, mass 1); range 12.5–250 MeV instead of 10–200 MeV. The σ→0 value, χ² and weights are unchanged (pure rescaling of x within each fit); coefficients, plots and the `sigma` column were wrong. | eps was earlier stored in lattice units; the definition changed to σ/M and only CSI was updated. |
| S2 | Single-kernel fits for iz ≥ 2 used c0 + c2σ² + c4σ⁴ (`fitfnz23` was identical to `fitfnz01`), while the combined fit used σ⁴, σ⁶. | Inconsistent fit forms within one AIC average; not the asymptotic form of arXiv:2504.06063 for p = 2. | Copy of `fitfnz01` that was never edited. Now c0 + c4σ⁴ + c6σ⁶ for iz = 2, 3 and c0 + c6σ⁶ + c8σ⁸ for iz = 4 (see section 5). |
| S3 | `bootsaic_sys` added `rnorm(..., dsyserf)` instead of `dsysaic`. | The `aic` `_smear` samples (used downstream with sys errors) carried the erf systematic, not the AIC one. | Copy-paste from the line for `bootserf_sys`. |
| S4 | `pullcomb` divided by `fitcomb$se` (vector of all 5 parameter errors) and used the AIC `average` instead of `fitcomb$t0[1]`. | `pullcomb` became a vector of length 6, `maxindex` could exceed 2, so `dsyscomb` became NA; the pull referred to the wrong central value. | Copied from the AIC pull line and only partly adapted. |
| S5 | Erf point in the plot used `fitsigmoid$se[1]` as error bar. | Wrong error bar in plots only. | Copy-paste. |
| S6 | Loops `iz in 0:2` and arrays `dim=c(3, 10, 1000)` hard-coded. | DM (zmax 3) and DM2 (zmax 4) silently ignored iz > 2 or crashed. | Scripts written for DG first. Now `0:zmax`, `nboot` from data. |
| S7 | `sigma_SCI` had only B64, C80, D96 in its ensemble/a list. | Could not run on E112. | Four-spacing analysis not foreseen. |
| S8 | `sigma_CSI` hard-coded σ indices 0:9 / 0:7 and parsed names with `substr(..., 9, 9)`. | Breaks for a different number of σ values or two-digit indices. | Now taken from the `isigma` column of the contlim table. |
| S9 | `dsysaic <- sqrt(dtot^2 - se^2)` without guard. | NaN if the bootstrap error exceeds dtot. | Now `max(., 0)`. |
| S10 | `fits/` output folder assumed to exist. | `saveRDS` fails on a fresh folder. | Now created automatically. |
| S11 | `sigma_CSI`/`integral_SCI` always used the `linear` continuum result. | With four spacings the AIC result never reached the final numbers of CSI and SCI. | Downstream scripts predate the AIC continuum limit. Now switch `-c aic4/aic3/lin3`. |

## 3. Integral scripts (`integral_modular_CSI/SCI/SIC.R`)

| # | Bug | Effect | Possible cause |
|---|-----|--------|----------------|
| I1 | Unused `dtot` (SCI sum, SIC per iz) counted trapezoidal twice and Simpson never. | None at present (unused), but wrong if reused. | Copy-paste. Removed. |
| I2 | `integral_SIC` wrote column `pulls`, the others `pull`. | Tables not interchangeable. | Typo. |
| I3 | `integral_CSI` computed `weightlist` for external weights but never saved it; the pull ignored external weights. | `-w` could never be used with a file from this script; pull and dsys could refer to different method pairs. | Feature started but not finished. Now saved as `..._weightlist.RDS`. |
| I4 | Bootstrap arrays fixed to 1000 samples; debug `print`s in `integral_CSI`. | Breaks for other `nboot`; noisy logs. | Hard-coded constant. |

## 4. New options and file names

- `contlim_modular_*.R`: `-n 3|4` (default 3). All output names carry `_nsp3` / `_nsp4`, e.g.
  `DG_SCI_contlimit_aic_m1_stat_nsp4_AIC.RDS`. The `_linear` files are always the fit through B, C, D.
- `sigma_modular_CSI.R`, `integral_modular_CSI.R`, `integral_modular_SCI.R`: `-c aic4|aic3|lin3` (default `lin3` = previous behaviour).
  `aic4` reads the `_nsp4` AIC result, `aic3` the `_nsp3` AIC result, `lin3` the `_nsp3` linear result
  (requires a `-n 3` continuum run). The choice is appended to the error string of all outputs, e.g.
  `DG_CSI_sigma_m1_stat_aic4_smear.csv`, `DG_SCI_integral_aic_m1_stat_aic4_int.csv`.
  For external σ weights pass `-e stat_ext` to `integral_CSI`; it reads `..._stat_aic4_ext...`.
- `sigma_modular_SCI.R` writes to `<plotfolder>/tables_fourlatticespacings/` (pass `-p <base>/<ens>/analyse`);
  `contlim_modular_SCI.R` reads from `<folder>/<ens>/analyse/tables_fourlatticespacings/` (`-s`).
- `contlim_modular_SIC.R`: use `-i averagewithsyserr` (not `-e stat_int`) for the integration systematic.

## 5. Consistent names and DM/DM2 support (added 30 Nov 2026, afternoon)

- Result columns are `rho` / `drho` in all tables written by the sigma and continuum-limit scripts
  (previously `DG` / `dDG`); all readers were changed accordingly. Old tables with `DG` columns
  cannot be read any more; rerun the chain. Integral tables keep `int` / `dint`.
- The smearing width is called `sigma` / `isigma` in all outputs. `eps` and `ieps` only appear where the
  HLT input tables (`chosen_*BJnu_*.csv`) are read, since those column names come from the HLT step.
- Plot labels use the observable of the mode (`DGammaDq2`, `DMDq2`, `DM2Dq2`) instead of a hard-coded DG label.
- σ fit forms are defined in one place (`sigmapowers(iz)`) and used for the single-kernel and combined fits:
  c0 + c1σ² + c2σ⁴ for iz = 0, 1; c0 + c1σ⁴ + c2σ⁶ for iz = 2, 3; c0 + c1σ⁶ + c2σ⁸ for iz = 4.
  Any other iz stops with an error instead of silently using a wrong form.
- Caution for iz = 4: with σ in GeV (0.01–0.2), σ⁸ ≤ 2.6·10⁻⁶, so the coefficients differ by many orders of
  magnitude from the start values `par.guess = 1`. If hadron's fit does not converge there, fit in units of
  σ/σ_max or give realistic start values.

## 6. Reproducible systematic-error samples (added 30 Nov 2026)

All `_smear` / `_cont_*` / `_int` bootstrap samples get their systematic error as
`samples + sysnoise(nboot, dsys, labels)`. `sysnoise` seeds the generator with `string_seed` of the labels joined
by `_` (same polynomial hash as `plot_rfacts_chosen.R`, but modulo 2^31-1 instead of 2^17-1), so every sample set
is reproducible and does not depend on loop order or on which other results a run contains.

| Script | Labels |
|---|---|
| `contlim_modular_CSI.R` | mode, `CSI`, kernel, mass, momentum, iz, isigma |
| `contlim_modular_SCI.R` | mode, `SCI`, kernel, mass, momentum, iz |
| `contlim_modular_SIC.R` | mode, `SIC`, kernel, mass, iz |
| `sigma_modular_CSI.R` | mode, `CSI`, mass, momentum, iz, kernel (sigmoid/erf/comb/aic) |
| `sigma_modular_SCI.R` | mode, `SCI`, ensemble, mass, momentum, iz, kernel (sigmoid/erf/comb/aic) |
| `integral_modular_CSI/SCI.R` | mode, order, kernel, mass, iz (iz = zmax+1 for the sum over Z) |
| `integral_modular_SIC.R` | mode, `SIC`, ensemble, kernel, mass, iz |

- iz is included because the different Z contributions are summed in the integral scripts; identical noise
  for all iz would correlate them.
- Not included on purpose: number of spacings (`nsp3`/`nsp4`), continuum choice (`aic4`/`aic3`/`lin3`), AIC vs
  linear result, integral type and error string. Variants of the same result therefore get the same standard-normal
  draws (scaled by their own dsys), so differences between them are not blurred by different random numbers.
- With 2^31-1 all 12144 labels of a full DM2 analysis (all orders, 6 masses, 4 ensembles) give distinct seeds.
  With the 2^17-1 modulus of `plot_rfacts_chosen.R`, its 1080 seed strings (6 ensembles × 10 momenta × 6 masses ×
  3 modes) contained 4 collisions, e.g. `cB211.07.48th9m4DGs` and `cB211.07.64th9m1DM2s` (never combined in one
  fit). `plot_rfacts_chosen.R` now also uses 2^31-1, separates the parts with `_` and includes the kernel:
  `<ensemble>_<momentum>_m<mass>_<mode>_<kernel>_s`. Before, sigmoid and erf of the same point had the same seed,
  so their HLT systematic noise was fully correlated although both enter the combined σ → 0 fit and the AIC
  average. All 2160 strings (× 2 kernels) give distinct seeds. Rerun `plot_rfacts_chosen.R` for new `_HLT` samples.

## 7. Test

The three chains were run end to end on synthetic data
(ρ = c0 (1 + 5a² + 300a⁴)(1 + σ²) for iz < 2, (1 + 50σ⁴) for iz = 2) with stand-ins for `hadron`
(weighted linear least squares, y errors only) and `christianesfunctions`, for `-n 3/4` and `-c aic4/aic3/lin3`.
Integrated results of CSI, SCI and SIC agree with the exact integral to ≤ 1 %; `aic4` is closest
(≈ 0.3 %), `lin3` is biased low (≈ 0.6 %) as expected for a quadratic a-dependence; the `lin3` result is
bit-identical between the `nsp3` and `nsp4` runs; AIC weights agree with an independent `lm` computation.
After the renaming, the chains were rerun for DG and DM2 (iz = 0…4, input files with prefix `_DM2`):
σ → 0 values agree exactly with the input truth for all iz including the σ⁶ + σ⁸ form, and all integrals,
including the sum over Z, agree with the exact reference within 0.3 % (aic4) and 0.64 % (lin3).
With the seeded noise, rerunning a script gives bit-identical output (checked for `sigma_modular_SCI.R` and
`contlim_modular_SIC.R`).
Not tested: the real `hadron` fits (errors on a², convergence of the σ⁸ fit), `christianesfunctions`
plotting/integration, the DM mode (zmax = 3, same code path as DM2).

## 8. HLT selection scripts (`plot_rfacts_chosen.R`, `split_combined_rfact_tables.R`) (added 30 Nov 2026)

The systematic error in `plot_rfacts_chosen.R` follows arXiv:2504.06063 eqs. (90)–(94) and was not changed:
the comparison point has A/B ten times smaller (`rfact − 1`), the pull uses the statistical error of the
chosen point, and `dsys = |Δρ|·erf(|pull|/√2)`.

| # | Bug | Effect | Possible cause |
|---|-----|--------|----------------|
| H1 | Seed built from `opt$momentum` and `opt$bmass`, which are not options of the script (NULL, silently dropped by `paste0`), and `readBin(raw, "integer")` reads only the first 4 bytes (`"cB21"`, …). | B48, B64 and B96 and all momenta and masses had the same seed (23292); the random part of the HLT systematic samples was fully correlated across them. | `--bmass` option commented out; `readBin` reads one integer by default. Now ensemble, momentum and mass are taken from the folder path and, together with the mode (DG/DM/DM2), hashed over the whole string (polynomial hash, now mod 2³¹−1 and including the kernel, see section 6); the seed is printed. |
| H2 | Kernel plot read the HLT file without `skip` and dropped 9 rows, while the files without `_multi` have 3 header lines (1 norm × 3 lines; the `_multi` files have 3 norms × 3). | The first 6 kernel points were dropped; header text could turn numeric columns into strings. | Row count copied from the `_multi` files. Now `skip = NHEADER = 3` everywhere. |
| H3 | Chosen and rfact−1 results collected in two lists and compared by position; only `stopifnot(dim == dim)`. | One missing file stopped the run with an unclear message; one missing file on each side gave equal dimensions but wrongly paired rows. | Now read as pairs per (iz, ieps); all missing files are listed and the run stops. |
| H4 | No guards for an empty stability selection, `NA` statrfact or duplicate (iz, ieps) lines. | `cbind` error or wrong file names. | Now skipped with a warning (NA) or stopped (duplicates). |
| H5 | Mass read from the hard-coded `<kernel>_1.00e+04/output<mode>/DGammaDq2.dat`. | Fails if that one folder is incomplete; wrong file name for DM/DM2. | Now read from `output<mode>/<mode>.dat` of a chosen rfact folder (assumes `DMDq2.dat`, `DM2Dq2.dat` for DM/DM2). |
| H6 | `split_combined_rfact_tables.R` checked `combined$ensembles` (column is `ensemble`). | Compared with NULL; `stopifnot(logical(0))` always passed, so the check never ran. | Typo. Now `setequal(expected, unique(combined$ensemble))`, stops with both lists. |
| H7 | Ensemble column removed as column 7. | Removes a real column if the selection table does not have exactly 6 columns. | Now removed by name. |
| H8 | Output folder `plots_backcomparison_3_sqrtsum/` assumed to exist. | `write.table` fails. | Now created. |

Also: option names spelled out (`opt$inputname`, `opt$normnumber` instead of partial matches), debug prints
removed, second PDF closed, unused `hadron`/mode code removed from the split script.

Test: mock HLT files (3 header lines, kernel rows, several stability iterations) with stand-ins for
`optparse`, `hadron` and `christianesfunctions`. The last iteration is selected; pull −2 and
dsys = 0.02·erf(√2) = 0.0191 as expected; all 6 kernel pages drawn; a deleted rfact−1 file is reported by
name; seeds differ for B48/B64/B96, other momenta, masses and modes; the split writes the files without the
ensemble column and stops on an ensemble mismatch. `chosenDGarray` and `addsyshltDGarray` were not tested.

## 9. Finite-size switch `--fse` and common helper file (added 30 Nov 2026, evening)

**`--fse`** (flag, default off) in all `contlim_`, `sigma_` and `integral_modular_*.R`: the B spacing is the result
interpolated to L* by `finitevolume_modular.R` (ensemble `cB211.07.Lstar`) instead of B64. The choice is not part of
the file names; with `--fse` every script reads its inputs from and writes its outputs to the subfolder `Lstar` of the
usual folders (`FSEDIR` in `analysis_helpers.R`). Without `--fse` all paths and results are unchanged.

| Script | With `--fse` |
|---|---|
| `contlim_modular_CSI.R` | reads the HLT ensemble `cB211.07.Lstar` instead of `cB211.07.64`; writes to `<plotfolder>/Lstar` |
| `sigma_modular_CSI.R`, `integral_modular_CSI.R`, `integral_modular_SCI.R` | read from `<folder>/Lstar`, write to `<plotfolder>/Lstar` (`masseslimit.csv` is still read from the original folder) |
| `sigma_modular_SCI.R` | `-l cB211.07.Lstar` (with `-f <hlt>/cB211.07.Lstar`) instead of `cB211.07.64`, which is rejected with `--fse` (and vice versa); writes to `<plotfolder>/tables_fourlatticespacings/Lstar`. C, D, E are run with `--fse` as well, so the whole chain lives in the `Lstar` folders |
| `contlim_modular_SCI.R`, `contlim_modular_SIC.R` | B folder `BLstar` instead of `B64`; reads `<folder>/<ens>/<subfolder>/Lstar`, writes to `<plotfolder>/Lstar` |
| `integral_modular_SIC.R` | reads `<folder>/Lstar`, writes `<plotfolder>/Lstar`; for `cB211.07.Lstar` the meson masses are taken from the `cB211.07.64` row of `masseslimitsingle.csv` unless an own row exists |

The error string selects whether Δ_L is included, e.g. `-e stat_FV` reads `_boots_err_stat_FV.RDS` (written by
`finitevolume_modular.R` for L* and by `addFV_modular.R` for C, D, E).

**`analysis_helpers.R`** holds every function used by more than one script: `erf`, `mode_settings` (replaces the
DG/DM/DM2 block, now stops on an unknown mode), the constants `hbarc`, `afmall`, `dafmall`, `afmtable`, the `--fse`
helpers `fse_folder`, `hlt_ensembles`, `short_ensembles`, the seed functions `string_seed`, `sysnoise`, the
σ-limit functions `contlim_choice`, `sigmapowers`, `make_fitfn`, `make_fitfncomb`, and all continuum-limit functions
(`contlim_models`, `linear3_model`, `do_contlim_fit`, `contlim_aic_average`, `plot_contlim`, `contlim_results`).
It is sourced by all C/S/I scripts, `finitevolume_modular.R`, `addFV_modular.R` and `plot_rfacts_chosen.R` from the
folder of the running script, so all of them have to be in the same folder as `analysis_helpers.R`.
Since 1 Dec 2026 it also holds the integration over ω²: `omega2_grid(M_F, M_I)` (grid th/10·ω_max and upper
limit ω_max²) and `integrate_spectrum(xval, yval, bsamples, upperbound, main, ylab, sysindex)` (spline plot with
band, spline/trapezoidal/Simpson integrals, their average and the max-pull systematic; `sysindex` fixes the pair
of rules for external weights in `integral_modular_CSI.R`). Each integral script now only builds the spectrum for
every Z and for the sum over Z and calls these functions; outputs are bit-identical to before.
Script-specific closures over `opt` (`infile`, `clname`, `tablefile`, `outname`, `hltfile`, …) stay in their scripts.
In `finitevolume_modular.R` the L-fit function was renamed `fitfnlinL` so that it does not shadow `fitfnlin`.

Test: without `--fse`, all result files (RDS and csv) of the DG and DM2 chains are bit-identical to those before the
refactoring (the stored fit objects in `fits/` differ only in the environment of the fit function, not in numbers).
With synthetic B48/B96 data (ρ(L) ∝ 1 + 0.5 e^{−L}), `finitevolume_modular.R` + `addFV_modular.R` and all three chains
with `--fse -e stat_FV` run for DG and DM2; outputs are only in the `Lstar` folders, with the same file names.

## 10. Open question: systematic error of the model averages (to be reconsidered)

`contlim_aic_average` (in `analysis_helpers.R`) and the kernel average in `sigma_modular_CSI/SCI.R` set
`dsys = sqrt(Dtot^2 - averagese^2)` with `Dtot^2 = sum_k w_k Delta_k^2 + sum_k w_k (x_k - xbar)^2` (eq. (99) of
arXiv:2504.06063) and `averagese` = standard deviation over the bootstrap samples of the weighted sum
`sum_k w_k x_k^(b)` (weights fixed from the central fit). Kept on 1 Dec 2026, but to be reconsidered:

- Because the fits use the same data, `averagese^2 <= sum_k w_k Delta_k^2`. The current `dsys` therefore contains,
  besides the model spread, the statistical excess `sum_k w_k Delta_k^2 - averagese^2`; it is non-zero even if all
  fits give the same central value, so the systematic error is overstated and the statistical error understated.
  This excess enters as uncorrelated noise (independent seed per momentum, iz and sigma), so its correlations
  between momenta are lost in the omega^2 integral and in the sum over Z.
  Advantage: the smeared samples have total error `sqrt(averagese^2 + dsys^2) = Dtot`, exactly eq. (99).
- Paper's alternative: `dsys = sqrt(sum_k w_k (x_k - xbar)^2)`, the second term of eq. (99) (the model spread only).
  Correct label and the statistical part keeps all bootstrap correlations, but the smeared samples then have
  `sqrt(averagese^2 + dsys^2) < Dtot`, i.e. a smaller (less conservative) total error than eq. (99), and the
  `dtot` column no longer matches the spread of the `_cont_*` samples.
- Middle way: report the second term of eq. (99) as `dsys` in the tables but smear the samples with
  `sqrt(Dtot^2 - averagese^2)`, so that the total still equals eq. (99).
- In all variants the weights are not resampled per bootstrap sample, so `averagese` ignores their fluctuation.

## 11. Ordering-independent indexing (added 1 Dec 2026)

Places that relied on the order of the input instead of its values, now fixed:

| Where | Before | Now |
|---|---|---|
| `contlim_results` (helpers) | finest point `y[length(y)]`, finest point of the linear fit `y[max(which(mask))]` | `y[which.min(x)]` and the smallest `x = a^2` among the points of the linear fit; `x` is a new argument |
| `contlim_models`, `linear3_model` (helpers) | masks hard-coded for the order B, C, D, E | built from `rank(x)`: the k finest spacings and the three coarsest spacings, for any order; they take `x = a^2` instead of the number of spacings |
| `integral_modular_CSI/SCI/SIC.R` | spectrum taken from the table rows in file order, while `xval` and the samples are in the order of the momenta | one value per momentum and Z selected with `pick_one` (stops on missing or duplicate rows), in the order of `THETAS`; also for the sum over Z |
| `integrate_spectrum` (helpers) | — | checks that `xval` is strictly increasing and that `yval` and the sample columns match it |
| `sigma_modular_SCI.R` | table rows used in file order next to bootstrap columns in ieps order | tables sorted by (iz, ieps) and checked against the number of σ in the bootstrap arrays |
| `finitevolume_modular.R` | B96 as `y[3]` | `y[which.max(Lfm)]` |
| `contlim_modular_SIC.R` | `tab$int[tab$iz==iz]` | `pick_one`, so a duplicated row stops instead of giving a vector |

Already robust: the σ → 0 scripts take the smallest-σ point with `which.min(fit$x)`, `contlim_modular_CSI/SCI.R` select
by `ieps`/`theta` value, `sigma_modular_CSI.R` matches samples by name. The momenta are defined once as `THETAS` in
`analysis_helpers.R` (used by `omega2_grid` and all scripts).

Test: DG chains with and without `--fse` give bit-identical results to before; the continuum results of
`contlim_results` are identical (to 1e-13) for all tested permutations of the four spacings.

## 12. File names of the HLT results: `chosen_<kernel>` (added 1 Dec 2026)

All scripts that read the chosen HLT results now expect `<modeprefix>chosen_<kernel>_BJnu_m<mass>_<momentum>_ik0...`,
i.e. `chosen_sigmoid_BJnu...` and `chosen_erf_BJnu...` (before: `chosen_BJnu...` for sigmoid, `chosen_erf_BJnu...` for erf).
The stem is built in one place, `chosen_stem(mode, kernel)` in `analysis_helpers.R`, and used by
`contlim_modular_CSI.R`, `sigma_modular_SCI.R`, `finitevolume_modular.R` and `addFV_modular.R`; the last two also write
the results at L* and the `_FV` files with this pattern. `plot_rfacts_chosen.R` (names given with `-i`/`-b`) and
`split_combined_rfact_tables.R` (writes `rfact_...` tables) do not build these names and are unchanged.
Existing HLT result files named `chosen_BJnu...` have to be renamed (or rewritten with `-b`) to `chosen_sigmoid_BJnu...`.
Test: DG chains with and without `--fse` on renamed inputs give bit-identical results; DM2 reads `_DM2chosen_sigmoid_BJnu...`.
