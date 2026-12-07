# Analysis chain (CSI / SCI / SIC): bugs found, possible causes, fixes

Status: 7 Dec 2026. Sections 1–13 document the state up to 7 Dec 2026 (morning). **Section 14 (review of 7 Dec 2026)
replaces the file and folder names of sections 4, 9, 12 and 13**: all result files after the HLT step now follow one
naming scheme with an error tag, the SCI/SIC folders use the long ensemble names, `meantable_file`, `short_ensembles`
and `contlim_choice` no longer exist (full list of removed and changed options and functions in 14.6).
Rerun everything after the HLT step.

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

## 4. New options and file names (superseded by section 14)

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

## 9. Finite-size switch `--fse` and common helper file (added 30 Nov 2026, evening; folder names superseded by section 14)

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

## 13. Means and samples from the same run, zero-mean systematic noise (added 7 Dec 2026; `meantable_file` replaced in section 14)

See `open_checks_mean_vs_error.md` (status section) for details.

- `meantable_file(base, error)`: mean-value tables of HLT results are taken for the error string, falling back to the
  error string without its last part (`stat_HLT_FV` → `stat_HLT`, `stat` → untagged); otherwise the run stops.
  Fixes the L* case where `stat_HLT` samples were combined with the `stat` central values.
  `plot_rfacts_chosen.R` writes `<basename>_stat.csv` and `<basename>_stat_HLT.csv`.
- `check_boot_mean`: stops if a central value and the mean of its bootstrap samples differ by more than 1 %
  (`MEANTOL`), at every place where values and samples are read together.
- `sysnoise` subtracts the sample mean of the drawn noise, so adding a systematic error leaves the mean of the samples
  exactly unchanged (before: shift ≈ dsys/√nboot). Changes all smeared samples; rerun the chain.

Test: DG chains with and without `--fse`: central values and unsmeared samples unchanged; smeared samples have exactly
the mean of the unsmeared ones and the same standard deviation as before; a table changed by 5 % at one point stops
`sigma_modular_SCI.R` with the point named; `stat_FV` with neither `_stat_FV.csv` nor `_stat.csv` stops listing both.

## 14. Review of 7 Dec 2026: error propagation, file names, robustness

Independent review of all 13 R files (done without reading this file or `open_checks_mean_vs_error.md` first),
then fixes agreed with the user. Changed: `analysis_helpers.R`, `finitevolume_modular.R`, `addFV_modular.R`,
`sigma_modular_SCI/CSI.R`, `contlim_modular_SCI/SIC/CSI.R`, `integral_modular_SCI/SIC/CSI.R`.
Unchanged: `plot_rfacts_chosen.R`, `split_combined_rfact_tables.R` (HLT layout kept).

### 14.1 Mean vs error: summary of the checks (from `open_checks_mean_vs_error.md`, updated)

- Done before 7 Dec (section 13): mean-value tables per error tag, `check_boot_mean` wherever a value and its samples
  are read together, zero-mean `sysnoise`, Delta_L in `addFV_modular.R` confirmed zero-mean.
- New on 7 Dec:
  - The fallback of `meantable_file` is gone; `hlt_meantable(base, tag)` takes exactly `<base>_<tag>.csv`.
    `finitevolume_modular.R` and `addFV_modular.R` now also write the `_<tag>_FV.csv` tables, so every bootstrap
    file has its own table. After the HLT step, every step writes its table under both output tags (identical
    central values), so means and samples are always read from files of the same tag.
  - `check_boot_mean` now also stops on non-finite central values or bootstrap means. Before, NA passed silently
    because `which()` drops NA (`colMeans(..., na.rm=TRUE)` of an all-NA column is NaN).
  - The tolerance is now in units of the bootstrap error instead of relative to the central value (R11).
- Still open: `addsyshltDGarray` not inspected; old implementations not checked.

### 14.2 Issues found and fixed

| # | Issue | Effect | Fix |
|---|---|---|---|
| R1 | Every step wrote its result with and without its systematic (`_smear`, `cont_*`, `_int`), but the next step always read the version without it. The σ systematic could only be picked up in SCI/SIC through the accidental `-e stat_smear`; in CSI not at all (`stat_lin3_smear` written, `stat_smear_lin3` built by the reader); the continuum systematic never in SCI/CSI (`cont_` sits after the nsp field). | Final SCI and CSI results contained only the integration systematic, SIC the integration and continuum systematic; the σ → 0 systematic was in none. The three orderings had different error budgets. | New naming scheme (14.3) with the error tag as the only field that carries errors; every step reads exactly the `-e` tag and writes under the tag and the tag plus its own component. |
| R2 | A failed linear continuum fit returned the placeholder `t0 = 0, se = 0, t = 0`, which `contlim_results` used without checking `failed`. | ρ = 0 ± 0 passed on (with `lin3` as default) with only a warning. | Placeholder is NA; `contlim_aic_average` averages only successful fits; NA linear result without calling `rnorm` with sd = NA; `check_boot_mean` stops on non-finite values in the next script. |
| R3 | Same contlim `clin3` result from `-n 3` and `-n 4` runs used parametric a² samples of 3 or 4 spacings. | `clin3` could differ slightly between the two runs (depends on how `parametric.bootstrap` fills the matrix). | `afm2_bootsamples`: always draws all four spacings and cuts. |
| R4 | `contlim_modular_SCI.R` and `contlim_modular_CSI.R` selected table rows with `tab$rho[...]` (also `eps`, `mass` in CSI). | A missing or duplicated row (e.g. skipped by `plot_rfacts_chosen.R`) gave a list/matrix and an unclear error. | `pick_one` with a new `label` argument naming ensemble, momentum, iz, σ; `sigma_modular_CSI.R` stops on duplicated σ entries. |
| R5 | SCI/SIC folders used short names (B64, BLstar, C80, …) while the rest of the chain used long names; no check that `--folder` matched `--ensemble`. | Wrong ensemble folder possible without error. | Long names everywhere (`hlt_ensembles`); `short_ensembles` removed; `sigma_modular_SCI.R` stops if `--folder` does not end in `--ensemble`, `integral_modular_SIC.R` if no path component equals it. Rename existing folders. |
| R6 | Default paths did not match along the chain: `contlim_SIC` read `analyse/tables` but results were in `analyse/tables_fourlatticespacings`; the contlim scripts wrote to a folder literally named `-1` without `-p`; `addFV` missed the Δ_L file if `finitevolume` ran with `-p`. | Runs failed or wrote to unexpected places with default options. | `--plotfolder` defaults to `--folder` in every script; `sigma_SCI` writes `<folder>/tables_fourlatticespacings`, the contlim scripts read `tables_fourlatticespacings` by default; `addFV` looks for Δ_L in its `--folder` (the default of `finitevolume`); `--fvensemble` removed. |
| R7 | `cont.csv` written with row names. | Inconsistent tables (readable, since all readers use `header=T`). | `row.names=FALSE` everywhere. |
| R8 | σ fit files named `..._sigma_sigmoid_...` contained all fits; integral `_all.RDS` bundled three rules. | Misleading names. | `..._sigmafits_..._th<θ>_iz<iz>_err_<tag>.RDS`; one file per integration rule. |
| R9 | `-w` meant AIC weights in `sigma_CSI` but the rule pair of the integration systematic in `integral_CSI`; external runs of `integral_CSI` overwrote the normal output. | Wrong file passed silently (fractional indices). | `integral_CSI` uses `-x/--sysindexlist`; external choices get `-ext` tokens (`saic-ext`, `iavg-ext`). |
| R10 | `THETAS` and the hard-coded 11 grid points of the integral scripts can diverge. | 5 momenta would be silently recycled into 10 columns. | Warning in `omega2_grid` if `THETAS` has ≠ 10 different values (hard-coded `11` still there, see 14.4). |
| R11 | `check_boot_mean` compared central value and bootstrap mean relative to the central value (1 %). | Spurious stops for values compatible with zero; far too loose for precise values (1 % can be many errors). | Stops if \|bootstrap mean − central value\| > max(`MEANTOL`, `MEANTOL_NSIGMA`/√nboot) bootstrap standard deviations (0.1 and 5; 0.158 sd at the default nboot = 1000, 0.35 sd at 200), plus rounding (√ε relative); also stops on a non-finite bootstrap error. The bootstrap mean scatters around the central value by ≈ sd/√nboot, so a fixed 0.1 sd would stop by chance in ≈ 0.05 % of the checks at nboot = 1000 (a few per full run) and in 15 % at nboot = 200; with the nboot term chance stops are at the 5σ level (none in 3000 simulated checks). One warning per call lists all values with a difference above max(`MEANWARN`, `MEANWARN_NSIGMA`/√nboot) sd (0.1 and 3; 0.1 sd at nboot = 1000, 0.21 sd at 200) as a sign of bootstrap bias; by chance alone this happens in ≈ 0.1–0.3 % of the checks (simulated for nboot = 200, 500, 1000). A fixed 0.05 sd was tried first and rejected: it warned by chance in 11 % of the checks at nboot = 1000. The σ-matching tolerances (O6) are unchanged. |

### 14.3 File-name scheme (clean break, rerun everything after the HLT step)

```
<mode>_<chain>_<step>_<choices>_m<bmass>[_<extra>]_err_<errtag>.<RDS|csv|pdf>
```

- **errtag**: `stat` followed by any of `HLT`, `FV`, `sig` (σ → 0), `cont` (continuum), `int` (integration), always in
  this order (`check_errtag`, `add_errcomp`). The same tag means the same error budget in all chains; the complete
  budget is `stat_HLT_FV_sig_cont_int`.
- **choices** (chain order): `k<kernel>` (HLT kernel), `s<method>` (`ssigmoid`, `serf`, `scomb`, `saic`),
  `c<extrapolation>` (`caic4`, `caic3`, `clin3`), `i<rule>` (`ispline`, `itrap`, `isimpson`, `iavg`); `-ext` for external
  weights or rule choices. The contlim scripts always write `caic<n>` and `clin3`.
- Each script checks that `-e` only contains components its upstream steps provide, and writes under `-e` and
  `-e` plus its own component (tables identical). The integration systematic exists only for `iavg`.
- HLT files keep `<stem>_m<m>_<th>_ik0_boots_err_<tag>.RDS` / `..._ik0_<tag>.csv`; `finitevolume`/`addFV` add `FV`.

| Chain | Steps (options) | Final file with all errors |
|---|---|---|
| SCI | `sigma_SCI` (per ensemble) → `contlim_SCI -e .._sig` → `integral_SCI -e .._sig_cont -c ..` | `<mode>_SCI_integral_saic_caic4_iavg_m1_err_stat_HLT_FV_sig_cont_int` |
| SIC | `sigma_SCI` → `integral_SIC -e .._sig` (per ensemble) → `contlim_SIC -e .._sig_int -i avg` | `<mode>_SIC_contlim_saic_iavg_caic4_m1_err_stat_HLT_FV_sig_cont_int` |
| CSI | `contlim_CSI` (per kernel, momentum) → `sigma_CSI -e .._cont -c ..` → `integral_CSI -e .._sig_cont` | `<mode>_CSI_integral_caic4_saic_iavg_m1_err_stat_HLT_FV_sig_cont_int` |

### 14.4 Found but not changed (open)

| # | Issue | Comment |
|---|---|---|
| O1 | Systematic noise is drawn independently per σ, momentum, kernel and iz. | Treated like statistical scatter in the σ fit; partly cancels (≈ 1/√N) in the ω² integral and the sum over Z, so the integrated systematic is underestimated. Δ_L is correlated across spacings but not across kernels or σ. Related to section 10. |
| O2 | All fits use an uncorrelated χ² (no covariance matrix). | Bootstrap errors fine, but χ², AIC weights and pulls are not reliable for correlated σ points / kernels. The σ-step AIC also compares fits on different data sets (n, n, 2n points). |
| O3 | Integration: `simpson()` on the non-uniform ω² grid; `splineintegral(... lowerlimit=upperbound ...)`; ≈ 10 % of the ω² range (0.9025–1 ω_max²) extrapolated with `continue=T`; masses picked as `M_F[bmass]` (row index). | Check `christianesfunctions` and the row order of `masseslimit*.csv`. |
| O4 | `plot(fit, rep=TRUE)` in `plot_contlim` and the σ scripts, while `finitevolume_modular.R` says this passes `rep` twice with the installed hadron. | Either the comment is outdated or these plots fail. |
| O5 | `sigmapowers` to be checked against arXiv:2605.14652; ≥ 4 σ per kernel needed for dof > 0; `xerf = sigma/2.5` only relabels the axis; `ylim = range(...)*c(0.9, 1.2)` breaks for negative values. | |
| O6 | σ matching tolerances differ: 1e-3 (`finitevolume`), 1 % of the B value (`addFV`), `sd < 1 %` of the mean (`contlim_CSI`). | |
| O7 | Default `lin3` never uses E112; continuum limit at fixed θ assumes the same physical momentum on all ensembles (mistuned M_F/M_I shift it); L* = 5.5 fm vs 5.455–5.479 fm. | Physics choices. |
| O8 | `split_combined_rfact_tables.R` knows only {B64, C80, D96} or all six ensembles; hard-coded `HADRON_LIB` and `~/Documents/...`. | |
| O9 | `sigma_modular_SCI.R` and `sigma_modular_CSI.R` share ≈ 80 lines of fit/AIC/pull code. | Candidate for `analysis_helpers.R`. |
| O10 | Δ_L, FV plots and tables now go to `--folder` of `finitevolume` by default; their names contain mode, kernel, mass, momentum and error tag but not the HLT subfolder. | Two HLT subfolders with otherwise equal options overwrite each other's Δ_L; pass `-p` (and `-d` to `addFV`) in that case. |
| O11 | Hard-coded `11` / `2:11` in the integral scripts. | Replace by `length(THETAS) + 1`. |
| O12 | Comment in `plot_rfacts_chosen.R` still refers to `meantable_file`. | Now `hlt_meantable`. |

### 14.5 Test

R 4 installed in a sandbox; stand-ins for `hadron` (`bootstrap.nlsfit` as weighted least squares with y errors only,
`parametric.bootstrap`, plot stubs) and `christianesfunctions` (trapezoidal rule, spline/Simpson as ±0.1 %).
Synthetic HLT input for B48, B64, B96, C80, D96, E112, both kernels, 10 momenta, 5 σ, DG, 30 samples, tags `stat` and
`stat_HLT`. Run with `--fse -e stat_HLT`: `finitevolume` + `addFV` for all momenta and kernels, then SCI, SIC and CSI
to the end with `aic4`, plus `lin3`, `-i trap`, `-w` (external σ weights) and `-x` (external rule choice).
All file hand-overs work with default sub-folders; the final results of SCI, SIC and CSI agree in the central
values (e.g. sum over Z 1.11626 / 1.11626 / 1.11624); the `_int` samples have a larger spread than those without.
Unit checks: tag validation and ordering, a failed linear fit gives NA and stops `check_boot_mean`, the AIC average
ignores a failed model (weight 0). A σ table of another method put in place of the chosen one stops
`contlim_modular_SCI.R`, `integral_modular_SIC.R` and `integral_modular_CSI.R` (also with `-k aic-ext`).
Not tested: the real `hadron` and `christianesfunctions` functions.

### 14.6 Removed, renamed and changed options and functions

Compared with the versions of the morning of 7 Dec 2026. Job scripts that pass a removed option now stop with
optparse's "unknown option" error.

**Options**

| Script | Before | Now | Why |
|---|---|---|---|
| `contlim_modular_SCI.R` | `-t/--momentum` (default `th2`) | removed | never read: the script always loops over all `THETAS`; the momentum is in the `theta` column and the list keys |
| `addFV_modular.R` | `-v/--fvensemble` (default `cB211.07.Lstar`) | removed | only used to build the default Δ_L path; Δ_L is now looked for in `--folder` (default `--plotfolder` of `finitevolume`); use `-d` for another location |
| `integral_modular_CSI.R` | `-w/--weightlist` (rule pair of the integration systematic) | `-x/--sysindexlist` | `-w` meant something else in `sigma_modular_CSI.R`; output token `iavg-ext` instead of overwriting |
| `integral_modular_CSI.R` | `-e <err>_ext` for results of `sigma_CSI` with external weights | `-k <method>-ext` (e.g. `aic-ext`) | the choice belongs in the token, not in the error tag |
| `contlim_modular_SIC.R` | `-i spline\|trapezoidal\|simpson\|average\|averagewithsyserr` (default `averagewithsyserr`) | `-i spline\|trap\|simpson\|avg` (default `avg`) | the integration systematic is selected with `-e <tag>_int` (only for `avg`); the check "select it with `-i`, not `-e`" is gone |
| `finitevolume_modular.R`, `addFV_modular.R` | `-e` accepted a leading underscore (`_stat`) | not accepted (stops with the tag rules) | all scripts validate the tag with `check_errtag`; restore the `sub("^_", "", ...)` line if job scripts use `_stat` |
| all scripts after the HLT step | `-e` free string with suffixes such as `_smear`, `_int`, contlim choice | `-e` tag `stat[_HLT][_FV][_sig][_cont][_int]`, only components the upstream steps provide | see 14.3 |
| `contlim_modular_SCI/SIC/CSI.R`, `sigma_modular_CSI.R`, `integral_modular_SCI/CSI.R` | `--plotfolder -1` not replaced in the contlim scripts (wrote to a folder `-1`) | `--plotfolder` defaults to `--folder`; `--folder` must be set | R6 |
| `finitevolume_modular.R` | `--plotfolder` default: output folder of the L* results | `--folder` | R6 (see O10) |
| `contlim_modular_SCI.R` | `-s` default `analyse/tables_fourlatticespacings` | `tables_fourlatticespacings` | matches the default output of `sigma_modular_SCI.R` |
| `contlim_modular_SIC.R` | `-s` default `analyse/tables` | `tables_fourlatticespacings` | matches the output of `integral_modular_SIC.R` |
| `sigma_modular_SCI.R` | `--plotfolder` default `--folder` | unchanged (briefly `<folder>/analyse` during the review, reverted) | |
| `contlim_modular_SCI/SIC.R`, `integral_modular_SCI/SIC.R` | `-k` any string | checked against `sigmoid, erf, comb, aic` | |
| `contlim_modular_CSI.R` | `-k` any string | checked against `sigmoid, erf` | |
| `sigma_modular_SCI.R`, `integral_modular_SIC.R` | `--folder` and `--ensemble` independent | `--folder` must end in (SCI) / contain (SIC) the long ensemble name | R5 |

**Filters and checks on the σ method**

The σ results are now one table per method (`save_sigma` writes only the rows with `kernel == method`), so the old
row filters on the `kernel` column select nothing any more. They were replaced by a check that stops if the table
read contains rows of another method (e.g. a wrongly copied or renamed file).

| Script | Before | Now |
|---|---|---|
| `contlim_modular_SCI.R` | `tables <- lapply(tables, function(tab) tab[tab$kernel==opt$kernel, ])` | stop if any row of a table has `kernel != opt$kernel` |
| `integral_modular_SIC.R` | `res <- res[res$kernel==opt$kernel, ]` and `res$kernel==opt$kernel` inside both `pick_one` calls | stop if any row has `kernel != opt$kernel`; the `pick_one` conditions select by mass, iz and theta |
| `integral_modular_CSI.R` | same as `integral_modular_SIC.R` | stop if any row has `kernel != opt$kernel` without `-ext` (the column holds `aic`, the option may be `aic-ext`) |

**Functions in `analysis_helpers.R`**

| Before | Now | Why |
|---|---|---|
| `meantable_file(base, err)` (with fallback to the shorter tag) | `hlt_meantable(base, tag)` (exact file only) | every bootstrap file now has its own table |
| `short_ensembles(fse)` | removed; `hlt_ensembles(fse)` everywhere | long folder names (R5) |
| `contlim_choice(choice)` (nsp tag, result type, extrapolation of the old names) | `contlim_token(choice)` → `caic4`/`caic3`/`clin3` | the choice is the file-name token; same input check |
| `pick_one(tab, sel, col)` | `pick_one(tab, sel, col, label="")` | label in the error message |
| `do_contlim_fit` placeholder 0 | placeholder NA | R2 |
| `contlim_aic_average` over all fits | over successful fits only | R2 |
| `check_boot_mean` | also stops on non-finite values | 14.1 |
| `parametric.bootstrap(nboot, afm, dafm, 1234)^2` in each contlim script | `afm2_bootsamples(nboot, nspacings)` | R3 |
| — | new: `ERRCOMPONENTS`, `check_errtag`, `add_errcomp`, `result_name`, `read_result`, `integral_token`, `SIGMAMETHODS`, `INTTOKENS`, `INTTYPES`, `save_sigma`, `save_contlim`, `save_integrals` | naming scheme and common writers |

**Script-local functions and variables** (no effect on results)

| Script | Before | Now |
|---|---|---|
| `sigma_modular_CSI.R`, `integral_modular_SCI.R` | `clname()` | `inname()` (built with `result_name`) |
| `contlim_modular_SCI/SIC.R` | `tablefile()`, `integraltypes`, `additionalint`, `rdssuffix`, `tableintegral` | removed (one file per tag and rule, read with `read_result`) |
| `finitevolume_modular.R` | `outbase` | `fvname()` |
| `addFV_modular.R` | Δ_L path built inline | `fvname()` |
| `sigma_modular_SCI/CSI.R` | `newarray()` and 8 arrays `boots<method>[_sys]` | lists `boots`, `bootssys` indexed by method |
| `sigma_modular_SCI.R` | `res <- data.frame(ensemble=c(), mass=c(), ...)` | `ensemble=c()` removed: `data.frame()` drops `NULL` arguments, so `res` started with 0 columns either way and never had an `ensemble` column (the rows added by `rbind` have none); the written tables are unchanged |
| `integral_modular_CSI.R` | `weightlist`, `externalweights` | `sysindexlist`, `externalsysindex` |

**Output files no longer written**

| Before | Now |
|---|---|
| untagged `..._ik0.csv` at L* (`finitevolume`, `-e stat` run) | only `..._ik0_<tag>.csv` |
| `_smear.RDS/.csv` (σ), `cont_AIC.RDS`, `cont_linear.RDS`, `AIC.RDS`, `linear.RDS`, `cont.csv` (continuum), `_all.RDS`, `_int.RDS` (integral) | files of the scheme in 14.3 |
| `..._sigma_sigmoid_..._fits.RDS` | `..._sigmafits_..._th<θ>_iz<iz>_err_<tag>.RDS` |
| `..._CSI_sigma_aic_..._weightlist.RDS`, `..._CSI_integral_..._weightlist.RDS` | `..._CSI_sigmaweights_...`, `..._CSI_integralsysindex_...` |
