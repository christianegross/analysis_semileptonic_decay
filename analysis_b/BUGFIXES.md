# Bug fixes: continuum, sigma and integral scripts

This document summarizes the bugs and inconsistencies found in the CSI/SCI/SIC pipeline and the fixes applied.

## 1. Fourth lattice spacing was only supported in CSI

**Problem**

- `contlim_modular_CSI.R` already read `B64`, `C80`, `D96` and `E112` unconditionally.
- `contlim_modular_SCI.R` and `contlim_modular_SIC.R` only read `B64`, `C80`, `D96`.
- `sigma_modular_SCI.R` only knew the ensembles `B64`, `C80`, `D96`, so E112 could not be processed for SCI/SIC.

**Fix**

- Added `--nlattice 3|4` (default `3`) to all three continuum-limit scripts.
- Lattice lists, lattice spacings and bootstrap arrays are now built conditionally from the requested number of lattices.
- Added `cE211.044.112` and its lattice spacing `0.04892 fm` to `sigma_modular_SCI.R`.

## 2. Bootstrap dimensions were hardcoded

**Problem**

- Several arrays used `dim = c(..., 1000)` or `rnorm(1000, ...)`.
- Bootstrap samples from the data were not necessarily 1000, so dimensions could mismatch.
- Some bootstrap matrices were flattened with `unlist(sapply(...))`, destroying their matrix structure.

**Fix**

- Bootstrap dimensions are now derived from the data.
- Added warnings when `nboot != 1000`; the code then uses the actual `nboot`.
- Removed the incorrect `unlist()` calls in `sigma_modular_CSI.R` and `integral_modular_SCI.R`.

**Assumption:** the requested warning condition `nboot != 100` was interpreted as `nboot != 1000`, since the existing pipeline uses 1000 bootstrap samples.

## 3. Hardcoded `iz` range ignored `zmax`

**Problem**

- `sigma_modular_CSI.R` and `sigma_modular_SCI.R` hardcoded `for(iz in 0:2)` and arrays with first dimension `3`.
- This broke `--mode DM` (`zmax = 3`) and `--mode DM2` (`zmax = 4`).

**Fix**

- Replaced hardcoded `0:2` loops and `3`-sized array dimensions with `0:zmax` and `zmax + 1`.
- Default mode remains `DG` with `zmax = 2`.

## 4. AIC result was silently discarded downstream

**Problem**

- `sigma_modular_CSI.R` always selected `extrapolation == "linear"` and read `_linear.RDS`.
- `integral_modular_SCI.R` did the same.
- Therefore the new AIC continuum-limit result would never propagate to the final CSI/SCI result.

**Fix**

- Added a downstream switch:

  ```text
  --contlimtype linear3|aic3|aic4
  ```

  to `sigma_modular_CSI.R` and `integral_modular_SCI.R`, defaulting to `linear3`.

- The switch now selects the matching table row and RDS file:
  - `linear3` -> `extrapolation="linear"`, `_linear.RDS`
  - `aic3` -> `extrapolation="aic3"`, `_AIC3.RDS`
  - `aic4` -> `extrapolation="aic4"`, `_AIC4.RDS`

For SIC the continuum limit is the final step, so all three variants are written and can be selected by table row or filename.

## 5. Inconsistent AIC model sets

**Problem**

- `contlim_modular_CSI.R` used four fits.
- `contlim_modular_SCI.R` and `contlim_modular_SIC.R` used only two fits.
- There was no definition of what to do when only three lattices were available.

**Fix**

For three lattices the scripts now produce:

- `linear3`: linear in \(a^2\) through the three coarsest lattices,
- `aic3`: two-fit AIC using the linear fit of the three coarsest and a constant fit to the two finest.

For four lattices the scripts additionally produce `aic4` with:

1. quadratic in \(a^2\) through all four lattices,
2. linear in \(a^2\) through all four lattices,
3. linear in \(a^2\) through the three finest lattices,
4. constant fit to the two finest lattices.

The linear result is always a fit linear in \(a^2\) through the three coarsest lattice spacings.

## 6. Inconsistent result and error naming

**Problem**

- Result columns were sometimes called `DG`/`dDG`.
- Pull factor columns were sometimes called `pulls`.
- Smearing variables used inconsistent names.

**Fix**

- Result columns are now `rho` and `drho`.
- Pull factor columns are now `pull`.
- The smearing variable and table columns use `sigma`.
- All downstream readers were updated accordingly.

## 7. SCI/SIC output schema mismatch

**Problem**

- `integral_modular_SIC.R` wrote a column named `pulls`, while the other scripts used `pull`.
- `integral_modular_SCI.R` and `integral_modular_SIC.R` contained a duplicated trapezoidal term in the unused `dtot` calculation.

**Fix**

- Renamed the SIC column to `pull`.
- Corrected `dtot` to use the Simpson term in the last contribution.

## 8. Incorrect CSI plot labels and conditional plotting

**Problem**

- In `contlim_modular_CSI.R`, the quadratic fit was labelled “linear” and the linear fit was labelled “constant”.
- The linear fit was only plotted if the constant fit had succeeded.

**Fix**

- The continuum-limit plotting block was rewritten to match the new fit set.
- Plots now show the linear-three-coarsest fit and the applicable AIC result without relying on the constant-fit success flag.

## 9. New output names

The continuum-limit scripts now write the available result variants as:

- `_linear.RDS`
- `_AIC3.RDS`
- `_AIC4.RDS` (only when four lattices are used)
- `_cont_linear.RDS`
- `_cont_AIC3.RDS`
- `_cont_AIC4.RDS` (only when four lattices are used)
- `_cont.csv` with rows for `linear`, `aic3` and, if available, `aic4`

## Verification status

The changes were checked statically. R is not installed in the working environment, so the scripts were not executed.
