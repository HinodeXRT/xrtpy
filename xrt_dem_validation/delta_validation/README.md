# delta_validation

Computes the DEM goodness-of-fit parameter Δ (Reeves & Weber, draft, Eq. 3)
for the synthetic DEMs, for XRTpy and IDL:

```
Δ = (1 / n_temp) * sqrt( Σ (DEM_true − DEM_calc)² / σ² )
```

The sum runs over the "band" bins, and n_temp is the number of band bins.

## Definitions

- **DEM_calc**: the solver's base DEM (XRTpy base file, IDL `_base.sav`).
- **σ**: median absolute deviation of the solver's Monte Carlo DEMs
  (rows 1–N) in each bin, in linear DEM space. MC runs with inf/NaN are
  dropped.
- **Band**: bins that give at least 2% of the modeled signal in at least
  one filter, computed from the solver's own DEM with
  K = R(T)·T·dlnT from `XRTDEMIterative`.
- A DEM that cannot be scored (for example σ = 0 in the band, or a
  non-finite base DEM) gets Δ = NaN and a reason in `status`.

## Files

| File                      | Purpose                                                     |
| ------------------------- | ----------------------------------------------------------- |
| `delta_metric.py`         | Δ, σ, band, and flat-run count (no file I/O)                |
| `delta_inputs.py`         | Loaders for truth, XRTpy, and IDL files; forward matrix K   |
| `run_delta_validation.py` | Scores every DEM × solver → CSV                             |
| `plot_delta_checks.py`    | One figure per DEM: truth, base DEM, ±σ, band               |
| `plot_chisq_vs_delta.py`  | log χ²_obs vs log Δ per solver (R, slope); Δ_IDL vs Δ_XRTpy |
| `check_*.py`              | Tests (named `check_` so the main pytest run skips them)    |

## Run (from `xrt_dem_validation/`)

```
python delta_validation/run_delta_validation.py              # all DEMs
python delta_validation/run_delta_validation.py --dem 0 159  # selected DEMs
python delta_validation/plot_delta_checks.py --dem 0 159
python delta_validation/plot_chisq_vs_delta.py
```

Outputs:

- `data/delta_results/delta_results.csv` (rewritten on every run)
- `data/delta_results/delta_fit_summary.csv`, `delta_not_plotted.csv`
- `plots/delta_validation/`

## CSV columns (`delta_results.csv`)

| Column                              | Meaning                                                  |
| ----------------------------------- | -------------------------------------------------------- |
| `dem_id`, `solver`                  | DEM index; `xrtpy` or `idl`                              |
| `delta`, `n_temp`                   | Δ and the number of band bins                            |
| `chisq_obs`                         | χ² of the base solve                                     |
| `n_mc_used`                         | MC runs used for σ                                       |
| `n_mc_flat`                         | MC runs with the same value in every bin (included in σ) |
| `band_logT`                         | logT of the band bins                                    |
| `worst_bin_logT`, `worst_bin_share` | band bin contributing most to the sum, and its share     |
| `base_flat`                         | base DEM has the same value in every bin                 |
| `forward_check_dex`                 | max \|log10(K·DEM / saved modeled intensity)\|           |
| `status`                            | `ok`, or why Δ could not be computed                     |

## Tests

```
python -m pytest delta_validation/check_*.py -v
python -m ruff check delta_validation
```
