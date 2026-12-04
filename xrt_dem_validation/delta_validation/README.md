# delta_validation

Applies the DEM goodness-of-fit parameter Δ from Reeves & Weber (draft,
Eq. 3) to the 162 synthetic DEMs, for both XRTpy and IDL.

    Δ = (1 / n_temp) * sqrt( Σ (DEM_true − DEM_calc)² / σ² )

We use the paper's method, not its setup: our filter set, responses, and
MC count stay the same as the rest of the synthetic validation campaign.
Eq. 3 is applied exactly as written; diagnostics are recorded next to Δ
but never change it.

## Choices made

- Linear DEM space, as the equation is written.
- `n_temp` is outside the square root, as written. Each bin off by 1σ gives
  Δ = 1/√n_temp, not 1.
- σ = plain median absolute deviation of the MC runs in each bin (no 1.4826 factor).
- σ uses MC rows 1–N only. A run with any inf/NaN value is a failed solve
  and the whole run is dropped (not just the bad bins). The number of runs
  kept is reported (`n_mc_used`).
- Flat MC runs (stuck at the start or at the knot bound) are **kept** in σ,
  as Eq. 3 is written. They are counted and reported (`n_mc_flat`).
- "Flat" means max − min ≤ 10⁻⁶ × the value across all bins (not `==`,
  because IDL's stuck 1e22 carries tiny round-off between bins).
- σ = 0 inside the band is not divided by: the DEM is recorded with the
  reason in `status`.
- The base DEM comes from each solver's base file (XRTpy base runner,
  IDL `_base.sav`), never from MC row 0.
- The band is computed **per solver** from that solver's own DEM, not from
  the truth-based band in the intensity files. A bin is in the band if it
  gives **at least** 2% (`>=`) of the modeled signal in at least one filter.
  Contribution of bin j to filter f is DEM_j·K[f, j] / Σ_k DEM_k·K[f, k],
  with K = R(T)·T·dlnT built by the solver's own code (`pm_matrix` in
  dem_solver.py).
- IDL uses the same 14 filters in the same order, so the IDL band uses
  XRTpy's K. XRTpy's responses give 0.07–0.12 dex more signal than IDL's
  (thin filters most). A constant factor per filter cancels in the band
  fractions, so the band is barely affected; the offset is recorded per
  DEM (`forward_check_dex`).
- Bins are judged one at a time, so the band can have gaps.
- Nothing is dropped silently: every DEM gets a row.

## Files

| File | What it does |
|---|---|
| `delta_metric.py` | The math, no files: `compute_delta`, `sigma_from_mc`, `contribution_fractions`, `contribution_band`, `count_flat_runs` |
| `delta_inputs.py` | Loaders (truth, XRTpy `.npz`, IDL `.sav`), `build_forward_matrix`, `forward_check_dex` |
| `run_delta_validation.py` | Scores every DEM × solver → `data/delta_results/delta_results.csv` |
| `plot_delta_checks.py` | One figure per DEM: truth, base, MC median, ±σ, band, worst bin → `plots/delta_validation/dem_checks/` |
| `plot_chisq_vs_delta.py` | Step 6: log χ²_obs vs log Δ per solver (R, slope), Δ_IDL vs Δ_XRTpy, fit summary and not-plotted CSVs |
| `test_*.py` | Tests for the files above |

## Run (from `xrt_dem_validation/`)

    python delta_validation/run_delta_validation.py              # all DEMs
    python delta_validation/run_delta_validation.py --dem 0 159  # a few
    python delta_validation/plot_delta_checks.py --dem 0 64 103 159
    python delta_validation/plot_chisq_vs_delta.py

Every run of the run script rewrites the CSV. The plots read the CSV.

## CSV columns

| Column | Meaning |
|---|---|
| `dem_id`, `solver` | DEM index; `xrtpy` or `idl` |
| `delta`, `n_temp` | Δ and the number of band bins |
| `chisq_obs` | χ² of the base solve |
| `n_mc_used` | MC runs used for σ (finite runs) |
| `n_mc_flat` | of those, runs that are flat (never moved); kept in σ |
| `band_logT` | logT of the band bins |
| `worst_bin_logT`, `worst_bin_share` | the band bin that adds most to Σ, and its share |
| `base_flat` | base DEM is flat (a solve that never moved) |
| `forward_check_dex` | max \|log10(K @ DEM / saved model)\|: ≈ 0 for XRTpy; IDL response offset for IDL |
| `status` | `ok`, or why Δ could not be computed |

## Tests

    python -m pytest delta_validation -v
    python -m ruff check delta_validation
    python -m ruff format --check delta_validation

Use `python -m ...` so the tools come from the active environment.

## Steps

1. [x] `compute_delta()`
2. [x] σ per bin from the MC runs (`sigma_from_mc()`)
3. [x] 2% band per solver (`contribution_band()`)
4. [x] Run script: Δ for all 162 DEMs × {XRTpy, IDL} → CSV
5. [x] Check Δ visually on a few DEMs (`plot_delta_checks.py`)
6. [x] Figure 4-style plot: log χ²_obs vs log Δ, with R and slope
7. [ ] Later, after talking with Kathy: σ around the base or log-space Δ
   as a sensitivity check (separate step)

## Findings so far (Dec 2026)

| | XRTpy | IDL |
|---|---|---|
| Scored | 126 of 162 | 147 of 162 |
| Not scored | 36 base DEM not finite | 15 σ = 0 in band |
| Base DEM flat | 22 (at DEM = 10) | 19 (at DEM = 1e22) |
| Flat MC runs (kept) | 15,510 (~10%, at DEM = 10) | 38,067 (~23%, at DEM = 1e22) |
| Median Δ | 4.06 | 0.905 |
| One bin ≥ 90% of Σ | 53 of 126 | 20 of 147 |

- **σ ≈ MC median in linear space.** When MC values span many orders of
  magnitude, the MAD comes out close to the median itself.
- **Single bins can dominate Δ**, usually on a steep DEM edge where the
  base DEM is far above most MC runs (IDL DEM 0: bin 5.7 is 100% of Σ).
- **A flat base DEM is scored only where it has signal.** A flat DEM puts
  its signal at high T, so its band can miss the real plasma entirely
  (XRTpy DEM 0: Δ ≈ 1e-13 with χ² ≈ 95).
- **19 IDL base solves never moved** from the starting guess (flat 1e22,
  e.g. DEM 64, χ² ≈ 6e5). They are scored as written and flagged by
  `base_flat`.
- **σ = 0 in 15 IDL DEMs**: more than half of the MC runs are stuck at the
  starting guess (1e22); DEM 137 has all 1000 runs stuck.
- **Flat MC runs push σ** toward the stuck value. In DEM 159, IDL's σ bars
  at logT 7.5–7.7 reach zero while XRTpy's are small, so part of IDL's
  smaller Δ comes from wider σ, not only a closer fit. Read the two
  medians with that in mind.
- **XRTpy's responses give 17–30% more signal than IDL's** for the same
  date (thin filters most). Separate from Δ; worth a look with Kathy and Mark.

## Step 6: χ²_obs vs Δ (Dec 2026)

How DEMs appear on the plot:

- Scored, normal base DEM: filled marker, in both fits.
- Scored, FLAT base DEM: hollow marker. The fit is shown **with and
  without** them.
- Not scored (Δ = NaN) or χ² not finite: cannot go on log axes. Counted in
  the panel title and listed in `data/delta_results/delta_not_plotted.csv`.

R is the Pearson correlation of log10 χ² and log10 Δ; slope and intercept
come from a straight-line fit in log space.

| | Points | R | Slope |
|---|---|---|---|
| XRTpy, all plotted | 126 | +0.14 | +0.21 |
| XRTpy, normal base only | 104 | −0.08 | −0.22 |
| IDL, all plotted | 147 | +0.44 | +0.56 |
| IDL, normal base only | 140 | +0.52 | +0.82 |

- **XRTpy: no relation.** Normal-base χ² runs 5e-4 to ~30 (the intensities
  are reproduced well), but Δ spans ~1 to 1e4, plus two outliers (1e15,
  1e20). The 22 flat bases sit at χ² ≈ 1e4 with Δ anywhere from 1e-13 to 1e8.
- **IDL: a moderate rising trend** in the main cloud (χ² 0.003 to ~100).
  A few extreme points (e.g. χ² ≈ 4e9, Δ ≈ 3e19) carry much of the fit.
  Only 7 of IDL's 19 flat bases are plotted; the other 12 are among the
  15 σ = 0 DEMs (a stuck base usually comes with stuck MC runs).
- **Δ_IDL vs Δ_XRTpy** (114 DEMs scored by both): IDL smaller in 84,
  XRTpy smaller in 30. The points form a cross, not a diagonal: the extreme
  Δ values happen on **different DEMs** for each solver, so the breakdowns
  are solver-specific, not only a property of Eq. 3.
- Read the comparison with the earlier findings in mind: stuck MC runs
  widen σ (mostly IDL), and single-bin domination and flat bases distort Δ
  (mostly XRTpy). This is a result about Δ as written on this setup.
- Possible additions for the sensitivity step (not part of Eq. 3 as
  written): a rank correlation (Spearman), which a few extreme points
  cannot dominate.

Question for Kathy: for DEMs spanning many orders of magnitude, did you see
σ ≈ MC median in linear space, and did single edge bins dominate Δ?
