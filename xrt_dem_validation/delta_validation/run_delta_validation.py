"""
Score DEMs with Delta (Reeves & Weber draft, Eq. 3), one row per DEM per solver.

For each DEM and each solver (XRTpy, IDL):

1. load the truth, the solver's base DEM, and its MC rows 1..N
2. sigma per bin  = median absolute deviation of the MC rows
3. band           = bins where the base DEM gives >= 2% of the modeled
                    signal in at least one filter. K is XRTpy's own
                    forward matrix, used for both solvers (same filters).
4. Delta          = (1/n_temp) * sqrt( sum_band (DEM_true - DEM_calc)^2 / sigma^2 )

A DEM that cannot be scored is NOT dropped: its row gets Delta = NaN and
the reason in ``status``. Each solver is scored only for DEMs that have a
truth file, a base file, and an MC file.

Output:

    data/delta_results/delta_results.csv

Usage from ``xrt_dem_validation/``:

    python delta_validation/run_delta_validation.py              # all DEMs
    python delta_validation/run_delta_validation.py --dem 0 64 159
"""

import argparse
import csv
import re
from collections import Counter

import numpy as np
from delta_inputs import (
    DATA_DIR,
    IDL_BASE_DIR,
    IDL_BASE_PATTERN,
    IDL_MC_DIR,
    IDL_MC_PATTERN,
    TRUE_DEM_DIR,
    TRUE_DEM_PATTERN,
    XRTPY_BASE_DIR,
    XRTPY_BASE_PATTERN,
    XRTPY_MC_DIR,
    XRTPY_MC_PATTERN,
    build_forward_matrix,
    forward_check_dex,
    load_idl_base,
    load_idl_mc,
    load_true_dem,
    load_xrtpy_base,
    load_xrtpy_mc,
)
from delta_metric import (
    compute_delta,
    contribution_band,
    count_flat_runs,
    sigma_from_mc,
)

OUT_CSV = DATA_DIR / "delta_results" / "delta_results.csv"

# solver name -> (base loader, MC loader, [(folder, pattern), ...] it needs)
SOLVERS = {
    "xrtpy": (
        load_xrtpy_base,
        load_xrtpy_mc,
        [(XRTPY_BASE_DIR, XRTPY_BASE_PATTERN), (XRTPY_MC_DIR, XRTPY_MC_PATTERN)],
    ),
    "idl": (
        load_idl_base,
        load_idl_mc,
        [(IDL_BASE_DIR, IDL_BASE_PATTERN), (IDL_MC_DIR, IDL_MC_PATTERN)],
    ),
}

COLUMNS = [
    "dem_id",
    "solver",
    "delta",
    "n_temp",
    "chisq_obs",
    "n_mc_used",
    "n_mc_flat",
    "band_logT",
    "worst_bin_logT",
    "worst_bin_share",
    "base_flat",
    "forward_check_dex",
    "status",
]


def find_dem_ids(folder, pattern):
    """Sorted DEM indices with a file matching ``pattern`` (e.g. "DEM_{n}.txt")."""
    regex = re.compile(re.escape(pattern).replace(r"\{n\}", r"(\d+)") + "$")
    ids = []
    for path in folder.glob(pattern.format(n="*")):
        match = regex.match(path.name)
        if match:
            ids.append(int(match.group(1)))
    return sorted(ids)


def score_loaded(dem_id, solver, truth, base, mc_dems, K, K_filters, threshold=0.02):
    """
    Score one DEM for one solver from already-loaded data.

    Returns one result row (a dict with the keys in COLUMNS). Kept separate
    from file loading so it can be tested with small fake inputs.
    """
    row = {
        "dem_id": dem_id,
        "solver": solver,
        "delta": np.nan,
        "n_temp": 0,
        "chisq_obs": base["chisq"],
        "n_mc_used": 0,
        "n_mc_flat": count_flat_runs(mc_dems),
        "band_logT": "",
        "worst_bin_logT": np.nan,
        "worst_bin_share": np.nan,
        "base_flat": count_flat_runs(np.atleast_2d(base["dem"])) == 1,
        "forward_check_dex": np.nan,
        "status": "ok",
    }

    # Checks before scoring: same filters as K, same grid as the truth
    if base["filters"] != K_filters:
        row["status"] = "filters differ from K"
        return row
    if not np.allclose(truth["logT"], base["logT"], atol=1e-5):
        row["status"] = "truth and solver logT grids differ"
        return row
    if not np.all(np.isfinite(base["dem"])):
        row["status"] = "base DEM not finite (failed solve)"
        return row

    row["forward_check_dex"] = forward_check_dex(
        K, base["dem"], base["modeled_intensities"]
    )

    try:
        sigma, row["n_mc_used"] = sigma_from_mc(mc_dems)
        band = contribution_band(base["dem"], K, threshold)
        row["delta"], row["n_temp"] = compute_delta(
            truth["dem"], base["dem"], sigma, band
        )
    except ValueError as err:
        row["status"] = str(err)
        return row

    if row["n_temp"] == 0:
        row["status"] = "empty band"
        return row

    row["band_logT"] = " ".join(f"{t:.1f}" for t in base["logT"][band])

    # Which band bin adds the most to the sum, and what share of the sum?
    terms = np.zeros(band.shape)
    terms[band] = ((truth["dem"][band] - base["dem"][band]) / sigma[band]) ** 2
    if terms.sum() > 0:
        worst = int(np.argmax(terms))
        row["worst_bin_logT"] = round(float(base["logT"][worst]), 1)
        row["worst_bin_share"] = float(terms[worst] / terms.sum())
    return row


def score_one(dem_id, solver, K, K_filters, threshold=0.02):
    """Load one DEM's files for one solver, then score it."""
    load_base, load_mc, _ = SOLVERS[solver]
    truth = load_true_dem(dem_id)
    base = load_base(dem_id)
    mc = load_mc(dem_id)
    return score_loaded(
        dem_id, solver, truth, base, mc["mc_dems"], K, K_filters, threshold
    )


def available_ids(solver, requested=None):
    """DEM ids that have truth + base + MC files for this solver."""
    needs = [(TRUE_DEM_DIR, TRUE_DEM_PATTERN), *SOLVERS[solver][2]]
    ids = set.intersection(*(set(find_dem_ids(f, p)) for f, p in needs))
    if requested is not None:
        missing = sorted(set(requested) - ids)
        if missing:
            print(f"  {solver}: requested but missing files: {missing}")
        ids &= set(requested)
    return sorted(ids)


def write_csv(rows, path=OUT_CSV):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def print_summary(rows):
    for solver in SOLVERS:
        mine = [r for r in rows if r["solver"] == solver]
        if not mine:
            continue
        print(f"\n{solver}: {len(mine)} DEMs")
        for status, count in Counter(r["status"] for r in mine).most_common():
            print(f"  {count:4d}  {status}")
        print(f"  {sum(r['base_flat'] for r in mine):4d}  base DEM flat")
        n_flat = sum(r["n_mc_flat"] for r in mine)
        print(f"  {n_flat:6d}  flat MC runs (kept in sigma, as written)")
        scored = [r for r in mine if np.isfinite(r["delta"])]
        if scored:
            deltas = np.array([r["delta"] for r in scored])
            shares = np.array([r["worst_bin_share"] for r in scored])
            print(
                f"  Delta: median {np.median(deltas):.3g}, "
                f"min {deltas.min():.3g}, max {deltas.max():.3g}"
            )
            print(
                f"  one bin >= 90% of the sum in {np.sum(shares >= 0.9)} "
                f"of {len(scored)} scored DEMs"
            )


def main():
    parser = argparse.ArgumentParser(description="Score DEMs with Delta.")
    parser.add_argument("--dem", type=int, nargs="+", help="default: all DEMs")
    args = parser.parse_args()

    ids = {solver: available_ids(solver, args.dem) for solver in SOLVERS}
    for solver, solver_ids in ids.items():
        print(f"{solver}: {len(solver_ids)} DEMs with truth + base + MC files")
    if not ids["xrtpy"]:
        raise SystemExit("No XRTpy base file found; it is needed to build K.")

    # Build K once, from the first XRTpy DEM's filters and grid.
    first = load_xrtpy_base(ids["xrtpy"][0])
    K_filters = first["filters"]
    K = build_forward_matrix(K_filters, first["logT"])

    rows = [
        score_one(dem_id, solver, K, K_filters)
        for solver, solver_ids in ids.items()
        for dem_id in solver_ids
    ]

    write_csv(rows)
    print_summary(rows)
    print(f"\nWrote {len(rows)} rows to {OUT_CSV}")


if __name__ == "__main__":
    main()
