"""
Look at Delta by eye: one figure per DEM, one panel per solver.

Each panel shows (log10 DEM vs logT):

- red line        the true DEM
- solver line     the solver's base DEM (the DEM that Delta scores)
- dotted line     the median of the solver's MC runs (sigma is measured
                  around this, not around the base)
- error bars      base DEM +/- sigma, on the band bins only
- gray shading    the band: bins summed in Eq. 3
- black ring      the worst bin: the band bin that adds most to the sum

The headline numbers (Delta, chi^2, worst bin, flat MC runs, status) are
read from data/delta_results/delta_results.csv, so the figure shows exactly
what the CSV says. Run run_delta_validation.py first.

Output:

    plots/delta_validation/dem_checks/delta_check_DEM_{n}.png

Usage from ``xrt_dem_validation/``:

    python delta_validation/plot_delta_checks.py               # 0 64 103 159
    python delta_validation/plot_delta_checks.py --dem 99 137
"""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from delta_inputs import load_true_dem
from delta_metric import sigma_from_mc
from run_delta_validation import OUT_CSV, SOLVERS

PLOT_DIR = Path(__file__).resolve().parent.parent / "plots" / "delta_validation"
OUT_DIR = PLOT_DIR / "dem_checks"

DEFAULT_DEMS = [0, 64, 103, 159]
COLORS = {"truth": "red", "xrtpy": "#1E90FF", "idl": "darkorange"}
LABELS = {"xrtpy": "XRTpy", "idl": "IDL"}
DEM_FLOOR = 1e8  # log10 = 8: lowest value drawn
HALF_BIN = 0.05


def read_rows(path=OUT_CSV):
    """CSV rows keyed by (dem_id, solver)."""
    with Path(path).open() as f:
        return {(int(r["dem_id"]), r["solver"]): r for r in csv.DictReader(f)}


def log_dem(values):
    """log10 of a DEM, with values below DEM_FLOOR drawn at the floor."""
    return np.log10(np.maximum(np.asarray(values, dtype=float), DEM_FLOOR))


def title_for(row):
    text = (
        f"{LABELS[row['solver']]}:  $\\Delta$ = {float(row['delta']):.3g}"
        f"   $n_{{temp}}$ = {row['n_temp']}"
        f"   $\\chi^2_{{obs}}$ = {float(row['chisq_obs']):.3g}"
    )
    if row["base_flat"] == "True":
        text += "   FLAT base DEM"
    if row["worst_bin_logT"] not in ("", "nan"):
        text += (
            f"\nworst bin logT {float(row['worst_bin_logT']):.1f}"
            f" = {float(row['worst_bin_share']):.0%} of the sum"
        )
    text += f"   flat MC runs {row['n_mc_flat']}/{row['n_mc_used']}"
    if row["status"] != "ok":
        text += f"\nstatus: {row['status'][:60]}"
    return text


def plot_panel(ax, row, truth):
    solver = row["solver"]
    load_base, load_mc, _ = SOLVERS[solver]
    dem_id = int(row["dem_id"])
    base = load_base(dem_id)
    mc_dems = load_mc(dem_id)["mc_dems"]
    logT = base["logT"]
    color = COLORS[solver]

    band_logT = [float(t) for t in row["band_logT"].split()]
    for t in band_logT:
        ax.axvspan(t - HALF_BIN, t + HALF_BIN, color="0.9", lw=0)

    ax.plot(
        truth["logT"],
        log_dem(truth["dem"]),
        color=COLORS["truth"],
        lw=2,
        label="true DEM",
    )

    finite = np.isfinite(base["dem"])
    ax.plot(
        logT[finite],
        log_dem(base["dem"][finite]),
        color=color,
        lw=2,
        ls="--",
        label=f"{LABELS[solver]} base DEM",
    )

    finite_runs = mc_dems[np.all(np.isfinite(mc_dems), axis=1)]
    if len(finite_runs):
        ax.plot(
            logT,
            log_dem(np.median(finite_runs, axis=0)),
            color=color,
            lw=1,
            ls=":",
            label="MC median",
        )

    if band_logT and np.all(finite):
        sigma, _ = sigma_from_mc(mc_dems)
        in_band = np.isin(np.round(logT, 1), np.round(band_logT, 1))
        calc = base["dem"][in_band]
        mid = log_dem(calc)
        low = log_dem(calc - sigma[in_band])
        high = log_dem(calc + sigma[in_band])
        ax.errorbar(
            logT[in_band],
            mid,
            yerr=[mid - low, high - mid],
            fmt="o",
            ms=3,
            color=color,
            capsize=2,
            lw=1,
            label=r"base $\pm\,\sigma$",
        )

    if row["worst_bin_logT"] not in ("", "nan"):
        j = int(np.argmin(np.abs(logT - float(row["worst_bin_logT"]))))
        ax.plot(
            logT[j],
            log_dem(base["dem"][j]),
            "o",
            ms=12,
            mfc="none",
            mec="black",
            mew=1.5,
            label="worst bin",
        )

    ax.set_title(title_for(row), fontsize=9, loc="left")
    ax.set_xlabel(r"log$_{10}$ T  [K]")
    ax.set_ylim(np.log10(DEM_FLOOR) - 0.5, 25)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower left")


def plot_dem(dem_id, rows):
    mine = [rows[(dem_id, s)] for s in SOLVERS if (dem_id, s) in rows]
    if not mine:
        print(f"  DEM {dem_id}: not in {OUT_CSV.name}; skipped")
        return
    truth = load_true_dem(dem_id)

    fig, axes = plt.subplots(
        1, len(mine), figsize=(7 * len(mine), 5.5), sharey=True, squeeze=False
    )
    for ax, row in zip(axes[0], mine, strict=True):
        plot_panel(ax, row, truth)
    axes[0][0].set_ylabel(r"log$_{10}$ DEM  [cm$^{-5}$ K$^{-1}$]")
    fig.suptitle(f"DEM {dem_id}   (gray = band summed in Eq. 3)", fontsize=11)
    fig.tight_layout()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / f"delta_check_DEM_{dem_id}.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  wrote {out}")


def main():
    parser = argparse.ArgumentParser(description="Plot Delta checks per DEM.")
    parser.add_argument("--dem", type=int, nargs="+", default=DEFAULT_DEMS)
    args = parser.parse_args()

    rows = read_rows()
    for dem_id in args.dem:
        plot_dem(dem_id, rows)


if __name__ == "__main__":
    main()
