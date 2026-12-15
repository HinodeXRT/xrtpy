"""
Step 6: does chi^2_obs track Delta? (Reeves & Weber draft, Figure 4 style)

For each solver: log10 chi^2_obs (x) vs log10 Delta (y), with a straight-line
fit in log space, Pearson R, and slope.

How each kind of DEM is shown (decisions recorded in the README):

- scored, normal base DEM   filled marker, in both fits
- scored, FLAT base DEM     hollow marker; fit shown with AND without them
- not scored (Delta = NaN, e.g. base not finite or sigma = 0), or chi^2 not
  finite: cannot go on log axes. Counted in the panel title and listed in
  data/delta_results/delta_not_plotted.csv. Nothing is dropped silently.

Also: Delta_IDL vs Delta_XRTpy for DEMs plotted for both solvers (1:1 line).

Reads data/delta_results/delta_results.csv (run run_delta_validation.py first).

Outputs:

    plots/delta_validation/chisq_vs_delta.png
    plots/delta_validation/delta_idl_vs_xrtpy.png
    data/delta_results/delta_fit_summary.csv
    data/delta_results/delta_not_plotted.csv

Usage from ``xrt_dem_validation/``:

    python delta_validation/plot_chisq_vs_delta.py
"""

import csv
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from plot_delta_checks import COLORS, LABELS, PLOT_DIR
from run_delta_validation import OUT_CSV, SOLVERS

FIT_CSV = OUT_CSV.parent / "delta_fit_summary.csv"
NOT_PLOTTED_CSV = OUT_CSV.parent / "delta_not_plotted.csv"


def read_results(path=OUT_CSV):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def fit_log_log(chisq, delta):
    """
    Straight-line fit of log10(Delta) against log10(chi^2).

    Returns (n, R, slope, intercept). R is the Pearson correlation of the
    two log10 arrays. With fewer than 3 points, R/slope/intercept are NaN.
    """
    x = np.log10(np.asarray(chisq, dtype=float))
    y = np.log10(np.asarray(delta, dtype=float))
    n = x.size
    if n < 3:
        return n, np.nan, np.nan, np.nan
    r = float(np.corrcoef(x, y)[0, 1])
    slope, intercept = np.polyfit(x, y, 1)
    return n, r, float(slope), float(intercept)


def split_rows(rows, solver):
    """
    Sort one solver's rows into plotted (normal / flat base) and not plotted.

    A row is plotted if chi^2 and Delta are both finite and > 0.
    """
    normal, flat, not_plotted = [], [], []
    for r in rows:
        if r["solver"] != solver:
            continue
        chisq, delta = float(r["chisq_obs"]), float(r["delta"])
        ok = np.isfinite(chisq) and chisq > 0 and np.isfinite(delta) and delta > 0
        if not ok:
            not_plotted.append(r)
        elif r["base_flat"] == "True":
            flat.append(r)
        else:
            normal.append(r)
    return normal, flat, not_plotted


def xy(rows):
    return (
        np.array([float(r["chisq_obs"]) for r in rows]),
        np.array([float(r["delta"]) for r in rows]),
    )


def short_reason(status):
    """Group the long sigma messages ("sigma <= 0 in band bins [...]")."""
    return "sigma = 0 in band" if status.startswith("sigma <= 0") else status


def plot_chisq_vs_delta(rows):
    solvers = [s for s in SOLVERS if any(r["solver"] == s for r in rows)]
    fig, axes = plt.subplots(
        1, len(solvers), figsize=(6.5 * len(solvers), 6), squeeze=False
    )
    fits, not_plotted_all = [], []

    for ax, solver in zip(axes[0], solvers, strict=True):
        normal, flat, not_plotted = split_rows(rows, solver)
        not_plotted_all += not_plotted
        color = COLORS[solver]

        x, y = xy(normal)
        ax.scatter(x, y, s=20, color=color, label=f"normal base DEM ({len(normal)})")
        if flat:
            xf, yf = xy(flat)
            ax.scatter(
                xf,
                yf,
                s=30,
                facecolors="none",
                edgecolors=color,
                label=f"FLAT base DEM ({len(flat)})",
            )

        for name, subset, style in (
            ("all plotted", normal + flat, "-"),
            ("normal base only", normal, "--"),
        ):
            n, r, slope, intercept = fit_log_log(*xy(subset))
            fits.append(
                {
                    "solver": solver,
                    "points": name,
                    "n": n,
                    "R": r,
                    "slope": slope,
                    "intercept": intercept,
                }
            )
            if np.isfinite(slope):
                xs_all, _ = xy(subset)
                xs = np.logspace(np.log10(xs_all.min()), np.log10(xs_all.max()), 50)
                ax.plot(
                    xs,
                    10**intercept * xs**slope,
                    color="0.25",
                    ls=style,
                    lw=1.5,
                    label=f"fit, {name}: R = {r:.2f}, slope = {slope:.2f} (n={n})",
                )

        reasons = Counter(short_reason(r["status"]) for r in not_plotted)
        missing = "; ".join(f"{c} {why}" for why, c in reasons.most_common())
        n_total = len(normal) + len(flat) + len(not_plotted)
        title = f"{LABELS[solver]}: {len(normal) + len(flat)} of {n_total} plotted"
        if missing:
            title += f"\nnot plotted: {missing}"
        ax.set_title(title, fontsize=10, loc="left")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"$\chi^2_{obs}$")
        ax.set_ylabel(r"$\Delta$")
        ax.grid(alpha=0.3, which="major")
        ax.legend(fontsize=7, loc="lower right")

    fig.tight_layout()
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    out = PLOT_DIR / "chisq_vs_delta.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  wrote {out}")
    return fits, not_plotted_all


def plot_idl_vs_xrtpy(rows):
    by_solver = {}
    for solver in ("xrtpy", "idl"):
        normal, flat, _ = split_rows(rows, solver)
        by_solver[solver] = {
            int(r["dem_id"]): (float(r["delta"]), r["base_flat"] == "True")
            for r in normal + flat
        }
    common = sorted(set(by_solver["xrtpy"]) & set(by_solver["idl"]))
    if not common:
        print("  no DEM plotted for both solvers; skipped IDL vs XRTpy")
        return

    dx = np.array([by_solver["xrtpy"][i][0] for i in common])
    di = np.array([by_solver["idl"][i][0] for i in common])
    any_flat = np.array(
        [by_solver["xrtpy"][i][1] or by_solver["idl"][i][1] for i in common]
    )

    lim = [min(dx.min(), di.min()) / 3, max(dx.max(), di.max()) * 3]
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.plot(lim, lim, color="0.5", lw=1, label="1:1")
    ax.scatter(
        dx[~any_flat],
        di[~any_flat],
        s=20,
        color="0.2",
        label=f"both bases normal ({np.sum(~any_flat)})",
    )
    if any_flat.any():
        ax.scatter(
            dx[any_flat],
            di[any_flat],
            s=30,
            facecolors="none",
            edgecolors="0.2",
            label=f"a FLAT base ({np.sum(any_flat)})",
        )
    below = int(np.sum(di < dx))
    ax.set_title(
        f"{len(common)} DEMs plotted for both solvers\n"
        f"below the line (IDL smaller Delta): {below}   above: {len(common) - below}",
        fontsize=10,
        loc="left",
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel(r"$\Delta$ XRTpy")
    ax.set_ylabel(r"$\Delta$ IDL")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    out = PLOT_DIR / "delta_idl_vs_xrtpy.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"  wrote {out}")


def write_csvs(fits, not_plotted):
    with FIT_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(fits[0]))
        writer.writeheader()
        writer.writerows(fits)
    with NOT_PLOTTED_CSV.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["solver", "dem_id", "chisq_obs", "delta", "status"])
        for r in not_plotted:
            writer.writerow(
                [r["solver"], r["dem_id"], r["chisq_obs"], r["delta"], r["status"]]
            )
    print(f"  wrote {FIT_CSV}")
    print(f"  wrote {NOT_PLOTTED_CSV}")
    for fit in fits:
        print(
            f"    {fit['solver']:5s}  {fit['points']:16s}  n={fit['n']:3d}  "
            f"R={fit['R']:+.3f}  slope={fit['slope']:+.3f}"
        )


def main():
    rows = read_results()
    fits, not_plotted = plot_chisq_vs_delta(rows)
    plot_idl_vs_xrtpy(rows)
    write_csvs(fits, not_plotted)


if __name__ == "__main__":
    main()
