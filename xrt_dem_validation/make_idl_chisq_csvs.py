"""
Build the IDL chi-square CSVs read by plot_chisq_histograms.py.

Reads every IDL .sav file and writes one row per chi-square value:

  data/idl_base_chisq.csv      dem_id, chisq
      from IDL_synthetic_dem_data/idl_synthetic_dem_idx{n}_allfilters_base.sav
  data/idl_mc_chisq_long.csv   dem_id, mc_run, chisq   (mc_run 0..1000)
      from IDL_monte_carlo_synthetic_dem_data/idl_synthetic_dem_idx{n}_allfilters_MC1000.sav
      mc_run 0 is the unperturbed solve; 1..1000 are the Monte Carlo runs.

Rows are sorted by dem_id. DEM indices are found from the file names.

Usage (from xrt_dem_validation/):
    python make_idl_chisq_csvs.py
"""

import csv
import re
from pathlib import Path

import numpy as np
from scipy.io import readsav

BASE_DIR = Path(__file__).parent
DATA_DIR = BASE_DIR / "data"
IDL_BASE_DIR = DATA_DIR / "IDL_synthetic_dem_data"
IDL_MC_DIR = DATA_DIR / "IDL_monte_carlo_synthetic_dem_data"
BASE_CSV = DATA_DIR / "idl_base_chisq.csv"
MC_CSV = DATA_DIR / "idl_mc_chisq_long.csv"

ID_RE = re.compile(r"idl_synthetic_dem_idx(\d+)_allfilters_")


def files_by_dem_id(folder, suffix):
    """{dem_id: path} for files in folder whose name ends with suffix."""
    found = {}
    for path in folder.glob(f"idl_synthetic_dem_idx*_allfilters_{suffix}"):
        match = ID_RE.match(path.name)
        if match:
            found[int(match.group(1))] = path
    return dict(sorted(found.items()))


def chisq_values(path):
    """All chi-square values in one .sav file, as plain Python floats."""
    return [float(c) for c in np.ravel(readsav(str(path))["chisq"])]


def main():
    base_files = files_by_dem_id(IDL_BASE_DIR, "base.sav")
    mc_files = files_by_dem_id(IDL_MC_DIR, "MC1000.sav")
    if not base_files or not mc_files:
        raise SystemExit(f"No IDL .sav files found in {IDL_BASE_DIR} or {IDL_MC_DIR}")

    with BASE_CSV.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["dem_id", "chisq"])
        for dem_id, path in base_files.items():
            writer.writerow([dem_id, chisq_values(path)[0]])

    n_mc_rows = 0
    with MC_CSV.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["dem_id", "mc_run", "chisq"])
        for dem_id, path in mc_files.items():
            for mc_run, chisq in enumerate(chisq_values(path)):
                writer.writerow([dem_id, mc_run, chisq])
                n_mc_rows += 1

    print(f"wrote {BASE_CSV} ({len(base_files)} DEMs)")
    print(f"wrote {MC_CSV} ({len(mc_files)} DEMs, {n_mc_rows} rows)")


if __name__ == "__main__":
    main()
