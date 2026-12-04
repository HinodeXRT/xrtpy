"""
Tests for the run script's per-DEM scoring (score_loaded) and file discovery.

score_loaded takes already-loaded data, so these tests use small fake
dicts shaped like the loaders' output. No real files and no xrtpy needed.
"""

import numpy as np
import pytest
from run_delta_validation import find_dem_ids, score_loaded

FILTERS = ["Al-mesh", "Be-thin"]


def _case(base_dem):
    """3 bins, both filters see every bin equally -> all 3 bins in the band."""
    logT = np.array([5.5, 5.6, 5.7])
    truth = {"logT": logT, "dem": np.array([10.0, 20.0, 30.0])}
    base_dem = np.asarray(base_dem, dtype=float)
    K = np.ones((2, 3))
    base = {
        "logT": logT,
        "dem": base_dem,
        "chisq": 1.5,
        "modeled_intensities": K @ np.nan_to_num(base_dem),
        "filters": list(FILTERS),
    }
    return truth, base, K


def _mc(center, s, n_flat=0):
    """Runs center - s, center, center + s (MAD = s), plus n_flat flat runs."""
    runs = [center - s, center, center + s]
    runs += [np.full(center.shape, 7.0)] * n_flat
    return np.vstack(runs)


def test_ok_row():
    truth, base, K = _case([11.0, 22.0, 33.0])  # off by 1, 2, 3
    mc = _mc(base["dem"], np.array([1.0, 1.0, 1.0]))

    row = score_loaded(9, "xrtpy", truth, base, mc, K, FILTERS)

    assert row["status"] == "ok"
    assert row["n_temp"] == 3
    assert row["n_mc_used"] == 3
    assert row["n_mc_flat"] == 0
    assert row["band_logT"] == "5.5 5.6 5.7"
    # terms 1, 4, 9 -> sum 14 -> Delta = sqrt(14) / 3
    assert row["delta"] == pytest.approx(np.sqrt(14) / 3)
    # worst bin is 5.7 with 9 of 14
    assert row["worst_bin_logT"] == 5.7
    assert row["worst_bin_share"] == pytest.approx(9 / 14)
    assert row["base_flat"] is False
    assert row["forward_check_dex"] == pytest.approx(0.0)


def test_failed_base_is_recorded_not_dropped():
    truth, base, K = _case([np.inf, 1.0, 1.0])
    mc = _mc(np.array([10.0, 20.0, 30.0]), np.ones(3), n_flat=2)

    row = score_loaded(9, "xrtpy", truth, base, mc, K, FILTERS)

    assert row["status"] == "base DEM not finite (failed solve)"
    assert np.isnan(row["delta"])
    assert row["n_mc_flat"] == 2  # counted even when the DEM is not scored


def test_flat_runs_are_counted_but_kept_in_sigma():
    truth, base, K = _case([11.0, 22.0, 33.0])
    mc = _mc(base["dem"], np.ones(3), n_flat=2)

    row = score_loaded(9, "idl", truth, base, mc, K, FILTERS)

    assert row["n_mc_flat"] == 2
    assert row["n_mc_used"] == 5  # 3 real + 2 flat: Eq. 3 as written


def test_sigma_zero_is_recorded():
    truth, base, K = _case([11.0, 22.0, 33.0])
    mc = np.vstack([base["dem"]] * 3)  # identical runs -> sigma 0

    row = score_loaded(9, "idl", truth, base, mc, K, FILTERS)

    assert row["status"].startswith("sigma <= 0")
    assert np.isnan(row["delta"])


def test_flat_base_is_flagged():
    truth, base, K = _case([10.0, 10.0, 10.0])
    mc = _mc(np.array([10.0, 20.0, 30.0]), np.ones(3))

    row = score_loaded(9, "xrtpy", truth, base, mc, K, FILTERS)

    assert row["base_flat"] is True


def test_flat_base_with_roundoff_is_flagged():
    # IDL's stuck base is 1e22 with tiny round-off between bins (DEM 64)
    truth, base, K = _case([1e22, 1e22 * (1 + 1e-12), 1e22])
    mc = _mc(np.array([10.0, 20.0, 30.0]), np.ones(3))

    row = score_loaded(9, "idl", truth, base, mc, K, FILTERS)

    assert row["base_flat"] is True


def test_failed_base_is_not_called_flat():
    truth, base, K = _case([np.inf, np.inf, np.inf])
    mc = _mc(np.array([10.0, 20.0, 30.0]), np.ones(3))

    row = score_loaded(9, "xrtpy", truth, base, mc, K, FILTERS)

    assert row["base_flat"] is False


def test_filters_differ_from_K():
    truth, base, K = _case([11.0, 22.0, 33.0])
    mc = _mc(base["dem"], np.ones(3))

    row = score_loaded(9, "idl", truth, base, mc, K, ["Al-mesh", "Be-med"])

    assert row["status"] == "filters differ from K"


def test_grid_mismatch():
    truth, base, K = _case([11.0, 22.0, 33.0])
    truth["logT"] = truth["logT"] + 0.05
    mc = _mc(base["dem"], np.ones(3))

    row = score_loaded(9, "xrtpy", truth, base, mc, K, FILTERS)

    assert row["status"] == "truth and solver logT grids differ"


def test_find_dem_ids_ignores_other_files(tmp_path):
    for name in ["DEM_0.txt", "DEM_12.txt", "DEM_3.txt", ".DS_Store", "DEM_x.txt"]:
        (tmp_path / name).write_text("")

    assert find_dem_ids(tmp_path, "DEM_{n}.txt") == [0, 3, 12]
