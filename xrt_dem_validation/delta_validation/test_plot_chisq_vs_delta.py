"""
Tests for the Step 6 helpers: the log-log fit and how DEMs are grouped.

Plots themselves are checked by eye; these tests lock in the numbers and
the "nothing dropped silently" rule.
"""

import numpy as np
import pytest
from plot_chisq_vs_delta import fit_log_log, short_reason, split_rows


def _row(dem_id, solver, chisq, delta, base_flat=False, status="ok"):
    """A fake CSV row: every value is a string, as csv.DictReader gives."""
    return {
        "dem_id": str(dem_id),
        "solver": solver,
        "chisq_obs": str(chisq),
        "delta": str(delta),
        "base_flat": str(base_flat),
        "status": status,
    }


def test_fit_perfect_power_law():
    # Delta = 100 * chi^2 ** 0.5  ->  log Delta = 2 + 0.5 log chi^2
    chisq = np.array([0.01, 0.1, 1.0, 10.0, 100.0])
    delta = 100 * chisq**0.5

    n, r, slope, intercept = fit_log_log(chisq, delta)

    assert n == 5
    assert r == pytest.approx(1.0)
    assert slope == pytest.approx(0.5)
    assert intercept == pytest.approx(2.0)


def test_fit_falling_line_has_negative_r():
    chisq = np.array([0.01, 0.1, 1.0, 10.0])
    delta = 1 / chisq

    _, r, slope, _ = fit_log_log(chisq, delta)

    assert r == pytest.approx(-1.0)
    assert slope == pytest.approx(-1.0)


def test_fit_needs_three_points():
    n, r, slope, intercept = fit_log_log([1.0, 10.0], [1.0, 10.0])

    assert n == 2
    assert np.isnan(r)
    assert np.isnan(slope)
    assert np.isnan(intercept)


def test_split_rows_groups_every_dem_once():
    rows = [
        _row(0, "xrtpy", 0.5, 2.0),  # normal
        _row(1, "xrtpy", 1e4, 1e-13, base_flat=True),  # flat base, still plotted
        _row(2, "xrtpy", "inf", "nan", status="base DEM not finite (failed solve)"),
        _row(
            3, "xrtpy", 0.3, "nan", status="sigma <= 0 in band bins [1]; cannot divide."
        ),
        _row(4, "xrtpy", 0.0, 1.0),  # chi^2 = 0 cannot go on a log axis
        _row(5, "idl", 0.5, 2.0),  # other solver: ignored here
    ]

    normal, flat, not_plotted = split_rows(rows, "xrtpy")

    assert [r["dem_id"] for r in normal] == ["0"]
    assert [r["dem_id"] for r in flat] == ["1"]
    assert [r["dem_id"] for r in not_plotted] == ["2", "3", "4"]
    # nothing lost: the three groups add up to this solver's rows
    assert len(normal) + len(flat) + len(not_plotted) == 5


def test_short_reason_groups_sigma_messages():
    assert short_reason("sigma <= 0 in band bins [11, 12]; cannot divide.") == (
        "sigma = 0 in band"
    )
    assert short_reason("base DEM not finite (failed solve)") == (
        "base DEM not finite (failed solve)"
    )
