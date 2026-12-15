"""
DEM goodness-of-fit parameter (Delta) from Reeves & Weber (draft, Eq. 3).

    Delta = (1 / n_temp) * sqrt( sum_i (DEM_true_i - DEM_calc_i)^2 / sigma_i^2 )

The sum runs only over the "good" temperature bins (band_mask == True),
and n_temp is the number of those bins.

Note on scale: n_temp sits OUTSIDE the square root, so if every bin is off
by exactly 1 sigma, Delta = 1 / sqrt(n_temp) (not 1). This is implemented
exactly as written in the paper.

All values are in linear DEM space (cm^-5 K^-1). DEM and sigma must share
units, so Delta is dimensionless.
"""

import numpy as np


def compute_delta(dem_true, dem_calc, sigma, band_mask):
    """
    Compute the DEM goodness-of-fit parameter Delta (Eq. 3).

    Parameters
    ----------
    dem_true : array-like, shape (n_T,)
        Known model ("true") DEM on the solver temperature grid.
    dem_calc : array-like, shape (n_T,)
        DEM returned by the solver (XRTpy or IDL) on the same grid.
    sigma : array-like, shape (n_T,)
        Per-bin DEM uncertainty (from the Monte Carlo spread).
    band_mask : array-like of bool, shape (n_T,)
        True for the "good" temperature bins to include in the sum.

    Returns
    -------
    delta : float
        The Delta value. NaN if no bins are selected.
    n_temp : int
        Number of temperature bins used.

    Raises
    ------
    ValueError
        If shapes differ, inputs in the band are not finite, or any
        sigma in the band is <= 0.
    """
    dem_true = np.asarray(dem_true, dtype=float)
    dem_calc = np.asarray(dem_calc, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    band_mask = np.asarray(band_mask, dtype=bool)

    if not (dem_true.shape == dem_calc.shape == sigma.shape == band_mask.shape):
        raise ValueError(
            "Shape mismatch: "
            f"dem_true={dem_true.shape}, dem_calc={dem_calc.shape}, "
            f"sigma={sigma.shape}, band_mask={band_mask.shape}"
        )

    n_temp = int(band_mask.sum())
    if n_temp == 0:
        return np.nan, 0

    t = dem_true[band_mask]
    c = dem_calc[band_mask]
    s = sigma[band_mask]

    if not (
        np.all(np.isfinite(t)) and np.all(np.isfinite(c)) and np.all(np.isfinite(s))
    ):
        raise ValueError("Non-finite values found inside the band.")

    if np.any(s <= 0):
        bad = np.flatnonzero(band_mask)[s <= 0]
        raise ValueError(f"sigma <= 0 in band bins {bad.tolist()}; cannot divide.")

    chi2_dem = np.sum(((t - c) / s) ** 2)
    delta = np.sqrt(chi2_dem) / n_temp
    return float(delta), n_temp


def sigma_from_mc(mc_dems):
    """
    Per-bin DEM uncertainty from the Monte Carlo solutions.

        sigma_i = median( |DEM_mc,i - median(DEM_mc,i)| )

    This is the plain median absolute deviation (no 1.4826 factor), as the
    paper describes it.

    Pass only the Monte Carlo rows (rows 1..N of the saved arrays). Row 0
    is the unperturbed solve and is not part of the spread.

    A Monte Carlo run with any non-finite value (inf or NaN) is a failed
    solve. The whole run is dropped before the median is taken, and the
    number of runs actually used is returned so the drop is visible.

    Parameters
    ----------
    mc_dems : array-like, shape (n_runs, n_T)
        Monte Carlo DEM solutions, linear DEM units.

    Returns
    -------
    sigma : ndarray, shape (n_T,)
        Median absolute deviation in each temperature bin.
    n_used : int
        Number of Monte Carlo runs used (finite runs only).

    Raises
    ------
    ValueError
        If the input is not 2-D or no run is fully finite.
    """
    mc_dems = np.asarray(mc_dems, dtype=float)
    if mc_dems.ndim != 2:
        raise ValueError(f"mc_dems must be 2-D (n_runs, n_T); got {mc_dems.shape}")

    finite_runs = np.all(np.isfinite(mc_dems), axis=1)
    n_used = int(finite_runs.sum())
    if n_used == 0:
        raise ValueError("No Monte Carlo run is fully finite; cannot compute sigma.")

    good = mc_dems[finite_runs]
    median = np.median(good, axis=0)
    sigma = np.median(np.abs(good - median), axis=0)
    return sigma, n_used


def contribution_fractions(dem, forward_matrix):
    """
    Fraction of each filter's modeled signal that comes from each bin.

        fraction[f, j] = DEM_j * K[f, j] / sum_k DEM_k * K[f, k]

    where K = R_f(T_j) * T_j * dlnT is the same forward matrix the solver
    uses (``pm_matrix`` in dem_solver.py), so sum_j DEM_j * K[f, j] is the
    modeled intensity of filter f.

    Parameters
    ----------
    dem : array-like, shape (n_T,)
        DEM whose band is wanted (the solver's own DEM), linear units.
    forward_matrix : array-like, shape (n_filters, n_T)
        R(T) * T * dlnT on the same temperature grid.

    Returns
    -------
    fractions : ndarray, shape (n_filters, n_T)
        Each row sums to 1. A filter whose modeled signal is 0 gets a row
        of zeros (it cannot select any bin).

    Raises
    ------
    ValueError
        If shapes do not match, or the DEM or matrix is not finite.
    """
    dem = np.asarray(dem, dtype=float)
    forward_matrix = np.asarray(forward_matrix, dtype=float)

    if forward_matrix.ndim != 2 or forward_matrix.shape[1] != dem.shape[0]:
        raise ValueError(
            "Shape mismatch: "
            f"dem={dem.shape}, forward_matrix={forward_matrix.shape} "
            "(expected forward_matrix shape (n_filters, n_T))"
        )
    if not (np.all(np.isfinite(dem)) and np.all(np.isfinite(forward_matrix))):
        raise ValueError("DEM or forward matrix has non-finite values.")

    signal = forward_matrix * dem  # (n_filters, n_T)
    total = signal.sum(axis=1, keepdims=True)  # modeled intensity per filter

    fractions = np.zeros_like(signal)
    np.divide(signal, total, out=fractions, where=total > 0)
    return fractions


def contribution_band(dem, forward_matrix, threshold=0.02):
    """
    The "good" temperature bins for Delta.

    A bin is good if it gives at least ``threshold`` (default 2%) of the
    modeled signal in at least one filter. The band can have gaps (for
    example a two-peaked DEM); bins are judged one at a time, as in the paper.

    Parameters
    ----------
    dem : array-like, shape (n_T,)
        The solver's own DEM (not the truth), linear units.
    forward_matrix : array-like, shape (n_filters, n_T)
        R(T) * T * dlnT on the same grid.
    threshold : float, optional
        Minimum fraction of a filter's signal. Default 0.02.

    Returns
    -------
    band_mask : ndarray of bool, shape (n_T,)
    """
    fractions = contribution_fractions(dem, forward_matrix)
    return np.any(fractions >= threshold, axis=0)


def count_flat_runs(mc_dems, rtol=1e-6):
    """
    Count Monte Carlo runs that are flat: the same value in every bin.

    A flat run is a solve that never moved, for example stuck at the
    starting guess (IDL: 1e22) or at the knot bound (XRTpy: 10). This is a
    diagnostic only: ``sigma_from_mc`` does NOT drop these runs, so Eq. 3
    is applied exactly as written.

    A run counts as flat if max - min <= rtol * max|value| across its bins.
    A relative test is used instead of ``==`` because a stuck value can carry
    tiny round-off that differs from bin to bin.

    Parameters
    ----------
    mc_dems : array-like, shape (n_runs, n_T)
        Monte Carlo DEM solutions (rows 1..N only).
    rtol : float, optional
        Relative tolerance for "the same value". Default 1e-6.

    Returns
    -------
    int
        Number of finite runs that are flat. Non-finite runs are not counted.
    """
    mc_dems = np.asarray(mc_dems, dtype=float)
    if mc_dems.ndim != 2:
        raise ValueError(f"mc_dems must be 2-D (n_runs, n_T); got {mc_dems.shape}")

    finite = mc_dems[np.all(np.isfinite(mc_dems), axis=1)]
    spread = np.ptp(finite, axis=1)
    scale = np.max(np.abs(finite), axis=1)
    return int(np.sum(spread <= rtol * scale))
