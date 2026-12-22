__all__ = [
    "XRTDEMIterative",
]

import warnings

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from lmfit import Parameters, minimize
from matplotlib.lines import Line2D
from scipy.interpolate import CubicSpline, interp1d

from xrtpy.util.filters import validate_and_format_filters
from xrtpy.xrt_dem_iterative import dem_plotting


class XRTDEMIterative:
    """
    Differential Emission Measure (DEM) solver for Hinode/XRT observations.

    This class is based on the IDL routine :file:`xrt_dem_iterative2.pro`,
    using spline-parameterized DEM curves and iterative least-squares
    fitting. It supports Monte Carlo uncertainty analysis.

    .. caution::

       This is not a line-by-line translation of :file:`xrt_dem_iterative2.pro`,
       and results can differ from the IDL routine. See
       :ref:`xrtpy-dem-idl-comparison`.

    Parameters
    ----------
    observed_channel : str or list of str
        Names of the filters used in the observation (for example,
        "Al-mesh", "Be-thin"). Must correspond one-to-one with the
        temperature_responses argument.
    observed_intensities : array-like
        Observed intensities for each filter channel. Units are DN/s/pix.
    temperature_responses : list
        List of TemperatureResponseFundamental objects matching the filters.
        Units are DN s^-1 pix^-1 cm^5. These can be created using
        xrtpy.response.tools.generate_temperature_responses().
    intensity_uncertainties : array-like, optional
        Uncertainties in the observed intensities. If None, a default model
        is used: max(0.03 * intensity, 2 DN/s/pix).
    minimum_bound_temperature : float,  optional
        Minimum value of the log10(T) grid. Default is 5.5.
    maximum_bound_temperature : float,  optional
        Maximum value of the log10(T) grid. Default is 8.0.
    logarithmic_temperature_step_size : float, optional
        Step size for the log10(T) grid. Default is 0.1.
    monte_carlo_runs : int, optional
        Number of Monte Carlo repetitions to perform. Default is 0 (disabled).
    max_iterations : int, optional
        Maximum number of function evaluations for lmfit. Default is 2000.
    normalization_factor : float, optional
        Internal scaling factor used during optimization. Default is 1e21.

    Notes
    -----
    - All lists (observed_channel, observed_intensities, temperature_responses) must be the same length.
    - All parameters after ``temperature_responses`` are keyword-only.
    - The log10(T) range must lie inside the native temperature grid provided by all filter responses.
    - If intensity_uncertainties is not provided, a default model is used to estimate uncertainties.
    """

    # NOTE: If any default parameter values are changed below, update the
    # corresponding example in docs/dem_overview.rst (Extended example section)
    # to keep the documentation consistent.

    def __init__(
        self,
        observed_channel,
        observed_intensities,
        temperature_responses,
        *,
        intensity_uncertainties=None,
        minimum_bound_temperature=5.5,
        maximum_bound_temperature=8.0,
        logarithmic_temperature_step_size=0.1,
        monte_carlo_runs=0,
        max_iterations=2000,
        normalization_factor=1e21,
    ):
        """
        Notes
        -----
        - All input lists (``observed_channel``, ``observed_intensities``, and ``temperature_responses``)
        must be the same length. Each entry should correspond to one filter.

        - The temperature grid range (``minimum_bound_temperature``, ``maximum_bound_temperature``) must lie entirely within the
        response temperature ranges for all filters provided.

        - If ``intensity_uncertainties`` is not provided, a model-based uncertainty estimate is used:
        max(0.03 * observed_intensity, 2 DN/s/pix), as in the IDL original.

        - Default XRT filter names include:
        Al-mesh, Al-poly, C-poly, Ti-poly, Be-thin, Be-med, Al-med, Al-thick, Be-thick,
        Al-poly/Al-mesh, Al-poly/Ti-poly, Al-poly/Al-thick, Al-poly/Be-thick.
        """

        # Validate and store filter names
        if observed_channel is None or (
            hasattr(observed_channel, "__len__") and len(observed_channel) == 0
        ):
            raise ValueError("`observed_channel` is required and cannot be empty.")
        self.observed_channel = validate_and_format_filters(observed_channel)

        # Store intensity and uncertainty arrays
        if observed_intensities is None or len(observed_intensities) == 0:
            raise ValueError("`observed_intensities` is required and cannot be empty.")
        self._observed_intensities = np.asarray(observed_intensities, dtype=float)

        if not np.all(np.isfinite(self._observed_intensities)):
            raise ValueError("`observed_intensities` must be finite numbers.")

        # uncertainties
        if intensity_uncertainties is not None:
            self._intensity_uncertainties = np.asarray(
                intensity_uncertainties, dtype=float
            )
        else:
            self._intensity_uncertainties = None

        # Store temperature grid parameters
        self._logarithmic_temperature_step_size = float(
            logarithmic_temperature_step_size
        )
        self._minimum_bound_temperature = float(minimum_bound_temperature)
        self._maximum_bound_temperature = float(maximum_bound_temperature)
        if not (self._minimum_bound_temperature < self._maximum_bound_temperature):
            raise ValueError(
                "minimum_bound_temperature must be < maximum_bound_temperature."
            )

        # Check logarithmic_temperature_step_size is positive
        if self._logarithmic_temperature_step_size <= 0:
            raise ValueError(
                "logarithmic_temperature_step_size must be a positive scalar."
            )

        # The grid must land exactly on maximum_bound_temperature; otherwise
        # create_logT_grid() would silently use a different step than dlogT.
        n_steps = (
            self._maximum_bound_temperature - self._minimum_bound_temperature
        ) / self._logarithmic_temperature_step_size
        if not np.isclose(n_steps, round(n_steps), rtol=0, atol=1e-6):
            raise ValueError(
                "(maximum_bound_temperature - minimum_bound_temperature) must be a "
                "whole multiple of logarithmic_temperature_step_size."
            )

        n_pts = (
            int(
                np.floor(
                    (self._maximum_bound_temperature - self._minimum_bound_temperature)
                    / logarithmic_temperature_step_size
                    + 1e-9
                )
            )
            + 1
        )
        if n_pts < 4:
            raise ValueError("Temperature grid must have at least 4 points.")

        # Validate Monte Carlo setting
        if isinstance(monte_carlo_runs, bool):
            raise TypeError(
                "monte_carlo_runs must be a non-negative whole number, not a boolean."
            )
        elif (
            isinstance(monte_carlo_runs, int | np.integer)
            or isinstance(monte_carlo_runs, float)
            and monte_carlo_runs.is_integer()
        ):
            self._monte_carlo_runs = int(monte_carlo_runs)
        else:
            raise ValueError(
                "monte_carlo_runs must be a non-negative whole number (e.g., 0, 1, 100). "
                "Decimal values are not allowed."
            )

        if self._monte_carlo_runs < 0:
            raise ValueError("monte_carlo_runs must be ≥ 0.")

        # Validate max_iterations
        if not isinstance(max_iterations, int | np.integer) or max_iterations <= 0:
            raise ValueError("max_iterations must be a positive integer.")

        self._max_iterations = int(max_iterations)

        # Store temperature response objects
        self.responses = temperature_responses

        if temperature_responses is None or len(temperature_responses) == 0:
            raise ValueError("`temperature_responses` is required and cannot be empty.")

        # Validate that the temperature grid falls within the responses
        for r in self.responses:
            logT_grid = np.log10(r.temperature.to_value(u.K))
            if not (
                self._minimum_bound_temperature >= logT_grid.min()
                and self._maximum_bound_temperature <= logT_grid.max()
            ):
                raise ValueError(
                    f"The specified temperature range [{minimum_bound_temperature}, {maximum_bound_temperature}] is outside the bounds of one or more filter response grids.\n"
                    "Please ensure the temperature range fits within all responses.\n"
                    "Hint: Default response range is logT = 5.5 to 8.0. You can view each response's logT range via: [r.temperature for r in responses]"
                )

        # Check consistency between inputs
        if not (
            len(self._observed_intensities)
            == len(self.responses)
            == len(self.observed_channel)
        ):
            raise ValueError(
                f"\nLength mismatch in inputs:\n"
                f"  Observed intensities: {len(self._observed_intensities)}\n"
                f"  Responses:            {len(self.responses)}\n"
                f"  Filter channels:      {len(self.observed_channel)}\n"
            )

        try:
            value = float(normalization_factor)
        except (TypeError, ValueError) as err:
            raise ValueError(f"Invalid normalization_factor: {err}") from err

        if value <= 0:
            raise ValueError("normalization_factor must be a positive number.")

        self._normalization_factor = value

        self._using_estimated_uncertainty = (
            False  # track whether default uncertainty model has been used
        )

    def validate_inputs(self) -> None:
        """
        Validate user-provided inputs. Raises `ValueError` on any issue.

        Intentionally separate from __init__ so tests and users can construct
        the object first, then explicitly validate (matches test expectations).
        """
        # 1) observed_channel non-empty
        if self.observed_channel is None or len(self.observed_channel) == 0:
            raise ValueError("`observed_channel` is required and cannot be empty.")

        # 2) intensities: length & finite
        if self._observed_intensities is None or len(self._observed_intensities) == 0:
            raise ValueError("`observed_intensities` is required and cannot be empty.")
        if not np.all(np.isfinite(self._observed_intensities)):
            raise ValueError("`observed_intensities` must be finite numbers.")

        # 3) responses present
        if self.responses is None or len(self.responses) == 0:
            raise ValueError("`temperature_responses` is required and cannot be empty.")

        # 4) lengths consistent between filters/intensities/responses
        if not (
            len(self._observed_intensities)
            == len(self.responses)
            == len(self.observed_channel)
        ):
            raise ValueError(
                "Length mismatch: intensities, responses, and observed_channel must match."
            )

        # 5) temperature grid sanity
        if not (self._minimum_bound_temperature < self._maximum_bound_temperature):
            raise ValueError(
                "minimum_bound_temperature must be < maximum_bound_temperature."
            )
        if self._logarithmic_temperature_step_size <= 0:
            raise ValueError(
                "logarithmic_temperature_step_size must be a positive scalar."
            )
        n_pts = (
            int(
                np.floor(
                    (self._maximum_bound_temperature - self._minimum_bound_temperature)
                    / self._logarithmic_temperature_step_size
                    + 1e-9
                )
            )
            + 1
        )
        if n_pts < 4:
            raise ValueError("Temperature grid must have at least 4 points.")

        # 6) grid range inside every response
        for r in self.responses:
            logT_grid = np.log10(r.temperature.to_value(u.K))
            if not (
                self._minimum_bound_temperature >= logT_grid.min()
                and self._maximum_bound_temperature <= logT_grid.max()
            ):
                raise ValueError(
                    f"The specified temperature range [{self._minimum_bound_temperature}, {self._maximum_bound_temperature}] "
                    "is outside the bounds of one or more filter response grids."
                )

        # 7) intensity_uncertainties length & finiteness (only if provided)
        if self._intensity_uncertainties is not None:
            if self._intensity_uncertainties.shape != self._observed_intensities.shape:
                raise ValueError(
                    "Length of intensity_uncertainties must match observed_intensities."
                )
            if not np.all(np.isfinite(self._intensity_uncertainties)) or np.any(
                self._intensity_uncertainties < 0
            ):
                raise ValueError("`intensity_uncertainties` must be finite and >= 0.")

        if np.all(self._observed_intensities == 0):
            warnings.warn(
                "\n\n All observed intensities are zero. DEM solution will yield zero. "
                "Object created, but solving will return DEM=0. \n\n",
                stacklevel=2,
            )

        if np.any(self._observed_intensities < 0):
            bad = self._observed_intensities < 0
            bad_channels = [
                ch for ch, m in zip(self.observed_channel, bad, strict=False) if m
            ]
            bad_values = self._observed_intensities[bad]

            warnings.warn(
                (
                    "\n\nOne or more observed intensities are negative.\n"
                    "XRT intensity values are expected to be non-negative. "
                    "The solver will continue.\n\n"
                    f"Affected filters: {bad_channels}\n"
                    f"Affected intensities (DN): {bad_values}\n"
                ),
                category=UserWarning,
                stacklevel=2,
            )

        # warn if any value is >= 2500
        if np.any(self._observed_intensities >= 2500):
            bad = self._observed_intensities >= 2500
            bad_channels = [
                ch for ch, m in zip(self.observed_channel, bad, strict=False) if m
            ]
            bad_values = self._observed_intensities[bad]

            warnings.warn(
                (
                    "\n\nOne or more observed intensities are >= 2500 DN.\n"
                    "Note: XRT intensities can be provided as raw counts (DN) or as "
                    "exposure-normalized rates (DN/s). If your values are in DN/s, this "
                    "threshold may not apply and you can disregard this warning.\n\n"
                    "If your values are raw counts (DN): the Hinode/XRT CCD output linearity "
                    "is specified as deviation less than 1% up to 3000 DN (12-bit ADU). "
                    "Values near or above this limit may be non-linear or saturated and "
                    "could affect DEM results.\n"
                    'See XRT Blue Book, Table 2.4-3 and Section 2.4.5 "Charge Spreading":\n'
                    "https://xrt.cfa.harvard.edu/resources/documents/XRT_BlueBook/SolarB_bluebook.XRT.pdf\n\n"
                    f"Affected filters: {bad_channels}\n"
                    f"Affected intensities (DN): {bad_values}\n"
                ),
                category=UserWarning,
                stacklevel=2,
            )

    def __repr__(self):
        return (
            f"<XRTDEMIterative(filters={self.filter_names}, "
            f"logT={self._minimum_bound_temperature:.1f}–{self._maximum_bound_temperature:.1f}, logarithmic_temperature_step_size={self._logarithmic_temperature_step_size:.2f})>"
        )

    @property
    def observed_intensities(
        self,
    ) -> u.Quantity:
        """
        Observed intensities with engineering units.

        Returns
        -------
        `~astropy.units.Quantity`
            Intensities in DN/s/pix for each filter channel.
            Where "pix" means a one-arcsecond, full-resolution XRT pixel.
        """
        return self._observed_intensities * (u.DN / u.s)

    @property
    def filter_names(self):
        """
        List of filter names from the temperature responses.
        """
        return [r.filter_name for r in self.responses]

    @property
    def response_temperatures(self):
        """
        List of temperature grids (K) for each filter response.
        """
        return [r.temperature for r in self.responses]

    @property
    def response_values(self):
        """
        List of response values (DN cm^5 / pix / s) for each filter.
        """
        return [r.response for r in self.responses]

    @property
    def minimum_bound_temperature(self):
        """
        Lower bound of log10 temperature grid.
        """
        return self._minimum_bound_temperature

    @property
    def maximum_bound_temperature(self):
        """
        Upper bound of log10 temperature grid.
        """
        return self._maximum_bound_temperature

    @property
    def logarithmic_temperature_step_size(self):
        """
        Bin width of log10 temperature grid.
        """
        return self._logarithmic_temperature_step_size

    @property
    def min_observational_uncertainty(self):
        """
        Default - Minimum absolute observational intensity uncertainty applied to DN/s/pix when intensity uncertainty is not provided.
        """
        return 2 * (u.DN / u.s)

    @property
    def relative_uncertainty(self):
        """
        Relative uncertainty used to scale intensity if an uncertainty is not provided.
        Default is 0.03 (3%).
        """
        return 0.03

    @property
    def intensity_uncertainties(self) -> u.Quantity:
        """
        Return the intensity uncertainty values as a `~astropy.units.Quantity`.

        If the user supplied intensity_uncertainties, those values are returned.
        Otherwise a default model is used:

            sigma = max(0.03 * intensity, 2 DN/s/pix)

        This behavior mirrors the default uncertainty logic of the IDL routine
        :file:`xrt_dem_iterative2.pro`.

        Intensity uncertainties are in DN/s for each filter.

        For details, see:
        https://hesperia.gsfc.nasa.gov/ssw/hinode/xrt/idl/util/xrt_dem_iterative2.pro
        """
        if self._intensity_uncertainties is not None:
            return self._intensity_uncertainties * (u.DN / u.s)

        if not self._using_estimated_uncertainty:
            warnings.warn(
                (
                    "\n\n No intensity_uncertainties provided. Using default model: "
                    "max(relative-uncertainty * observed_intensity, min_observational_uncertainty)\n"
                    f"=> relative_uncertainty = {self.relative_uncertainty}, "
                    f"min_observational_uncertainty = {self.min_observational_uncertainty.value} DN/s\n"
                    "See: https://hesperia.gsfc.nasa.gov/ssw/hinode/xrt/idl/util/xrt_dem_iterative2.pro\n\n"
                ),
                category=UserWarning,
                stacklevel=2,
            )

        self._using_estimated_uncertainty = True

        # Fixed in units
        estimated = np.maximum(
            (self.relative_uncertainty * self._observed_intensities) * (u.DN / u.s),
            self.min_observational_uncertainty,
        )
        return estimated

    @property
    def monte_carlo_runs(self) -> int:
        """
        Return
        ------
        int
            Number of Monte Carlo runs to perform (0 = disabled).
        """
        return self._monte_carlo_runs

    @property
    def normalization_factor(self):
        """
        Scaling factor used during DEM optimization to stabilize the spline fit.
        Corresponds to ``normalization_factor`` in IDL (default ``1e21``).
        """
        return self._normalization_factor

    @property
    def max_iterations(self):
        """
        Maximum number of iterations allowed in the least-squares DEM solver
        (e.g., when using `lmfit.minimize <https://lmfit.github.io/lmfit-py/>`__). Default is 2000.
        """
        return self._max_iterations

    def create_logT_grid(self):
        """
        Construct the regular log10 temperature grid used for DEM calculations.

        This builds a uniformly spaced grid in :math:`\\log_{10}(T)` between
        ``minimum_bound_temperature`` and ``maximum_bound_temperature``, using
        ``logarithmic_temperature_step_size``. The linear temperature grid is then
        computed as :math:`T = 10^{\\log_{10}(T)}` in kelvin.

        Notes
        -----
        This mirrors the "regular logT grid" used by the IDL routine
        :file:`xrt_dem_iterative2.pro`.

        Attributes created
        ------------------
        logT : `~numpy.ndarray`
            The regular :math:`\\log_{10}(T)` grid (dimensionless).
        T : `~astropy.units.Quantity`
            The linear temperature grid in kelvin.
        dlogT : float
            Step size in :math:`\\log_{10}(T)`.
        dlnT : float
            Step size in :math:`\\ln(T)`, computed as ``np.log(10) * dlogT``.
        """
        # number of bins including endpoints - if default values are used - end value is 26
        self.n_bins = (
            round(
                (self._maximum_bound_temperature - self._minimum_bound_temperature)
                / self._logarithmic_temperature_step_size
            )
            + 1
        )

        # This matches the IDL temperature grid exactly. self.logT & self.T.
        # inclusive logT grid (IDL-style regular grid)
        # Units = 'log K. Runs from minimum_bound_temperature to Max_T with bin-width = DT

        # np.linspace over np.arange - simple reproduces that reliably:endpoint included, exact number of bins, and no accumulating floating-point drift - Best match to IDL
        self.logT = np.linspace(
            self._minimum_bound_temperature,
            self._maximum_bound_temperature,
            self.n_bins,
        )

        # linear temperature grid in Kelvin
        self.T = (10.0**self.logT) * u.K

        self.dlogT = float(
            self._logarithmic_temperature_step_size
        )  # scalar spacing (dimensionless and natural-log equivalent)

        self.dlnT = (
            np.log(10.0) * self.dlogT
        )  # for IDL-style integral DEM(T) * R(T) * T dlnT - IDL "regular logT grid"

    def _interpolate_responses_to_grid(self):
        """
        Interpolate all filter responses onto the solver's regular log10(T) grid.

        This constructs the response matrix used in the DEM forward model.
        Each filter's native temperature response (R(T)) is interpolated to the
        grid defined by self.logT. Extrapolated values outside the native
        response range are set to zero.

        Equivalent to the ``Res_Mat`` construction in the IDL routine xrt_dem_iterative2.pro.

        Notes
        -----
        - Response units (from XRTpy) are DN s^-1 pix^-1 cm^5.
        - Output matrix has shape (n_filters, n_temperatures).
        - Rows correspond to filters; columns correspond to temperature bins.

        IDL method of Interpolate emissivity.
        Interpolate all filter responses onto the common logT grid and build
        the response matrix. Equivalent to constructing ``Res_Mat`` in IDL's ``xrt_dem_iterative2.pro``.

        Attributes Created
        ------------------
        interpolated_responses : list of ndarray
        _response_matrix : ndarray
            Stacked filter responses on the uniform logT grid.
        """
        if not hasattr(self, "logT"):
            raise AttributeError(
                "Temperature grid missing. Call create_logT_grid() first."
            )

        rows = []
        for T_orig, R_orig in zip(
            self.response_temperatures, self.response_values, strict=False
        ):  # Make sure that R_orig.value is indeed in DN/s/pix per cm^5
            logT_orig = np.log10(T_orig.to_value(u.K))

            response_vals = R_orig.value

            interp_func = interp1d(
                logT_orig,
                response_vals,
                kind="linear",
                bounds_error=False,
                fill_value=0.0,
                assume_sorted=True,
            )
            rows.append(interp_func(self.logT))

        self.interpolated_responses = rows
        self._response_matrix = np.maximum(np.vstack(rows).astype(float), 0.0)

        # Store the physical unit for clarity
        self._response_unit = (u.DN / u.s / u.pix) * u.cm**5

        # Quick sanity check
        if self._response_matrix.shape != (len(self.responses), self.logT.size):
            raise RuntimeError("Interpolated response matrix has unexpected shape.")

    @property
    def response_matrix(self):
        """
        Response matrix (n_filters x n_temperatures) after interpolation.

        Units: DN s^-1 pix^-1 cm⁵ per emission measure.

        Equivalent to ``Res_Mat`` in IDL's :file:`xrt_dem_iterative2.pro`.

        Raises
        ------
        AttributeError
            If ``_interpolate_responses_to_grid()`` has not been called yet.
        """
        if not hasattr(self, "_response_matrix"):
            raise AttributeError(
                "Response matrix not available. Call _interpolate_responses_to_grid() first."
            )
        return self._response_matrix

    # DEM INITIALIZATION AND SOLVER METHODS

    def _estimate_initial_dem(self, cutoff: float = 1.0 / np.e) -> np.ndarray:
        """
        Compute an initial DEM estimate closely following the structure of the IDL routine xrt_dem_iter_estim.

        The IDL code performs a rough DEM estimate by evaluating intensities
        relative to response peaks, but xrt_dem_iterative2 ultimately replaces
        that estimate with a flat log10(DEM) curve before calling the solver.

        This method repeats the peak-finding logic for diagnostic purposes, but
        the final DEM passed into the solver is always:

            log10(DEM(T)) = 1.0  for all temperature bins

        which corresponds to DEM(T) = 10 in the solver's scaled units, i.e.
        10 * normalization_factor = 1e22 cm^-5 K^-1 with the default
        normalization. This reproduces the IDL initial condition exactly.

        Parameters
        ----------
        cutoff : float, optional
            Fraction of the peak response used to define the usable window
            around a channel's emissivity peak. Default is 1/e (approximately
            0.3679).

        Returns
        -------
        ndarray
            Initial log10(DEM) estimate on self.logT. This is always a flat
            array of ones (IDL-equivalent behavior).
        """
        if not hasattr(self, "logT"):
            raise AttributeError(
                "Temperature grid missing. Call create_logT_grid() first."
            )
        if not hasattr(self, "_response_matrix"):
            raise AttributeError(
                "Response matrix missing. Call _interpolate_responses_to_grid() first."
            )

        # Optional: store the peak-based estimates for diagnostics only.
        # These are NOT used to set the initial DEM (IDL overwrites them
        # with a flat DEM before handing off to the solver).
        t_peaks = []
        log_dem_estimates = []

        # Loop over each filter/channel with non-zero intensity
        for T_orig, R_orig, I_obs in zip(
            self.response_temperatures,
            self.response_values,
            self._observed_intensities,
            strict=False,
        ):
            logT_orig = np.log10(T_orig.to_value(u.K))
            # Make sure the response is in DN s^-1 pix^-1 per EM (cm^-5)
            R_vals = R_orig.to_value((u.DN / u.s / u.pix) * u.cm**5)

            if I_obs <= 0 or np.all(R_vals <= 0):
                continue  # skip unusable channel

            # 1. Peak location (logT)
            max_idx = np.argmax(R_vals)
            peak_val = R_vals[max_idx]
            t_peak_raw = logT_orig[max_idx]

            # Round to nearest grid step in logT, similar to round_off(..., 0.1)
            step = self._logarithmic_temperature_step_size
            t_peak = np.round(t_peak_raw / step) * step

            # 2. Good window (where R > cutoff * peak)
            good = np.where(R_vals > peak_val * cutoff)[0]
            if good.size < 1:
                continue

            # 3. Compute denominator integral: sum(T * R * dlnT)
            T_good = 10.0 ** logT_orig[good]  # [K]
            R_good = R_vals[good]
            # Native spacing in log10(T)
            if logT_orig.size > 1:
                dlogT_native = np.mean(np.diff(logT_orig))
            else:
                # Degenerate case; fall back to solver grid spacing
                dlogT_native = step
            dlnT_native = np.log(10.0) * dlogT_native
            denom = np.sum(T_good * R_good * dlnT_native)

            if denom <= 0:
                continue

            # 4. DEM estimate at the peak (for diagnostics only)
            dem_peak = I_obs / denom  # [cm^-5 K^-1]
            if dem_peak <= 0 or not np.isfinite(dem_peak):
                continue

            log_dem_est = np.log10(dem_peak)
            t_peaks.append(t_peak)
            log_dem_estimates.append(log_dem_est)

        # Compact duplicate peak temperatures by averaging (diagnostic only)
        if t_peaks:
            uniq = {}
            for t, val in zip(t_peaks, log_dem_estimates, strict=False):
                uniq.setdefault(t, []).append(val)
            t_peaks_uniq = np.array(sorted(uniq.keys()))
            log_dem_uniq = np.array([np.mean(uniq[t]) for t in t_peaks_uniq])
            # Store raw estimated peaks for debugging/inspection if desired
            self._raw_estimated_dem_peaks = (t_peaks_uniq, log_dem_uniq)
        else:
            self._raw_estimated_dem_peaks = (np.array([]), np.array([]))

        est_log_dem_on_grid = np.ones_like(self.logT)

        # Return the initial first guessed DEM
        # Store for later use by the solver
        self._initial_log_dem = est_log_dem_on_grid

        return est_log_dem_on_grid

    def _prepare_spline_system(self):
        """
        Prepare the spline-based DEM parameterization.

        This mirrors the IDL routine mp_prep and sets up all arrays needed by
        the least-squares solver, including:

        - self.n_spl          : number of spline knots
        - self.spline_logT    : knot positions (evenly spaced in log10(T))
        - self.spline_log_dem : initial values of log10(DEM) at each knot
        - self.pm_matrix      : response matrix multiplied by T * d(ln T)
        - self.weights        : 1.0 for non-zero intensity channels, 0.0 for zero-intensity channels
        - self.abundances     : all ones

        pm_matrix corresponds to:
            pm[i, j] = R_i(T_j) * T_j * d(ln T)

        which appears in the forward model:
            I_model_i = sum_j DEM(T_j) * pm[i, j]
        """

        # Number of channels
        n_line = len(self._observed_intensities)

        # IDL: n_spl = min(n_line - 1, 7)
        self.n_spl = min(max(n_line - 1, 1), 7)

        # Weights and abundances (IDL sets all =1)
        self.weights = np.where(self._observed_intensities != 0.0, 1.0, 0.0)
        self.abundances = np.ones(n_line, dtype=float)

        # pm_matrix = R(T) * T * dlnT     (IDL line: emis * 10^t * along(10^dt))
        # units - DN/s/pix/cm^5 * K * dLnT * DEM == DN/s/PIX
        T_linear = self.T.to_value(u.K)

        self.pm_matrix = (self._response_matrix * T_linear * self.dlnT).astype(float)

        # Knot positions are evenly spaced in logT (IDL spl_t)
        self.spline_logT = np.linspace(np.min(self.logT), np.max(self.logT), self.n_spl)

        # Initial spline DEM values: sample from initial logDEM grid -  IDL uses a cubic spline
        # (IDL spline(est_t, est_dem, spl_t))
        interp_init = interp1d(
            self.logT,
            self._initial_log_dem,  # IDL is flat logDEM = 1.0
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )

        self.spline_log_dem = interp_init(self.spline_logT)

    def _build_lmfit_parameters(self):
        """
        Build lmfit.Parameters object representing log10(DEM) at the spline knots.
        IDL applies a lower bound of -20 only (no upper bound).
        """

        if not hasattr(self, "spline_log_dem"):
            raise RuntimeError("Run _prepare_spline_system() first.")

        params = Parameters()

        for i in range(self.n_spl):
            params.add(
                f"knot_{i}",
                value=float(self.spline_log_dem[i]),
                min=-20.0,
                vary=True,
            )

        return params

    def _spline_basis(self) -> np.ndarray:
        """
        Return the matrix that maps knot values of log10(DEM) to log10(DEM) on self.logT.

        A natural cubic spline is linear in its knot values, so evaluating the
        spline through knot values ``y`` on ``self.logT`` equals ``B @ y``,
        where column ``j`` of ``B`` is the spline through the ``j``-th unit
        vector. Building ``B`` once avoids constructing a new spline on every
        residual evaluation of the least-squares fit.

        The matrix is cached, and rebuilt whenever ``self.spline_logT`` or
        ``self.logT`` change.

        Returns
        -------
        ndarray, shape (n_T, n_spl)
            The spline basis matrix. For ``n_spl == 1`` it is a column of
            ones, which gives a constant DEM.
        """
        cache = getattr(self, "_spline_basis_cache", None)
        if (
            cache is not None
            and np.array_equal(cache[0], self.spline_logT)
            and np.array_equal(cache[1], self.logT)
        ):
            return cache[2]

        if self.n_spl == 1:
            basis = np.ones((len(self.logT), 1))
        else:
            cs = CubicSpline(self.spline_logT, np.eye(self.n_spl), bc_type="natural")
            basis = cs(self.logT)

        self._spline_basis_cache = (
            np.array(self.spline_logT, copy=True),
            np.array(self.logT, copy=True),
            basis,
        )
        return basis

    def _reconstruct_dem_from_knots(self, params):
        """
        Construct DEM(T) on self.logT using spline of log10(DEM) at knot positions.
        Uses a natural cubic spline for n_spl >= 2, or a constant for n_spl == 1.
        """
        knot_vals = np.array([params[f"knot_{i}"].value for i in range(self.n_spl)])

        log_dem = self._spline_basis() @ knot_vals

        log_dem = np.clip(log_dem, -300.0, 300.0)
        dem = 10.0**log_dem
        return dem

    def _residuals(self, params):
        """
        Compute residuals for use by the least-squares optimizer.

        Residuals are computed as:
            residual_i = (I_model_i - I_observed_i) / sigma_i

        where:
            I_model = (pm_matrix @ DEM) * abundances

        Returns
        -------
        ndarray
            Residuals for each filter channel.
        """

        # 1. DEM(T)
        dem = self._reconstruct_dem_from_knots(params)

        # 2. Modeled intensities (IDL: i_mod = (dem ## pm) * abunds)
        i_mod = (self.pm_matrix @ dem) * self.abundances

        # 3. Observed (scaled)
        y_scaled = self.intensities_scaled  # i_obs / solv_factor
        sigma_scaled = self.sigma_scaled_intensity_uncertainties

        # 4. Residuals = (i_mod - y_obs) * weights / sigma
        residuals = (i_mod - y_scaled) * self.weights / sigma_scaled

        # chi^2 history, mostly for debugging
        chi2_val = np.sum(residuals**2)
        if not hasattr(self, "_iteration_chi2"):
            self._iteration_chi2 = []
        self._iteration_chi2.append(chi2_val)

        return residuals

    def _solve_single_dem(self, observed_intensities_vals: np.ndarray):
        """
        This method solves the DEM for one set of intensities only, without
        Monte Carlo perturbation.
        """

        nf = self._normalization_factor

        # 1. scaled obs/uncertainties
        self.intensities_scaled = observed_intensities_vals / nf
        sigma_phys = self.intensity_uncertainties.to_value(u.DN / u.s)
        self.sigma_scaled_intensity_uncertainties = sigma_phys / nf

        # 2. trivial nosolve case
        if np.all(self.intensities_scaled == 0.0):
            dem_model = np.zeros_like(self.logT)
            dem_phys = dem_model * nf
            modeled_intensities_phys = np.zeros_like(observed_intensities_vals)
            return dem_phys, modeled_intensities_phys, 0.0, None

        # 3. initial guess (log10 DEM_model on grid)
        init_log_dem = self._estimate_initial_dem()  # flat ~ 1.0 in IDL
        self._initial_log_dem = init_log_dem
        self._iteration_chi2 = []  # reset chi2 history for this solve pass

        # 4. spline system using that initial guess
        self._prepare_spline_system()
        self.weights = np.where(observed_intensities_vals != 0.0, 1.0, 0.0)
        params0 = self._build_lmfit_parameters()  # values = initial_log_dem at knots

        # 5. run minimizer
        result = minimize(
            self._residuals, params0, max_nfev=self._max_iterations
        )  # method='leastsq'
        # Note: lmfit's max_nfev caps function evaluations, while IDL MPFIT's
        # MAXITER caps iterations (each costs about n_spl + 1 evaluations).

        # Use the fitted values (result.params), not the starting values (params0).
        dem_model = self._reconstruct_dem_from_knots(result.params)  # DEM_model(T)
        dem_phys = dem_model * nf

        i_mod_scaled = (self.pm_matrix @ dem_model) * self.abundances
        modeled_intensities_phys = i_mod_scaled * nf

        resid = self._residuals(result.params)
        chisq = float(np.sum(resid**2))

        return dem_phys, modeled_intensities_phys, chisq, result

    def solve(self):
        """
        High-level DEM solver.

        Python analogue of IDL's :file:`xrt_dem_iterative2.pro`:

        1. Validate inputs.
        2. Build the logT grid and interpolate temperature responses.
        3. Solve ONE base DEM using the original (unperturbed) intensities.
        4. If Monte Carlo is requested (monte_carlo_runs > 0), perform N perturbed solves by adding Gaussian noise to the base intensities.
        5. Store all outputs on the instance for later analysis/plotting.

        After calling solve(), the following attributes are defined:

        Base solution
        -------------
        logT : ndarray (n_T,)
            log10 temperature grid [K].
        dem : ndarray (n_T,)
            Best-fit DEM(T) in physical units [cm^-5 K^-1].
        chisq : float
            Chi-square of the base fit (sum of squared residuals).
        modeled_intensities : ndarray (n_channels,)
            Best-fit modeled intensities in [DN s^-1 pix^-1].

        Monte Carlo products
        --------------------
        mc_dem : ndarray (N+1, n_T)
            DEM curves for base (row 0) and each Monte Carlo run (rows 1..N),
            in physical units [cm^-5 K^-1].
        mc_chisq : ndarray (N+1,)
            Chi-square values for base (index 0) and each MC run.
        mc_base_obs : ndarray (N+1, n_channels)
            Observed intensities [DN s^-1 pix^-1] for base + each MC run.
            Row 0 = original observation; rows 1..N = perturbed.
        mc_mod_obs : ndarray (N+1, n_channels)
            Modeled intensities [DN s^-1 pix^-1] corresponding to mc_dem.
        """

        # Validate inputs (IDL: argument checks near top)
        self.validate_inputs()

        # 1) Build logT grid and response matrix - IDL: regular logT grid + interpolated emissivities
        self.create_logT_grid()
        self._interpolate_responses_to_grid()

        # Base observed intensities in physical units [DN/s/pix]
        base_obs_phys = np.asarray(self._observed_intensities, dtype=float)

        # 2) Solve BASE DEM (unperturbed intensities) Corresponds to the first call to xrt_dem_iter_nowidget in IDL.

        dem_base, mod_base, chisq_base, base_result = self._solve_single_dem(
            observed_intensities_vals=base_obs_phys
        )

        # Store base solution
        self.dem = dem_base  # [cm^-5 K^-1]
        self.chisq = chisq_base  # chi-square
        self.modeled_intensities = mod_base  # [DN/s/pix]
        self._base_fit_result = base_result

        # 3) Allocate Monte Carlo arrays (IDL: base_obs, dem_out, chisq, mod_obs)

        n_T = self.logT.size
        n_ch = base_obs_phys.size
        N = self.monte_carlo_runs

        self.mc_dem = np.zeros((N + 1, n_T), dtype=float)
        self.mc_chisq = np.zeros((N + 1,), dtype=float)
        self.mc_base_obs = np.zeros((N + 1, n_ch), dtype=float)
        self.mc_mod_obs = np.zeros((N + 1, n_ch), dtype=float)

        # Row 0 = base solution (unperturbed)
        self.mc_dem[0, :] = dem_base
        self.mc_chisq[0] = chisq_base
        self.mc_base_obs[0, :] = base_obs_phys
        self.mc_mod_obs[0, :] = mod_base

        # 4 - Monte Carlo loop
        if N > 0:
            rng = np.random.default_rng()  # like IDL's systime(1) seeding

            # Intensity uncertainties in physical units [DN/s/pix]
            sigma_phys = self.intensity_uncertainties.to_value(u.DN / u.s)

            for ii in range(1, N + 1):
                print(f"  - Monte Carlo run {ii}/{N}", end="\r", flush=True)

                noise = rng.normal(loc=0.0, scale=sigma_phys, size=base_obs_phys.shape)
                obs_pert = base_obs_phys + noise
                obs_pert = np.maximum(obs_pert, 0.0)  # IDL: >0 to avoid negatives

                dem_i, mod_i, chisq_i, _ = self._solve_single_dem(
                    observed_intensities_vals=obs_pert
                )

                # 4c) Store Monte Carlo results
                self.mc_dem[ii, :] = dem_i
                self.mc_chisq[ii] = chisq_i
                self.mc_base_obs[ii, :] = obs_pert
                self.mc_mod_obs[ii, :] = mod_i

            print(f"  - Monte Carlo complete ({N} runs)     ")  # final line after loop
        return self.dem

    def plot_dem(self) -> None:
        """
        Plot the base DEM solution in log10 space.

        Runs `~xrtpy.xrt_dem_iterative.XRTDEMIterative.solve` first if the
        DEM has not been solved for yet. No Monte Carlo results are needed.
        """
        if not hasattr(self, "dem"):
            self.solve()

        logT = self.logT
        dem = np.asarray(self.dem, dtype=float)

        dem_safe = np.clip(dem, 1e-40, None)
        log_dem = np.log10(dem_safe)

        # Title
        filter_str = dem_plotting._build_filter_str(getattr(self, "filter_names", None))
        if filter_str:
            title = f"Hinode/XRT \u2014 Base DEM Solution\nFilters: {filter_str}"
        else:
            title = "Hinode/XRT \u2014 Base DEM Solution"

        fig, ax = plt.subplots(figsize=(8, 5))

        ax.step(
            logT,
            log_dem,
            where="mid",
            color="black",
            linewidth=2.0,
            label="Base DEM",
        )

        ax.set_xlabel(r"$\log_{10}\,T$  [K]")
        ax.set_ylabel(r"$\log_{10}$ DEM  [cm$^{-5}$ K$^{-1}$]")
        ax.set_title(title)
        ax.grid(visible=True, alpha=0.3)
        ax.set_xlim(np.min(logT), np.max(logT))

        # y-limits based on finite values
        finite = np.isfinite(log_dem)
        if np.any(finite):
            y = log_dem[finite]
            pad = 0.25 * (y.max() - y.min() + 1e-6)
            ax.set_ylim(y.min() - pad, y.max() + pad)

        ax.legend()

        # Uncertainty footnote - only shown when default model is active
        note = dem_plotting._uncertainty_note(self)
        if note:
            fig.text(
                0.5,
                0.01,
                note,
                ha="center",
                va="bottom",
                fontsize=8,
                color="gray",
                style="italic",
            )
            plt.tight_layout(rect=(0, 0.05, 1, 1))
        else:
            plt.tight_layout()

        plt.show()

    def plot_dem_mc(
        self,
        mc_color: str = "black",
        base_color: str = "#1E90FF",
        alpha_mc: float = 0.18,
        lw_mc: float = 1.0,
        lw_base: float = 2.0,
        figsize: tuple[float, float] = (9, 6),
    ) -> None:
        """
        Plot the base DEM solution together with the Monte Carlo ensemble.

        Runs `~xrtpy.xrt_dem_iterative.XRTDEMIterative.solve` first if the
        DEM has not been solved for yet. If there are no Monte Carlo results,
        only the base DEM is plotted.

        Parameters
        ----------
        mc_color : str, default: "black"
            Color of the Monte Carlo realization curves.
        base_color : str, default: "#1E90FF"
            Color of the base DEM curve.
        alpha_mc : float, default: 0.18
            Opacity of the Monte Carlo realization curves.
        lw_mc : float, default: 1.0
            Line width of the Monte Carlo realization curves.
        lw_base : float, default: 2.0
            Line width of the base DEM curve.
        figsize : tuple of float, default: (9, 6)
            Figure width and height in inches.
        """
        if not hasattr(self, "dem"):
            self.solve()

        logT = self.logT
        base_dem = np.asarray(self.dem, dtype=float)
        base_safe_dem = np.clip(base_dem, 1e-100, None)
        log_base_dem = np.log10(base_safe_dem)

        has_mc = hasattr(self, "mc_dem") and self.mc_dem is not None
        if has_mc:
            mc_dem = np.asarray(self.mc_dem, dtype=float)  # shape (N+1, n_T)
            N = max(0, mc_dem.shape[0] - 1)
        else:
            mc_dem = None
            N = 0

        # Title - filter string truncated to avoid overflow
        filter_str = dem_plotting._build_filter_str(getattr(self, "filter_names", None))
        if filter_str:
            title = f"Hinode/XRT \u2014 DEM with Monte Carlo\nFilters: {filter_str}"
        else:
            title = "Hinode/XRT \u2014 DEM with Monte Carlo"

        if N > 0:
            title += f"  ({N} MC realizations)"

        fig, ax = plt.subplots(figsize=figsize)

        # Plot MC curves first (so base DEM renders on top)
        mc_handle = None
        if mc_dem is not None and N > 0:
            for i in range(1, N + 1):
                dem_i = np.clip(mc_dem[i, :], 1e-100, None)
                (line,) = ax.step(
                    logT,
                    np.log10(dem_i),
                    where="mid",
                    color=mc_color,
                    alpha=alpha_mc,
                    linewidth=lw_mc,
                )
                if i == 1:
                    mc_handle = line  # keep only one handle for the legend

        # Base DEM on top
        (base_handle,) = ax.step(
            logT,
            log_base_dem,
            where="mid",
            color=base_color,
            linewidth=lw_base,
            label="Base DEM",
        )

        # Legend
        if has_mc and N > 0 and mc_handle is not None:
            # Separate legend swatch at full opacity; leaves the plotted MC curve unchanged
            mc_legend = Line2D([], [], color=mc_color, linewidth=lw_mc)
            ax.legend(
                handles=[base_handle, mc_legend],
                labels=["Base DEM", f"MC realizations (N={N})"],
            )
        else:
            ax.legend(handles=[base_handle], labels=["Base DEM"])

        ax.set_title(title)
        ax.set_xlabel(r"$\log_{10}\,T$  [K]")
        ax.set_ylabel(r"$\log_{10}$ DEM  [cm$^{-5}$ K$^{-1}$]")
        ax.grid(visible=True, alpha=0.3)
        ax.set_xlim(np.min(logT), np.max(logT))

        # y-limits - log_base_dem is already in log space
        logs = [log_base_dem]
        if mc_dem is not None and N > 0:
            logs.append(np.log10(np.clip(mc_dem[1:, :], 1e-100, None)).ravel())
        logs_all = np.concatenate(logs)

        finite = np.isfinite(logs_all)
        if np.any(finite):
            y = logs_all[finite]
            pad = 0.25 * (y.max() - y.min() + 1e-6)
            ax.set_ylim(y.min() - pad, y.max() + pad)

        # Uncertainty footnote - only shown when default model is active
        note = dem_plotting._uncertainty_note(self)
        if note:
            fig.text(
                0.5,
                0.01,
                note,
                ha="center",
                va="bottom",
                fontsize=8,
                color="gray",
                style="italic",
            )
            plt.tight_layout(rect=(0, 0.05, 1, 1))
        else:
            plt.tight_layout()

        plt.show()

    def summary(self):
        """
        Print a detailed, diagnostic summary of the DEM solver state.

        This provides:
            - Input observation details
            - Temperature grid configuration
            - Response matrix status
            - Spline system configuration
            - Base DEM fit results
            - Monte Carlo statistics (if available)
            - Available plotting helpers
        """

        print("\n" + "=" * 76)
        print("          XRTpy DEM Iterative — Solver Summary")
        print("=" * 76)

        print("\nINPUT DATA")
        print("-" * 70)
        print(f" Filters: {self.filter_names}")
        print(f" Number of channels: {len(self._observed_intensities)}")
        if self._intensity_uncertainties is not None:
            arr_str = np.array2string(
                np.array(self._intensity_uncertainties),
                precision=3,
                suppress_small=True,
                separator=", ",
            )
            msg = f"User-provided (DN/s):\n  {arr_str}"
        else:
            msg = "Auto-estimated (3% of I, min=2 DN/s)"

        print(f" Intensity uncertainties - {msg}")

        print("\nTEMPERATURE GRID")
        print("-" * 70)
        if hasattr(self, "logT"):
            print(
                f" logT range:              {self.logT[0]:.2f}  to  {self.logT[-1]:.2f}  [log10 K]"
            )
            print(f" Number of bins:          {len(self.logT)}")
            print(f" Grid spacing (dlogT):    {self.dlogT:.3f}")
            print(f" Natural log spacing:     {self.dlnT:.4f}")
        else:
            print(" Grid has not been constructed (call solve()).")

        print("\nRESPONSE MATRIX")
        print("-" * 70)
        if hasattr(self, "_response_matrix"):
            print(
                f" Shape:          {self._response_matrix.shape}  (n_filters x n_T_bins)"
            )
            print(f" Units:          {self._response_unit}")
            print(" Non-zero entries per filter:")
            for i, fname in enumerate(self.filter_names):
                n_nonzero = np.count_nonzero(self._response_matrix[i])
                peak_logT = self.logT[np.argmax(self._response_matrix[i])]
                print(
                    f"   {fname:<22}  non-zero bins: {n_nonzero:>3d}   peak at logT = {peak_logT:.2f}"
                )
        else:
            print(" Response matrix not constructed.")

        print("\nSOLVER CONFIGURATION")
        print("-" * 70)
        print(f" Normalization factor:     {self.normalization_factor:.2e}")
        print(f" Max iterations:           {self.max_iterations}")
        print(f" Monte Carlo runs:         {self.monte_carlo_runs}")
        if hasattr(self, "n_spl"):
            print(f" Number of spline knots:   {self.n_spl}")
            print(f" Knot positions (logT):    {np.round(self.spline_logT, 3)}")
        else:
            print(" Spline system not prepared yet.")

        print("\nBASE DEM SOLUTION")
        print("-" * 70)
        if hasattr(self, "dem"):
            log_dem = np.log10(np.clip(self.dem, 1e-99, None))
            peak_idx = np.argmax(self.dem)
            peak_logT = self.logT[peak_idx]
            peak_dem = self.dem[peak_idx]

            n_dof = (
                max(1, len(self._observed_intensities) - self.n_spl)
                if hasattr(self, "n_spl")
                else len(self._observed_intensities)
            )
            reduced_chi2 = self.chisq / n_dof

            print(f" DEM shape:               {self.dem.shape}")
            print(
                f" Peak DEM:                {peak_dem:.4e}  at logT = {peak_logT:.2f}  [cm⁻⁵ K⁻¹]"
            )
            print(
                f" log10(DEM) range:        {log_dem.min():.2f}  to  {log_dem.max():.2f}"
            )
            print(f" Chi-square:              {self.chisq:.4e}")
            print(f" Reduced chi-square:      {reduced_chi2:.4e}  (chi2 / {n_dof} dof)")
        else:
            print(" No DEM solution computed yet (call solve()).")

        print("\nMONTE CARLO ENSEMBLE")
        print("-" * 70)
        if hasattr(self, "mc_dem"):
            N = self.mc_dem.shape[0] - 1
            print(f" MC realizations:         {N}")
            if N == 0:
                print(" MC array allocated but N=0 (no Monte Carlo runs performed).")
        else:
            print(" No Monte Carlo results available.")

        print("\nPLOTTING HELPERS")
        print("-" * 76)
        print(" • solver.plot_dem()     – Base DEM only")
        print(" • solver.plot_dem_mc()  – Base DEM + MC ensemble")
        print("\n" + "=" * 76 + "\n")
