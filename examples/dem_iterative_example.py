"""
Iterative DEM with Hinode/XRT
=============================

This example shows how to compute a differential emission measure (DEM)
from Hinode/XRT multi-filter observations using the XRTpy iterative solver.

The intensities used here are synthetic: they were computed from a known
DEM for six XRT filters on 2008-10-10, with uncertainties of about 3%.

Inputs
------
- Filter names
- Observation date (for temperature response computation)
- Observed intensities in DN/s/pix
- Intensity uncertainties in DN/s/pix (optional)
"""

from xrtpy.response.tools import generate_temperature_responses
from xrtpy.xrt_dem_iterative import XRTDEMIterative

# %%
# 1) Choose filters + observation date
filters = ["Al-mesh", "Al-poly", "Be-thin", "Be-thick", "Al-med", "Al-poly/Ti-poly"]
observation_date = "2008-10-10T00:00:00"

# %%
# 2) Provide observed intensities and their uncertainties (DN/s/pix)
# With your own data, replace these with values measured per filter.
intensities = [
    454.427,  # Al-mesh
    460.036,  # Al-poly
    108.630,  # Be-thin
    0.0327896,  # Be-thick
    9.38534,  # Al-med
    156.764,  # Al-poly/Ti-poly
]
intensity_uncertainties = [13.7182, 13.8002, 3.35581, 0.00872022, 0.293540, 4.79629]

# %%
# 3) Generate temperature response functions for the selected filters
responses = generate_temperature_responses(filters, observation_date)

# %%
# 4) Run the DEM solver (base solution)
# ``intensity_uncertainties`` is optional. If it is not provided, a default
# model is used: max(0.03 * intensity, 2 DN/s/pix).
dem_solver = XRTDEMIterative(
    observed_channel=filters,
    observed_intensities=intensities,
    temperature_responses=responses,
    intensity_uncertainties=intensity_uncertainties,
)

dem_solver.solve()

# %%
# 5) Inspect results
dem_solver.summary()

# Access results directly for your own analysis:
dem = dem_solver.dem  # DEM(T) array [cm^-5 K^-1]
logT = dem_solver.logT  # log10 temperature grid [K]

# %%
# 6) Plot DEM
dem_solver.plot_dem()  # ty: ignore[missing-attribute]

# %%
# 7) Monte Carlo uncertainty estimate (optional)
# Re-run the solver with Monte Carlo to estimate DEM uncertainties.
# Each run perturbs the observed intensities by their uncertainties
# and re-solves, producing an ensemble of DEM curves.
dem_solver_mc = XRTDEMIterative(
    observed_channel=filters,
    observed_intensities=intensities,
    temperature_responses=responses,
    intensity_uncertainties=intensity_uncertainties,
    monte_carlo_runs=100,
)

dem_solver_mc.solve()
dem_solver_mc.plot_dem_mc()  # ty: ignore[missing-attribute]
