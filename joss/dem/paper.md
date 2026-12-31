---
title: 'XRTDEMIterative: Differential Emission Measure Analysis for Hinode/XRT in XRTpy'

tags:
  - Python
  - astronomy
  - solar physics
  - heliophysics
  - X-ray
  - differential emission measure

authors:
  - name: Joy Velasquez
    orcid: 0009-0005-4804-0946
    affiliation: "1"
    corresponding: true
  - name: Nicholas A. Murphy
    orcid: 0000-0001-6628-8033
    affiliation: "1"
  - name: Katharine K. Reeves
    orcid: 0000-0002-6903-6832
    affiliation: "1"
  - name: Mark Weber
    orcid: 0000-0001-7098-7064
    affiliation: "1"

affiliations:
  - name: Center for Astrophysics | Harvard & Smithsonian, 60 Garden Street, Cambridge, MA, USA
    index: 1

date: 1 January 2027
bibliography: paper.bib
---


# Summary

# Summary

The Sun's outer atmosphere, the corona, contains plasma spanning a wide range of temperatures, from below one million to more than ten million kelvin. Knowing how much plasma exists at each temperature helps scientists understand how the corona is heated and what drives solar flares and other solar activity. This temperature distribution—known as the differential emission measure (DEM)—cannot be observed directly. Instead, it is reconstructed from soft X-ray images taken through multiple filters, each sensitive to a different temperature range.

The X-Ray Telescope (XRT) [@Golub:2007] aboard the Hinode spacecraft [@Kosugi:2007] has captured these observations since 2006. XRTpy is an open-source Python package for analyzing Hinode/XRT data [@Velasquez2024]. This paper introduces `XRTDEMIterative`, a DEM solver added in XRTpy v0.6.0. It provides a Python implementation of `xrt_dem_iterative2.pro`, a widely used routine from the SolarSoft Interactive Data Language (IDL) library.

Given observed intensities across a set of XRT filters and their corresponding temperature responses, `XRTDEMIterative` models the DEM as a smooth spline curve and uses least-squares forward-fitting to match the observations. Optional Monte Carlo iterations repeat the fit while varying intensities within their measurement uncertainties, showing how well the data constrain the solution at each temperature. Integrating this solver into XRTpy maintains continuity with established XRT analysis methods while improving the accessibility and reproducibility of coronal thermal diagnostics in the open-source Python heliophysics ecosystem.



# Statement of need
# Statement of need

Determining the thermal structure of the solar corona is essential for studying coronal heating, active region evolution, and solar flares. XRT's nine X-ray filters cover a wide range of temperature sensitivities, making the instrument well suited for this work [@Weber:2004]. Earlier versions of XRTpy could compute instrumental temperature response functions and estimate coronal temperatures using the filter-ratio method [@Velasquez2024]. However, the filter-ratio method assumes the plasma has a single temperature, whereas coronal structures often contain plasma at multiple temperatures along the line of sight—requiring full DEM analysis.

Until now, the established DEM routine for XRT, `xrt_dem_iterative2.pro`, was only available through SolarSoft in IDL. Because IDL is proprietary and requires a paid license, it limits who can run the analysis, makes results harder to reproduce, and forced Python users to leave their workflow and finish their analysis in IDL.

`XRTDEMIterative` removes that barrier. Users can now compute XRT temperature responses, reconstruct the DEM, and estimate its uncertainty within a single open-source Python package. It is intended for solar physicists working with XRT data—including students and researchers without access to IDL, as well as current IDL users migrating their workflows to Python. Because XRTpy builds on the wider scientific Python ecosystem, including SunPy [@SunPy:2020], DEM results integrate directly into existing Python workflows and support interoperability with complementary heliophysics tools.



# State of the field



Several open-source Python tools can already estimate DEMs. `demregpy` implements the regularized inversion method of @Hannah:2012. EMToolKit [@EMToolKit] is a framework for calculating and visualizing DEMs, and includes the method of @Plowman:2020. SunKit-DEM [@sunkit-dem] defines a common interface for DEM methods, but it is currently unmaintained and provides little functionality for computing DEMs itself.

None of these packages provides the method in `xrt_dem_iterative2.pro`, which is widely used for XRT analysis and has been available only in IDL. This matters because DEM results depend on the method and its assumptions [@DelZanna:2018]. Researchers who want to reproduce or extend earlier XRT studies in Python need this specific method, not only a general DEM solver. `XRTDEMIterative` fills that gap and complements the existing tools by giving users another method for comparison.

We added the solver to XRTpy, rather than contributing it to one of these packages or creating a new one, because it depends closely on XRT's filter definitions and temperature responses, which XRTpy already provides. This also lets users carry out the full analysis, from instrument response to DEM, in one tested package maintained by members of the XRT team.

# State of the field

Reconstructing a DEM is an ill-posed inverse problem, meaning multiple numerical approaches have been developed—including spline-based forward fitting [@Weber:2004], regularized inversion [@Hannah:2012], and sparse inversion [@Cheung:2015]. Because these methods differ in their assumptions and treatment of uncertainties, DEM results depend on the chosen algorithm [@DelZanna:2018].

Several open-source Python tools already exist for DEM analysis. `demregpy` implements the regularized inversion method of @Hannah:2012, while `EMToolKit` [@EMToolKit] provides a framework for calculating and visualizing DEMs that includes the method of @Plowman:2020. `sunkit-dem` [@sunkit-dem] focuses on defining a common interface for DEM methods within the SunPy ecosystem rather than providing built-in solvers.

None of these packages implements the spline-based forward-fitting method of `xrt_dem_iterative2.pro`, which is widely used for XRT analysis and was previously available only in IDL. Researchers who want to reproduce or extend earlier XRT studies in Python need this specific method—not just a general DEM solver. `XRTDEMIterative` fills that gap, with emphasis on numerical verification against the original IDL routine, while complementing existing Python tools by giving users another method for comparison.

We added the solver directly to XRTpy rather than creating a standalone package or contributing it elsewhere because it depends closely on XRT's filter definitions and temperature responses, which XRTpy already provides. This allows users to run the full workflow—from instrument response to DEM—within a single tested package maintained by members of the XRT team.

# Software design

The DEM solver is implemented through the `XRTDEMIterative` class in the `xrtpy.xrt_dem_iterative` subpackage. It follows the forward-fitting methodology of `xrt_dem_iterative2.pro`, but is not a line-by-line translation. We preserved the core elements of the method—including the uniform $\log_{10}(T)$ grid, flat initial DEM, and default intensity uncertainties—while replacing IDL-specific dependencies with maintained, open-source Python libraries. This makes the solver easier to install, test, and extend, while acknowledging that numerical results can differ slightly from IDL.

The observed intensity $I_i$ in the $i$th filter channel is related to the DEM through the filter's temperature response $R_i(T)$:

$$
I_i = \int R_i(T)\,\mathrm{DEM}(T)\,dT.
$$

Because there are typically far more temperature bins than filters, inverting this equation has no unique solution. `XRTDEMIterative` handles this by parameterizing $\log_{10}(\mathrm{DEM})$ as a smooth spline with a small number of adjustable knots: one fewer than the number of filters, up to seven. This guarantees a positive, smooth DEM at the cost of not resolving fine temperature structure. 

The spline knots are optimized via nonlinear least-squares fitting using `lmfit` [@lmfit] in place of IDL's `MPFIT`, and the spline itself uses SciPy's natural `CubicSpline` [@SciPy:2020] rather than IDL's tension spline. Together with minor differences between XRTpy and SolarSoft temperature responses, these choices are the main known sources of disagreement—primarily in temperature ranges that are poorly constrained by the observations—and are documented in the package.

By design, temperature responses are passed to `XRTDEMIterative` as XRTpy objects rather than computed internally, allowing users to inspect responses and select the observation date and abundance model before fitting. When Monte Carlo runs are requested to propagate measurement uncertainties, every individual solution is stored rather than just summary statistics, so users can inspect the full spread of results. The repository also includes 162 synthetic DEMs with known solutions, alongside IDL and XRTpy outputs and comparison scripts for verification.


# Research impact statement

XRTpy is already used in published solar physics research. @Cranmer:2026 used its temperature responses to test theories of coronal heating, and @Sand:2026 used it to analyze XRT observations of a hot ultraviolet burst. @Xie:2025a used its effective areas in a DEM study of a solar flare, and @Xie:2025b used its image deconvolution and filter-ratio tools to study plasma flows above a filament eruption. These studies relied on XRT responses, temperature diagnostics, or DEMs—capabilities that `XRTDEMIterative` now brings together in one open-source package.

To verify the solver's reliability, we tested it on a suite of 162 synthetic DEMs with known solutions—spanning single-peaked and multipeaked distributions of varying widths and peak temperatures—using simulated intensities across 14 XRT filter channels. For each case, we ran a baseline reconstruction and 1,000 Monte Carlo realizations in both Python and IDL. In v0.6.0, the best fit reproduced the input intensities with $\chi^2 < 1$ in 117 of the 162 cases. The synthetic datasets, IDL outputs, and comparison scripts are included in the repository so others can reproduce these tests or benchmark other DEM methods.

# AI usage disclosure

<!-- Tools, versions, where and how used, and how output was checked. Used for testing/comparsion  -->

# Acknowledgements

<!-- NASA Grant 80NSSC26K0013. -->

# References