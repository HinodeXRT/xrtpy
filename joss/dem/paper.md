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

The Sun's outer atmosphere, the corona, contains plasma at a wide range of temperatures, from below one million to more than ten million kelvin. Knowing how much plasma exists at each temperature helps scientists understand how the corona is heated and what drives solar flares and other solar activity. This distribution of plasma with temperature is called the differential emission measure (DEM). It cannot be observed directly, so we estimate it from soft X-ray images taken through several filters, each sensitive to a different range of temperatures.

The X-Ray Telescope (XRT) [@Golub:2007] on the Hinode spacecraft [@Kosugi:2007] has taken such images since 2006. XRTpy is an open-source Python package for analyzing XRT data [@Velasquez2024]. This paper presents `XRTDEMIterative`, the DEM solver introduced in XRTpy v0.6.0. It is a Python implementation of `xrt_dem_iterative2.pro`, a routine long used by the XRT community in the Interactive Data Language (IDL).

Given the intensities measured in a set of XRT filters and the matching temperature responses, the solver describes the DEM as a smooth spline curve. It adjusts that curve by least-squares fitting until the predicted intensities best match the observed ones. Optional Monte Carlo runs repeat the fit with intensities varied within their uncertainties, showing how well the data constrain the solution at each temperature.

# Statement of need

<!-- The problem, who it's for, and why IDL-only is a barrier. -->

# State of the field

<!-- Other DEM tools, and why this was built in XRTpy. -->

# Software design

<!-- Main design choices and trade-offs, and differences from IDL. -->

# Research impact statement

<!-- Evidence of real use, plus the 162-DEM validation. -->

# AI usage disclosure

<!-- Tools, versions, where and how used, and how output was checked. Used for testing/comparsion  -->

# Acknowledgements

<!-- NASA Grant 80NSSC26K0013. -->

# References