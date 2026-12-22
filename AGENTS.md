# AGENTS.md

This file provides guidance to AI coding agents working with code in this repository.

XRTpy analyzes observations from the X-Ray Telescope (XRT) on the Hinode spacecraft. It ports, and is validated against, [SolarSoft IDL](https://www.lmsal.com/solarsoft/) routines.

## Commands

nox (with the uv backend) runs tests, linting, builds and docs, the same way CI does (`.github/workflows/ci.yml`).

```sh
nox -s 'tests-3.15(all)'          # full test suite (also: (cov), (lowest-direct))
nox -s 'tests-3.15(all)' -- xrtpy/response/tests/test_channel.py::test_name  # one test
nox -s lint                       # all pre-commit hooks on all files
nox -s docs                       # Sphinx with -W -n (warnings and nitpicky refs are errors)
nox -s docs-no-examples           # same, without running the gallery examples (~15 s)
nox -s build                      # uv build + twine check
nox -s typecheck                  # static type checking with ty
```

- Running pytest directly needs the `tests` extra, because `[tool.pytest]` in `pyproject.toml` turns on `doctest_plus` from pytest-doctestplus, which pytest-astropy installs: `uv run --extra tests pytest xrtpy/response`.
- pytest is configured with native TOML types in `[tool.pytest]` in `pyproject.toml`, which requires pytest 9.2 or later. Don't add `[tool.pytest.ini_options]` or a `pytest.ini`. The configuration collects tests and RST doctests from `xrtpy` and `docs`, and sets `strict = true`. Warnings are errors, except in the `lowest-direct` nox sessions; ignore expected ones in `filterwarnings`.
- The `tests` nox sessions run doctests only for the newest supported Python (`maxpython` in `noxfile.py`).
- Docs are built with `docpython` in `noxfile.py`, which must match `build.tools.python` in `.readthedocs.yaml` and be a version that Read the Docs supports. Wait about six months after a new Python release before switching to it.
- The IDL comparison tests in `xrtpy/xrt_dem_iterative/tests/physical_data_testing/` are excluded by `norecursedirs` and from coverage. Run them by passing that path to pytest explicitly. They discover `.sav` cases in `data/validation/` automatically.
- Docs build the gallery by executing every script in `examples/` (sphinx-gallery), so changes to the public API can break the docs build.
  - Read the Docs builds of pull requests don't run the examples that download data (`DOWNLOADING_EXAMPLES` in `docs/conf.py`) unless the pull request changes a path in `WATCHED_PATHS`. Their preview pages show code without output. All other builds, including `nox -s docs` and the `latest` and `stable` versions, run every example.
  - To fix documentation build problems that aren't related to the examples (such as broken cross-references, Sphinx warnings or reST errors), use `nox -s docs-no-examples`. It skips running the gallery examples (`-D plot_gallery=0`), so it takes about 15 seconds and downloads no data instead of taking several minutes. Run `nox -s docs` when a change could affect the examples or their output.
  - When adding an example that downloads data, add it to `DOWNLOADING_EXAMPLES`. To keep an example from ever running, start its filename with `skip_`.

## Architecture

The core is a chain of classes in `xrtpy/response/`, each built on the previous one:

1. `channel.py`: `Channel` and its components (`Filter`, `EntranceFilter`, `Mirror`, `CCD`, `Geometry`) read instrument properties from the SolarSoft file `response/data/xrt_channels_v0017.genx` at import time. `resolve_filter_name` normalizes filter names.
1. `effective_area.py`: `EffectiveAreaFundamental(filter_name, observation_date)` combines channel transmission with time-dependent contamination on the CCD and filters (`xrt_contam_on_ccd.sav`, `xrt_contam_on_filter.geny`) and the DEHP optical constants (`n_DEHP.txt`). It accepts single filters and filter-wheel combinations like `"Al-poly/Ti-poly"` through `parse_filter_input`. The filter-wheel index mappings at the top of the module must match the `.genx` channel order.
1. `temperature_response.py`: `TemperatureResponseFundamental(filter_name, observation_date, abundance_model)` integrates the effective area against CHIANTI emission spectra (`XRT_emiss_model.*.geny`; coronal, photospheric or hybrid abundances).
1. Consumers of temperature responses:
   - `temperature_from_filter_ratio.py`: the filter-ratio temperature and emission measure method on pairs of sunpy Maps (counterpart of IDL [`xrt_teem.pro`](https://hesperia.gsfc.nasa.gov/ssw/hinode/xrt/idl/response/xrt_teem.pro); its docstring notes where behavior differs).
   - `response/tools/multi_filter_response.py`: `generate_temperature_responses` builds responses for several filters at once.
   - `xrtpy/xrt_dem_iterative/`: `XRTDEMIterative`, a port of IDL [`xrt_dem_iterative2.pro`](https://hesperia.gsfc.nasa.gov/ssw/hinode/xrt/idl/util/xrt_dem_iterative2.pro) (spline-parameterized DEM fit with lmfit, optional Monte Carlo errors). `dem_plotting.py` holds its plotting.

Other subpackages:

- `xrtpy/image_correction/`: `deconvolve` (PSF deconvolution) and `remove_lightleak` for sunpy Maps. Both download their reference files (PSFs, light-leak images) from SolarSoft mirrors (`xrtpy.util.SSW_MIRRORS`) through `sunpy.data.manager`, so their tests need network access.
- `xrtpy/util/`: time handling (`time.epoch`, the XRT mission epoch used in contamination interpolation), filter validation, filename-to-archive path, and `make_exposure_map`, which downloads files at run time.

Most tests compare XRTpy output against reference values produced by SolarSoft IDL, stored under `xrtpy/*/tests/data/` (for example, effective areas and temperature responses for each filter and abundance model). `IDL_scripts/IDL_test_scripts/` holds the IDL scripts that generate them. `xrt_dem_validation/` holds synthetic DEM validation data (truth DEMs, intensities, Monte Carlo results) that is separate from the test suite.

The scripts in `xrt_dem_validation/` and `IDL_scripts/` should not be run without asking for confirmation first (since they are not part of the package).

## Conventions

- Public functions and classes use `astropy.units` Quantities; properties annotate their return units with `typing.Annotated` (for example, `-> Annotated[u.Quantity, u.cm**2]`). Don't use `-> u.Quantity[u.cm**2]` or `-> u.cm**2`: ty rejects them. `@u.quantity_input` checks units at runtime, and the partial stub in `typings/astropy-stubs/` lets ty see the signatures of the functions it decorates.
- Supported Python is `>=3.13`. CI tests 3.13 (lowest-direct dependency resolution) through 3.15.
- The version is set statically in `pyproject.toml` (build backend `uv_build`); `xrtpy.__version__` comes from `importlib.metadata`.
- New package data files go inside the package directory; `uv_build` includes them automatically. Package tests are excluded from the wheel.
- Add changelog entries directly to `docs/changelog/<version>.rst` for the upcoming release, where `<version>` is the `version` in `pyproject.toml` (a workflow bumps it to the next development version after each release). Don't add files to `changelog/`.
  - Put each entry as a bullet under the matching section heading in that file (such as "New Features", "Bug Fixes", "Deprecations and Removals", "Documentation Updates" or "Testing and Infrastructure"), adding the section if needed.
  - End each entry with a link to its pull request, like `` (`#367 <https://github.com/HinodeXRT/xrtpy/pull/367>`__) ``.
  - If the file doesn't exist yet, create it with the title `XRTpy v<version>` and add it to the top of the toctree in `docs/changelog/index.rst`.
  - Trivial changes that don't affect end users, such as small fixes to tests, continuous integration or development tooling, don't need a changelog entry.
- pre-commit runs ruff (check and format), codespell, typos, blacken-docs, sphinx-lint, mdformat and pyproject-fmt. Add spelling false positives to `[tool.codespell]` in `pyproject.toml` or to `_typos.toml`. The `name-tests-test` hook requires test files to be named `test_*.py`.
