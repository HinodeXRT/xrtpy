import importlib
import subprocess
import sys

import pytest

import xrtpy


@pytest.mark.parametrize(
    "subpackage", ["image_correction", "response", "util", "xrt_dem_iterative"]
)
def test_subpackage_is_attribute(subpackage: str) -> None:
    assert subpackage in xrtpy.__all__
    assert getattr(xrtpy, subpackage) is importlib.import_module(f"xrtpy.{subpackage}")


def test_subpackages_available_after_import_xrtpy() -> None:
    """Check in a fresh interpreter, since other tests import the subpackages."""
    code = (
        "import xrtpy; "
        "xrtpy.image_correction.deconvolve; "
        "xrtpy.util.epoch; "
        "xrtpy.xrt_dem_iterative.XRTDEMIterative"
    )
    subprocess.run([sys.executable, "-c", code], check=True)  # noqa: S603
