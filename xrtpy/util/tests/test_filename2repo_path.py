import pytest

from xrtpy.util.filename2repo_path import filename2repo_path


@pytest.mark.parametrize(
    ("filename", "expected"),
    [
        (
            "L1_XRT20150101_120004.1.fits",
            "https://xrt.cfa.harvard.edu/level1/2015/01/01/H1200/",
        ),
        (
            "2015_01_01__12_00_04_000__HINODE_XRT.jp2",
            "https://xrt.cfa.harvard.edu/data_products/jp2/2015/01/01/H1200/",
        ),
    ],
)
def test_filename2repo_path(filename: str, expected: str) -> None:
    assert filename2repo_path(filename) == expected


def test_filename2repo_path_join() -> None:
    filename = "2015_01_01__12_00_04_000__HINODE_XRT.jp2"
    expected = (
        f"https://xrt.cfa.harvard.edu/data_products/jp2/2015/01/01/H1200/{filename}"
    )
    assert filename2repo_path(filename, join=True) == expected
