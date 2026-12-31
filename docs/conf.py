"""
Configuration file for the Sphinx documentation builder.
"""

# -- stdlib imports ------------------------------------------------------------
import os
import re
import subprocess
import warnings
from datetime import UTC, datetime
from pathlib import Path

from packaging.version import Version

# -- Read the Docs Specific Configuration --------------------------------------
# This needs to be done before xrtpy is imported
on_rtd = os.environ.get("READTHEDOCS", None) == "True"
if on_rtd:
    os.environ["SUNPY_CONFIGDIR"] = "/home/docs/"
    os.environ["HOME"] = "/home/docs/"
    os.environ["LANG"] = "C"
    os.environ["LC_ALL"] = "C"
    os.environ["PARFIVE_HIDE_PROGRESS"] = "True"

# -- Imports -------------------------------------------------------------------
import astropy.units as u
from astropy.utils.exceptions import AstropyDeprecationWarning
from matplotlib import MatplotlibDeprecationWarning
from sunpy.util.exceptions import (
    SunpyDeprecationWarning,
    SunpyPendingDeprecationWarning,
)

# -- Project information -------------------------------------------------------
project = "XRTpy"
author = "Joy Velasquez, Nick Murphy, and Jonathan Slavin"
copyright = f"2021-{datetime.now(tz=UTC).year}, {author}"

# The full version, including alpha/beta/rc tags
from xrtpy import __version__

_version_ = Version(__version__)
# NOTE: Avoid "post" appearing in version string in rendered docs
if _version_.is_postrelease:
    version = release = f"{_version_.major}.{_version_.minor}.{_version_.micro}"
else:
    version = release = str(_version_)
is_development = _version_.is_devrelease
# -- General configuration ---------------------------------------------------

# We want to make sure all the following warnings fail the build
warnings.filterwarnings("error", category=SunpyDeprecationWarning)
warnings.filterwarnings("error", category=SunpyPendingDeprecationWarning)
warnings.filterwarnings("error", category=MatplotlibDeprecationWarning)
warnings.filterwarnings("error", category=AstropyDeprecationWarning)

# For the linkcheck
linkcheck_allowed_redirects = {
    r"https://doi\.org/.+": r"https://.+",  # DOI links are more persistent
    r"https://docs.+\.org": r"https://docs.+\.org/en/.+",
    r"https://docs.+\.io": r"https://docs.+\.io/en/.+",
    r"https://docs.+\.com": r"https://docs.+\.com/en/.+",
    r"https://docs.+\.dev": r"https://docs.+\.dev/en/.+",
    r"https://.+\.readthedocs\.io": r"https://.+\.readthedocs\.io/en/.+",
    r"https://.+/github\.io": r"https://.+/github\.io/en/.+",
    r"https://pip\.pypa\.io": r"https://pip\.pypa\.io/en/.+",
    r"https://www.python.org/dev/peps/pep.+": "https://peps.python.org/pep.+",
}
linkcheck_anchors = True
linkcheck_anchors_ignore = []

# sphinxext-opengraph
ogp_image = "https://raw.githubusercontent.com/HinodeXRT/xrtpy/main/docs/_static/images/xrtpy_logo.png"
ogp_use_first_image = True
ogp_description_length = 160
ogp_custom_meta_tags = ('<meta property="og:ignore_canonical" content="true" />',)

# Suppress warnings about overriding directives as we overload some of the
# doctest extensions.
suppress_warnings = [
    "app.add_directive",
]

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named "sphinx.ext.*") or your custom
# ones.
extensions = [
    "sphinx_automodapi.automodapi",
    "sphinx_automodapi.smart_resolver",
    "sphinx_copybutton",
    "sphinx_gallery.gen_gallery",
    "sphinx_issues",
    "sphinx.ext.autodoc",
    "sphinx.ext.coverage",
    "sphinx.ext.doctest",
    "sphinx.ext.inheritance_diagram",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    "sphinx.ext.todo",
    "sphinx.ext.viewcode",
    "sphinxcontrib.bibtex",
    "sphinxext.opengraph",
]

# Set automodapi to generate files inside the generated directory
automodapi_toctreedirnm = "generated/api"

# Add any paths that contain templates here, relative to this directory.
# templates_path = ["_templates"]

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.

# Add any extra paths that contain custom files (such as robots.txt or
# .htaccess) here, relative to this directory. These files are copied
# directly to the root of the documentation.
# html_extra_path = ['robots.txt']

exclude_patterns = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    "_links.rst",
    "_substitutions.rst",
]

# The suffix(es) of source filenames.
# You can specify multiple suffix as a list of string:
source_suffix = ".rst"

# The master toctree document.
master_doc = "index"

# The reST default role (used for this markup: `text`) to use for all
# documents. Set to the "smart" one.
default_role = "obj"

# Disable having a separate return type row
napoleon_use_rtype = False

# Disable google style docstrings
napoleon_google_docstring = False

# Disable the use of param, which prevents a distinct "Other Parameters" section
napoleon_use_param = False

# Enable nitpicky mode, which forces links to be non-broken
nitpicky = True
# This is not used. See docs/nitpick-exceptions file for the actual listing.
nitpick_ignore = []
with Path("nitpick-exceptions").open() as f:
    for line in f:
        if line.strip() == "" or line.startswith("#"):
            continue
        dtype, target = line.split(None, 1)
        target = target.strip()
        nitpick_ignore.append((dtype, target))

bibtex_bibfiles = ["bibliography.bib"]
bibtex_default_style = "plain"
bibtex_reference_style = "author_year"
bibtex_cite_id = "{key}"

# This is added to the end of RST files — a good place to put substitutions to be used globally.
rst_epilog = ""
for epilog_file in ["_links.rst", "_substitutions.rst"]:
    with Path(epilog_file).open() as file:
        rst_epilog += file.read()

# Configure sphinx-issues
issues_github_path = "HinodeXRT/xrtpy"

# -- Options for intersphinx extension ---------------------------------------

intersphinx_mapping = {
    "python": (
        "https://docs.python.org/3/",
        (None, "http://www.astropy.org/astropy-data/intersphinx/python3.inv"),
    ),
    "numpy": (
        "https://numpy.org/doc/stable/",
        (None, "http://www.astropy.org/astropy-data/intersphinx/numpy.inv"),
    ),
    "scipy": (
        "https://docs.scipy.org/doc/scipy/reference/",
        (None, "http://www.astropy.org/astropy-data/intersphinx/scipy.inv"),
    ),
    "astropy": ("https://docs.astropy.org/en/stable/", None),
    "matplotlib": ("https://matplotlib.org/stable", None),
    "ndcube": ("https://docs.sunpy.org/projects/ndcube/en/stable/", None),
    "sunpy": ("https://docs.sunpy.org/en/stable/", None),
}

# -- Options for HTML output ---------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
html_theme = "pydata_sphinx_theme"
html_theme_options = {
    "logo": {
        "text": "XRTpy",
    },
    "use_edit_page_button": True,
    "icon_links": [
        {
            "name": "GitHub",
            "url": "https://github.com/HinodeXRT/xrtpy/",
            "icon": "fa-brands fa-github",
        },
        {
            "name": "PyPI",
            "url": "https://pypi.org/project/xrtpy/",
            "icon": "fa-brands fa-python",
        },
    ],
}
html_context = {
    "github_user": "HinodeXRT",
    "github_repo": "xrtpy",
    "github_version": "main",
    "doc_path": "docs",
}
html_logo = "_static/images/XRTpy_logo.png"
html_sidebars = {
    # Sidebar removal
    "about_xrt*": [],
    "install*": [],
    "getting_started*": [],
    "bibliography*": [],
    "glossary*": [],
    "feedback_communication*": [],
    "contributing*": [],
    "code_of_conduct*": [],
    "dem_overview*": [],
}
# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
# html_static_path = ["_static"]

# Render inheritance diagrams in SVG
graphviz_output_format = "svg"

graphviz_dot_args = [
    "-Nfontsize=10",
    "-Nfontname=Helvetica Neue, Helvetica, Arial, sans-serif",
    "-Efontsize=10",
    "-Efontname=Helvetica Neue, Helvetica, Arial, sans-serif",
    "-Gfontsize=10",
    "-Gfontname=Helvetica Neue, Helvetica, Arial, sans-serif",
]

# -- Sphinx Gallery ------------------------------------------------------------

# Examples that download data at run time. Read the Docs builds of pull
# requests render these without running them, unless the pull request changes
# one of the paths in WATCHED_PATHS (relative to the repository root).
# Every other build, including local builds and the latest and stable
# versions on Read the Docs, runs all of the examples.
DOWNLOADING_EXAMPLES = (
    "deconvolving.py",
    "remove_lightleak.py",
    "sorting_data.py",
    "temperature_from_filter_ratios.py",
)
WATCHED_PATHS = (
    "examples/",
    "xrtpy/",
    "pyproject.toml",
    "docs/conf.py",
    ".readthedocs.yaml",
)


def _run_downloading_examples() -> bool:
    """
    Return `False` only for a Read the Docs pull request build that leaves
    every path in ``WATCHED_PATHS`` unchanged.

    The comparison is against the merge base with ``origin/main``, which
    the ``post_checkout`` job in ``.readthedocs.yaml`` fetches. If git
    fails for any reason, the examples run.
    """
    if os.environ.get("READTHEDOCS_VERSION_TYPE") != "external":
        return True
    try:
        # The arguments are constants, and git is found on PATH.
        result = subprocess.run(  # noqa: S603
            ["git", "diff", "--quiet", "origin/main...HEAD", "--", *WATCHED_PATHS],  # noqa: S607
            cwd=Path(__file__).parent.parent,
            check=False,
        )
    except OSError:
        return True
    # git diff --quiet exits with 0 for no changes, 1 for changes, and
    # another status if it fails.
    return result.returncode != 0


_not_executed = ["skip_"]
if not _run_downloading_examples():
    _not_executed += [rf"[/\\]{re.escape(name)}$" for name in DOWNLOADING_EXAMPLES]
    print(
        "This pull request does not change any of "
        f"{', '.join(WATCHED_PATHS)}, so these gallery examples will not "
        f"be run: {', '.join(DOWNLOADING_EXAMPLES)}"
    )

sphinx_gallery_conf = {
    "backreferences_dir": Path("generated") / "modules",
    # Examples with paths that match this pattern are run; the rest are
    # rendered without output.
    "filename_pattern": rf"^((?!{'|'.join(_not_executed)}).)*$",
    "examples_dirs": Path("..") / "examples",
    "within_subsection_order": "ExampleTitleSortKey",
    "gallery_dirs": Path("generated") / "gallery",
    "matplotlib_animations": True,
    # Sphinx-Gallery reads this as a local file, not a URL.
    "default_thumb_file": str(
        Path(__file__).parent / "_static" / "images" / "XRTpy_logo.png"
    ),
    "abort_on_example_error": False,
    "plot_gallery": "True",
    "remove_config_comments": True,
    "doc_module": ("xrtpy"),
    "only_warn_on_example_error": True,
}

# -- Options for sphinx-copybutton ---------------------------------------------

# Python Repl + continuation, Bash, ipython and qtconsole + continuation, jupyter-console + continuation
copybutton_prompt_text = r">>> |\.\.\. |\$ |In \[\d*\]: | {2,5}\.\.\.: | {5,8}: "
copybutton_prompt_is_regexp = True

# -- Signatures with unit-annotated Quantity return types ----------------------

# Annotations like `Annotated[u.Quantity, u.cm**2]`, or the equivalent
# `u.Quantity[u.cm**2]`, are typing.Annotated objects, which autodoc renders
# as `Annotated[Quantity, Unit("cm2")]`, or as
# `Annotated[Quantity, Unit(dimensionless)]` for dimensionless quantities.
_ANNOTATED_QUANTITY = re.compile(
    r"~?(?:typing\.)?Annotated\["
    r"~?(?:astropy\.units\.(?:quantity\.)?)?Quantity, "
    r"Unit\((?:\"([^\"]*)\"|dimensionless)\)\]"
)


def _readable_quantity_annotations(
    _app, _what, _name, _obj, _options, signature, return_annotation
):
    """
    Render ``Annotated[Quantity, Unit("X")]`` as ``Quantity['X']``, with the
    unit in Unicode (e.g., ``Quantity['cm³ ph Å⁻¹ s⁻¹ sr⁻¹']``), and
    ``Annotated[Quantity, Unit(dimensionless)]`` as
    ``Quantity['dimensionless']``.
    """

    def _replacement(match: re.Match[str]) -> str:
        # The group is None for Unit(dimensionless), which has no quotes.
        unit = match.group(1)
        name = u.Unit(unit).to_string("unicode") if unit else "dimensionless"
        return f"~astropy.units.Quantity['{name}']"

    def _rewrite(text: str | None) -> str | None:
        if not text:
            return text
        return _ANNOTATED_QUANTITY.sub(_replacement, text)

    return _rewrite(signature), _rewrite(return_annotation)


def setup(app):
    app.connect("autodoc-process-signature", _readable_quantity_annotations)
