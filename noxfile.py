import pathlib
import sys

import nox
import nox_uv

nox.options.default_venv_backend = "uv"

supported_python_versions = ("3.13", "3.14", "3.15")

maxpython = max(supported_python_versions)
minpython = min(supported_python_versions)

# Build the docs only with a version of Python that Read the Docs supports,
# and keep docpython the same as build.tools.python in .readthedocs.yaml.
# Wait about six months after a new Python release before switching to it,
# so that Read the Docs and the dependencies (wheels for compiled packages)
# have caught up.
docpython = "3.14"

PYPROJECT = nox.project.load_toml("pyproject.toml")

current_python = f"{sys.version_info.major}.{sys.version_info.minor}"

nox.options.sessions = [f"tests-{current_python}(all)"]

pytest_command: tuple[str, ...] = (
    "pytest",
    "--durations=5",
    "--tb=short",
    "-n=auto",
    "--dist=loadfile",
)

with_coverage: tuple[str, ...] = (
    "--cov=xrtpy",
    "--cov-report=xml",
    "--cov-config=pyproject.toml",
    "--cov-append",
    "--cov-report",
    "xml:coverage.xml",
)

test_specifiers: list = [
    nox.param("run all tests", id="all"),
    nox.param("with code coverage", id="cov"),
    nox.param("lowest-direct", id="lowest-direct"),
]


@nox.session(python=supported_python_versions)
@nox.parametrize("test_specifier", test_specifiers)
def tests(session, test_specifier: nox._parametrize.Param) -> None:
    """Run tests with pytest."""

    pytest_options: tuple[str, ...] = (
        with_coverage if test_specifier == "with code coverage" else ()
    )

    # Old versions of dependencies emit many deprecation warnings, so don't
    # turn warnings into errors when testing against them.
    warning_options: tuple[str, ...] = (
        ("-W", "default") if test_specifier == "lowest-direct" else ()
    )
    
    # nox_uv.session would install the versions in uv.lock before every
    # session, and leftover packages from it can break the lowest-direct one.
    if test_specifier == "lowest-direct":
        session.install(
            ".",
            *nox.project.dependency_groups(PYPROJECT, "test"),
            "--resolution=lowest-direct",
        )
    else:
        session.run_install(
            "uv",
            "sync",
            "--locked",
            "--no-default-groups",
            "--group=test",
            env={
                "UV_PROJECT_ENVIRONMENT": session.virtualenv.location,
                "UV_PYTHON": session.virtualenv.location,
            },
        )

    session.env["MPLBACKEND"] = "Agg"

    # Run doctests only on the newest supported Python, since output such as
    # reprs can change between versions. An empty doctest_plus turns off
    # pytest-doctestplus, which collects docstring and RST doctests.
    doctest_options = [] if session.python == maxpython else ["-o", "doctest_plus="]

    session.run(
        *pytest_command,
        *pytest_options,
        *doctest_options,
        *session.posargs,
    )


@nox.session
def lint(session: nox.Session) -> None:
    """Run all pre-commit hooks on all files."""
    session.install("pre-commit")
    session.run(
        "pre-commit",
        "run",
        "--all-files",
        "--show-diff-on-failure",
        *session.posargs,
    )


@nox.session(python=maxpython)
def typecheck(session: nox.Session) -> None:
    """Perform static type checking with ty."""
    session.install(".", *nox.project.dependency_groups(PYPROJECT, "test", "typecheck"))
    session.run(
        "ty",
        "check",
        "--python",
        pathlib.Path(session.virtualenv.location),
        *session.posargs,
    )


@nox.session
def build(session: nox.Session) -> None:
    """Build & verify the source distribution and wheel."""
    session.install("twine", "uv")
    session.run("uv", "build", "--sdist", "--wheel")
    session.run("twine", "check", "dist/*", *session.posargs)


sphinx_opts: tuple[str, ...] = (
    "docs",
    "docs/_build/html",
    "-W",
    "--keep-going",
    "-b",
    "html",
    "-n",
)


@nox_uv.session(python=docpython, uv_groups=["docs"])
def docs(session):
    """
    Build documentation with Sphinx.

    This session may require installation of graphviz.
    """
    session.run("sphinx-build", *sphinx_opts, *session.posargs)


@nox_uv.session(python=docpython, name="docs-no-examples", uv_groups=["docs"])
def docs_no_examples(session):
    """
    Build documentation with Sphinx without running the gallery examples.

    This is much faster than the ``docs`` session and needs no data downloads.
    Examples that have not been run before appear without their output.
    """
    session.run("sphinx-build", *sphinx_opts, "-D", "plot_gallery=0", *session.posargs)
