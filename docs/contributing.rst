.. _xrtpy-contributing:

*********************
Contributing to XRTpy
*********************

Thank you for your interest in contributing to XRTpy!
We welcome contributions by the community to improve and expand the functionality of this package.

There are several ways you can contribute to XRTpy:

1. **Reporting Issues** 🐛

   If you encounter bugs or have suggestions for improvements, please report them by opening a
   `GitHub issue <https://github.com/HinodeXRT/xrtpy/issues>`_.
   Include as much detail as possible, such as:

   - Steps to reproduce the issue
   - Screenshots or code snippets
   - Your operating system and Python version

2. **Submitting Pull Requests** 🤝

   If you'd like to contribute code:

   - Review the `SunPy Newcomers Guide <https://docs.sunpy.org/en/latest/dev_guide/contents/newcomers.html>`_
   - Fork the repository on GitHub
   - Clone your fork and :ref:`set up a development environment <xrtpy-dev-environment>`
   - Create a new branch from the ``main`` branch
   - Make your changes (add tests if adding new functionality)
   - Commit your changes with clear and descriptive messages
   - Push your branch to your forked repo
   - Open a pull request to merge into ``main``

3. **Improving Documentation** 📝

   Help make XRTpy more accessible by improving existing docs, fixing typos, or adding new tutorials and usage examples.

   Read the Docs builds a preview of the documentation for each pull request.
   To keep these builds fast, the preview doesn't run the gallery examples that download data
   (``DOWNLOADING_EXAMPLES`` in ``docs/conf.py``) unless the pull request changes files that could affect them
   (``WATCHED_PATHS`` in ``docs/conf.py``), so their pages show the code without its output.
   Every example runs when you build the documentation locally with ``nox -s docs``,
   and in the ``latest`` and ``stable`` versions of the documentation.
   If you add an example that downloads data, add its filename to ``DOWNLOADING_EXAMPLES``.

.. _xrtpy-dev-environment:

Setting up a development environment
====================================

The packages needed to develop XRTpy are defined as `dependency groups`_ in ``pyproject.toml``:

- ``test`` for running the tests
- ``docs`` for building the documentation
- ``nox`` for running the checks defined in ``noxfile.py``
- ``dev`` for all of the above

Dependency groups are not included in the released versions of XRTpy, so they can only be installed from a clone of the repository.
Run the following commands from the top-level directory of your clone.

Using uv
--------

After `installing uv <https://docs.astral.sh/uv/getting-started/installation/>`__, run:

.. code-block:: bash

    $ uv sync

This creates a virtual environment in ``.venv`` that contains the ``dev`` dependency group and an editable installation of XRTpy.
To install only one dependency group, such as ``docs``, run:

.. code-block:: bash

    $ uv sync --no-default-groups --group docs

Using pip
---------

Installing dependency groups requires pip 25.1 or later.
After creating and activating a `virtual environment <https://packaging.python.org/guides/installing-using-pip-and-virtual-environments/>`__, run:

.. code-block:: bash

    $ python -m pip install --upgrade pip
    $ python -m pip install --editable . --group dev

To install only one dependency group, replace ``dev`` with its name.

.. _dependency groups: https://packaging.python.org/en/latest/specifications/dependency-groups/

---

Thank you for helping make XRTpy better for the whole community ☀️!
