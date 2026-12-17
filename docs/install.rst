.. _XRTpy-install:

************
Installation
************

To use ``xrtpy``, you will need to have Python |minpython|+ installed on your system.
We recommend following this :ref:`sunpy-tutorial-installing` guide, which walks you through installing Python.

Installing XRTpy with pip
=========================

This is for installing ``xrtpy`` within a Python environment, where ``pip`` has been used to install all previous packages.
We recommend using a `Python virtual environment <https://packaging.python.org/guides/installing-using-pip-and-virtual-environments/>`__.

Once the environment active, to acquire a ``xrtpy`` installation:

.. code-block:: bash

    $ pip install xrtpy

.. warning::

    If you get a ``PermissionError`` this means that you do not have the required administrative access to install new packages to your Python installation.
    Do **not** install any Python packages using ``sudo``.
    This error implies you have an incorrectly configured virtual environment or it is not activated.

Installing XRTpy from conda-forge
=================================

To install ``xrtpy``, start by launching a terminal (under a UNIX-like system) or the miniforge Prompt (under Windows).
Now we will create and activate a new virtual environment to install ``xrtpy`` into:

.. code-block:: bash

    $ conda create --name xrtpy
    $ conda activate xrtpy

In this case the environment is named 'xrtpy'.
Feel free to change this to a different environment name.

The benefit of using a virtual environment is that it allows you to install packages without affecting any other Python installation on your system.
This also means you can work on multiple projects (research or coding) with different package requirements without them interfering with each other.

Now we have a fresh environment we can install ``xrtpy``:

.. code-block:: bash

    $ conda install xrtpy

This will install ``xrtpy`` and all of its dependencies.
If you want to install another package later, you can run ``conda install <package_name>``.

Installing XRTpy with uv
========================

After `installing uv <https://docs.astral.sh/uv/getting-started/installation/>`__, create a virtual environment.

.. code-block:: bash

    $ uv venv xrtpy-venv --python=3.15

The above command will print out the command needed to activate the virtual environment, which depends on the shell you are using.

.. code-block:: bash

    $ source xrtpy-venv/bin/activate  # bash, sh, zsh
    $ xrtpy-venv/Scripts/activate  # PowerShell
    $ source xrtpy-venv/bin/activate.fish  # fish
    $ source xrtpy-venv/bin/activate.csh  # csh, tcsh

To install XRTpy into this activate environment, run:

.. code-block:: bash

    $ uv pip install xrtpy

.. note::

   If you noticed any places where the installation instructions could be improved or have become out of date, please create an issue on `XRTpy's GitHub repository`_.
   It would really help!
