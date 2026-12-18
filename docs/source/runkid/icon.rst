Running the 1-D KiD with ICON's 1-moment bulk scheme
=====================================================

The 1-D KiD with ICON's 1-moment bulk scheme uses the PyMPDATA library as the
thermodynamic driver. To run ICON's C++ code alongside PyMPDATA, we first make
ICON's microphysics' python bindings (python module called ``aes_muphys_py``) using pybind11.

Creating The Python Bindings
----------------------------

ICON's libraries are fetched and built via the ``CMakeLists.txt`` in the
directory ``src/extern/icon/`` similarly to Cleo. This fetches the ``ragnarok/``
directory of ICON from https://gitlab.dkrz.de/icon/icon-model.
As well as a C++20 compiler, you also need a Fortran compiler because ICON's Fortran
bindings are always built.

Building the bindings requires pybind11, which is in the ``build`` dependency group.
This group is not installed by default, so first do:

.. code-block:: console

  $ uv sync --group build

*Note:* a plain ``uv sync`` will remove pybind11 again.

To build ICON's python bindings you can simply execute the bash script
``compile_icon_python_bindings.sh`` in ``scripts/bash/`` as follows:

.. code-block:: console

  $ ./scripts/bash/compile_icon_python_bindings.sh [machine] [path2sdm1dkid] [path2build] [python]

* ``machine`` is the computer architecture you are using. Currently supported is
  either ``levante`` or ``vanilla``. The "vanilla" architecture is supposed to run
  on any generic computer, e.g. your MacBook or Ubuntu Linux machine.

* ``path2sdm1dkid`` is the (absolute) path to your SDM-1D-KiD repository,
  e.g. ``${HOME}/SDM-1D-KiD``.

* ``path2build`` is the (absolute) path for where you want to build the python
  bindings, e.g. ``/path/to/SDM-1D-KiD/build_icon``. This must not be the same
  directory you used to build Cleo's python bindings.

* ``python`` is the (absolute) path to your python interpreter. *hint:* with
  ``uv`` you can set this to ``$(uv run which python)``.

E.g. on Levante:

.. code-block:: console

  $ ./scripts/bash/compile_icon_python_bindings.sh levante ./ ./build_icon $(uv run which python)


After making the bindings, the ``aes_muphys_py`` python module can be used
just like any other ordinary python module. By default, the bindings are built
in ``/path/to/your/build/_deps/ragnarok-build/aes_microphysics/``.

The build directory, ``/path/to/your/build/``, of the bindings can be different to
the build directory you use to run the 1-D KiD (see :ref:`below<running_icon>`),
e.g. so that you separate the build of the bindings from the "build" of your
KiD ensembles (their inputs and outputs).


.. _running_icon:

Running ICON's bulk scheme
---------------------------


.. _do_postproc_icon:

Post-Processing the Output
~~~~~~~~~~~~~~~~~~~~~~~~~~~


.. _do_plot_icon:

Plotting the Post-Processed Results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
