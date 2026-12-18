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

The script ``scripts/run_icon.py`` can be used to run the entire workflow for
an ensemble of runs of the 1-D KiD with ICON's 1-moment bulk scheme. It assumes
you have already compiled ICON's python bindings and for each member of the
ensemble, it consists of 4 stages:

1. :ref:`generating inputfiles<do_inputfiles_icon>`
2. :ref:`running, i.e. time-stepping, the ICON 1-D KiD model<do_run_icon>`
3. :ref:`post-processing the ICON 1-D KiD output<do_postproc_icon>`
4. :ref:`plotting of the post-processed results<do_plot_icon>`

Each stage can be turned on (the default is off) by calling ``run_icon.py``
with the associated flag for that stage, e.g. to run all the stages for
an ensemble called "your_ensemble" consisting of 1 run you would do:

.. code-block:: console

  $ uv run python ./scripts/run_icon.py /path/to/your/build "your_ensemble" 1 \
      --do_inputfiles --do_run --do_postproc --do_plot

ICON's bulk scheme is deterministic, so all members of an ensemble with the same
configuration give the same result; an ensemble of 1 run is therefore usually enough.

By default, ``run_icon.py`` assumes ICON's python bindings are built in the same
directory as ``/path/to/your/build``. If you built the bindings in a different directory,
you can give its path with the extra flag ``--path2bindings /path/to/bindings/build``
(not the same patch as your python bindings for Cleo!).

To make things potentially easier, you can also choose to call this script through
the bash script ``run_sdm_1d_kid.sh``:

.. code-block:: console

  $ ./scripts/bash/run_sdm_1d_kid.sh [machine] [model] [run_flags] [path2sdm1dkid] [path2build] [python] [path2bindings]

where ``path2bindings`` is optional (default is ``path2build``) and should be the
same as the ``path2build`` you gave to ``compile_icon_python_bindings.sh``
(not the same patch as your python bindings for Cleo!).

E.g. on Levante:

.. code-block:: console

  $ ./scripts/bash/run_sdm_1d_kid.sh levante icon \
       "--do_inputfiles --do_run --do_postproc --do_plot" \
       ./ ./build $(uv run which python) ./build_icon

The following sections describe each stage in a bit more detail.


.. _do_inputfiles_icon:

Generating Inputfiles
~~~~~~~~~~~~~~~~~~~~~~~

As for PySDM, the input file for each run in your ensemble is a configuration YAML
file, made by copying and editing ``src/extern/icon/draft_config.yaml``. You can generate
these for a whole ensemble with:

.. code-block:: console

  $  uv run python ./scripts/run_icon.py /path/to/your/build "your_ensemble" 1 --do_inputfiles

This will also make some directories so that you can run the model. The parameters
for the KiD setup and for ICON's microphysics, e.g. the (constant) cloud droplet number
concentration ``qnc`` and the precipitation switch ``lrain``, are set in the ``inputfiles``
function of ``run_icon.py``.


.. _do_run_icon:

Running, i.e. Time-stepping, the Model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run the ICON 1-D KiD with the ``--do_run`` flag, either via ``run_sdm_1d_kid.sh``
or directly via ``run_icon.py``. ``run_icon.py`` sets the environment variable
``AES_MUPHYS_PY_DIR`` to the directory of ICON's python bindings
(``/path/to/bindings/build/_deps/ragnarok-build/aes_microphysics/``), which is where
``src/sdm_1d_kid/icon/bulk_scheme_wrapper.py`` imports them from. This will output
a ``.zarr`` dataset of the thermodynamics for each run, as well as a quickplot of the
moisture evolution. By default, the output of each run will be written in
``/path/to/your/build/icon/your_ensemble/bin/`` (as per the settings in your YAML config
file for each run, generated by the ``inputfiles`` function in ``run_icon.py``).


.. _do_postproc_icon:

Post-Processing the Output
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run the ``--do_postproc`` stage to combine the ``.zarr`` output of all the runs in
your ensemble into a single post-processed dataset with dimensions
``(ensemble, height, time)`` (see ``src/sdm_1d_kid/icon/postprocess.py`` for details).
By default, it is written in ``/path/to/your/build/icon/your_ensemble/postproc/``
as ``your_ensemble.zarr``.

Variables are named as in Cleo's post-processed dataset wherever possible, e.g. ICON's
cloud water is ``qcloud``, its surface rain rate becomes ``surfprecip_rate`` [mm hr^-1]
(plus ``surfprecip_cumulative`` and ``surfprecip_rolling``) and its precipitation flux
becomes ``precip`` [mm per output interval]. ``numconc`` is ICON's constant cloud droplet
number concentration, ``qnc`` (which is used in its autoconversion scheme); however in
post-processing it is masked to be non-zero only where there is cloud water. The changes
in cloud water and vapour from each saturation adjustment (before and after the 'proper'
1-moment microphysics scheme) and over the whole microphysics timestep are
``dqcloud_satadj1``, ``dqcloud_satadj2``, ``dqcloud_net`` (and likewise for ``dqvap``).


.. _do_plot_icon:

Plotting the Post-Processed Results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run the ``--do_plot`` stage to plot the post-processed dataset using the same
plotting script as for Cleo, PySDM and the PyMPDATA bulk scheme
(``src/sdm_1d_kid/plot/one_ensemble.py``). By default, figures are saved in
``/path/to/your/build/icon/your_ensemble/postproc/results/``.
