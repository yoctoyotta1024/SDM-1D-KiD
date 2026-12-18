"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: run.py
Project: icon
Created Date: Friday 18th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Run 1-D kid test case with ICON 1-moment bulk microphysics scheme
"""

# %% ---------------------------- GLOBAL IMPORTS ----------------------------- #
import logging

logger = logging.getLogger(__name__)


# %% ------------------------- FUNCTION DEFINITIONS -------------------------- #
def parse_arguments():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("config_filename", type=Path, help="Path to YAML config file")
    return parser.parse_args()


def main(config_filename):
    """runs test of 1-D KiD rainshaft model using ICON's 1-moment bulk scheme
    for the microphysics.

    This function sets up initial conditions and parameters for running a 1-D KiD rainshaft
    test case using ICON's (AES) 1-moment bulk microphysics scheme (via a wrapper around its
    python bindings). It then runs the test case as specified in the configuration file.
    _NOTE_: requires environment variable "AES_MUPHYS_PY_DIR" to be the path to the
    directory containing ICON's python bindings (``aes_muphys_py``).
    """
    from pathlib import Path

    import numpy as np
    import yaml

    from sdm_1d_kid.icon.bulk_scheme_wrapper import MicrophysicsSchemeWrapper
    from sdm_1d_kid.pympdata_driver import perform_1dkid
    from sdm_1d_kid.pympdata_driver.thermo.thermodynamics import Thermodynamics

    ### --- load configuration --- ###
    with open(config_filename) as config_file:
        cnfg = yaml.safe_load(config_file)

    ### --- read and check KiD configuration --- ###
    advect_hydrometeors = True  # True == PyMPDATA advection
    kid_config = cnfg["kid_config"]
    microphysics = cnfg["microphysics"]
    run_name = cnfg["run_ensemble"]["run_name"]
    zarrbasedir = Path(cnfg["outputdata"]["zarrbasedir"]).resolve()
    quickplotdir = zarrbasedir.parent  # path for PyMPDATA quickplot of 1-D KiD run

    if not zarrbasedir.parent.is_dir():
        raise ValueError("Cannot run ICON: directory for outputdata doesn't exist")

    if not quickplotdir.is_dir():
        raise ValueError("Cannot run ICON: directory for quickplots doesn't exist")

    zmin = kid_config["zmin"]
    zmax = kid_config["zmax"]
    zdelta = kid_config["zdelta"]
    assert (zmax - zmin) % zdelta == 0, "z limit is not a multiple of the grid spacing."
    ngbxs = int((zmax - zmin) / zdelta)

    ### --- set initial classes (will be updated by PyMPDATA and ICON) --- ###
    null = np.array([])  # this microphysics test doesn't need winds
    thermo_init = Thermodynamics(
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        np.zeros(ngbxs),
        null,
        null,
        null,
    )

    nvec = 1  # number of horizontal points (1-D column)
    ivstart = 0  # start index for horizontal direction
    # (uniform) layer thickness of full levels [m]
    dz = np.full(nvec * ngbxs, zdelta, dtype=np.float64)
    microphys_scheme = MicrophysicsSchemeWrapper(
        nvec,
        ngbxs,
        ivstart,
        dz,
        float(microphysics["qnc"]),
        bool(microphysics["lrain"]),
        bool(microphysics["run_microphys"]),
    )

    ### --- run 1-D KiD with PyMPDATA and ICON microphysics --- ###
    perform_1dkid.main(
        kid_config,
        thermo_init,
        microphys_scheme,
        advect_hydrometeors,
        quickplotdir,
        run_name,
        zarrbasedir=zarrbasedir,
    )


# %% --------------------------- RUN PROGRAM --------------------------------- #
if __name__ == "__main__":
    args = parse_arguments()
    main(args.config_filename)
