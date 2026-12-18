"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: run_icon.py
Project: scripts
Created Date: Friday 18th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
This script runs the entire workflow for the ICON 1-moment bulk scheme 1-D KiD
(generate inputfiles, run model, post-process output and plot results of an ensemble).
It assumes you have already compiled ICON's python bindings.
"""

# %% ---------------------------- GLOBAL IMPORTS ----------------------------- #
import logging

logging.basicConfig(
    format="%(levelname)s: %(name)s(%(funcName)s): %(message)s", level=logging.INFO
)
logger = logging.getLogger("run_icon." + __name__)


# %% ---------------------------- PARSE ARGUMENTS ---------------------------- #
def parse_arguments():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument("path2build", type=Path, help="Path to build directory")
    parser.add_argument("ensemble_name", type=str, help="name of ensemble")
    parser.add_argument("ensemble_size", type=int, help="number of runs in ensemble")
    parser.add_argument(
        "--do_inputfiles",
        action="store_true",  # default is False
        help="Generate config files",
    )
    parser.add_argument(
        "--do_run",
        action="store_true",  # default is False
        help="Run ICON 1-moment bulk scheme 1-D KiD",
    )
    parser.add_argument(
        "--do_postproc",
        action="store_true",  # default is False
        help="Post-process output",
    )
    parser.add_argument(
        "--do_plot",
        action="store_true",  # default is False
        help="Plot post-processed results",
    )
    parser.add_argument(
        "--path2bindings",
        type=Path,
        default=None,
        help="Path to build directory of ICON's python bindings (default is path2build)",
    )

    return parser.parse_args()


# %% ---------------------- HELPER FUNCTION DEFINITIONS ---------------------- #
def make_directories(path2ensemble, tmppath, binpath, postprocpath, savefigpaths=None):
    if not path2ensemble.exists():
        logger.warning(
            "path to ensemble doesn't exist, making directory and its parents"
        )

    path2ensemble.mkdir(exist_ok=True, parents=True)
    tmppath.mkdir(exist_ok=True, parents=False)
    binpath.mkdir(exist_ok=True, parents=False)
    postprocpath.mkdir(exist_ok=True, parents=False)

    if savefigpaths is not None:
        for figpath in savefigpaths:
            figpath.mkdir(exist_ok=True, parents=False)


# %% ----------------------- MAIN FUNCTION DEFINITIONS ----------------------- #
def inputfiles(tmppath, binpath, ensemble_name, ensemble_size):
    from pathlib import Path

    from sdm_1d_kid.pysdm import generate_inputfiles

    ### grid_geometry
    zmin = 0  # minimum z-coord of domain [m]
    zmax = 3200  # maximum z-coord of domain [m]
    zdelta = 25  # z-spacing of gridboxes in domain [m]

    ### ICON microphysics
    qnc = 50e6  # (constant) cloud droplet number concentration [m^-3]
    lrain = True  # true enables precipitation
    run_microphys = True  # false calls only the (first) saturation adjustment, not graupel scheme nor second saturation adjustment

    ### timesteps
    timestep = 1.25  # time between dynamic couplings [s]
    t_end = 3600  # time span of integration from 0s to T_END [s]

    ### KiD Dynamics
    wmax_const = 3  # circa. max vertical velocity (is maximum w*rho_dry [kg m^-2 s^-1])
    tscale_const = 600  # timescale of sinusoid [s]
    psurf_hpa = 1000  # surface pressure [hPa]

    ### KiD Dynamics Initial Atmospheric Profile (default is hydrostatic equilibrium)
    is_exner_novapour = (
        False  # use Exner profile without accounting for vapour (Shipway and Hill 2012)
    )
    is_exner_novapour_uniformrho = (
        False  # use Exner also with constant air density (Hill et al. 2023)
    )
    is_approx_drhod_dz = (
        False  # ignore water vapour component in hydrostatic equilibrium profile
    )

    for n in range(ensemble_size):
        ### --- INPUT PARAMETERS FOR EACH RUN --- ###
        ### labels and filenames for single run
        run_name = f"{ensemble_name}_{n}"
        config_filename = tmppath / f"config_{run_name}.yaml"
        zarrbasedir = binpath / f"{run_name}.zarr"

        ### --- GENERATE INPUT FILES --- ###
        path2sdm1dkid = Path(__file__).parent.parent.resolve()
        src_config_filename = (
            path2sdm1dkid / "src" / "extern" / "icon" / "draft_config.yaml"
        )

        config_params = {
            "ensemble_name": ensemble_name,
            "ensemble_size": ensemble_size,
            "run_name": run_name,
            "zmin": zmin,
            "zmax": zmax,
            "zdelta": zdelta,
            "wmax_const": wmax_const,
            "tscale_const": tscale_const,
            "psurf_hpa": psurf_hpa,
            "is_exner_novapour": is_exner_novapour,
            "is_exner_novapour_uniformrho": is_exner_novapour_uniformrho,
            "is_approx_drhod_dz": is_approx_drhod_dz,
            "timestep": timestep,
            "t_end": t_end,
            "qnc": qnc,
            "lrain": lrain,
            "run_microphys": run_microphys,
            "zarrbasedir": str(zarrbasedir),
        }

        generate_inputfiles.main(
            config_filename=config_filename,
            src_config_filename=src_config_filename,
            config_params=config_params,
        )


def run_model(path2bindings, tmppath):
    """Run each member of the ensemble (one per YAML config file in tmppath) as its own
    OS process, one after another."""
    import glob
    import os
    import subprocess
    import sys

    ### export path to ICON's python bindings (aes_muphys_py) as environment variable
    path2aes_muphys_py = path2bindings / "_deps" / "ragnarok-build" / "aes_microphysics"
    os.environ["AES_MUPHYS_PY_DIR"] = str(path2aes_muphys_py)

    config_files = sorted(glob.glob(os.path.join(tmppath, "*.yaml")))
    if not config_files:
        raise ValueError(
            f"Cannot run ICON: no configuration files found in search for {tmppath}/*.yaml"
        )

    for config_filename in config_files:
        ### equivalent to ``run.main(config_filename)`` but launches separate OS processes
        subprocess.run(
            [sys.executable, "-m", "sdm_1d_kid.icon.run", str(config_filename)],
            check=True,
        )


def postprocess(tmppath, binpath, postprocpath):
    import glob
    import os

    from sdm_1d_kid.icon import postprocess

    config_files = sorted(glob.glob(os.path.join(tmppath, "*.yaml")))
    run_datasets = sorted(glob.glob(os.path.join(binpath, "*.zarr")))
    if not config_files or not run_datasets:
        raise ValueError(
            f"Cannot postprocess ICON: no config files found in search of {tmppath} "
            f"and/or no output data found in search of {binpath}"
        )
    else:
        postprocess.main(config_files[0], run_datasets, postprocpath=postprocpath)


def plot_results(postprocpath, ensemble_name, figpath):
    import glob
    import os
    from pathlib import Path

    from sdm_1d_kid.plot import one_ensemble

    ensemble_datasets = sorted(glob.glob(os.path.join(postprocpath, "*.zarr")))
    if not ensemble_datasets:
        raise ValueError(
            f"Cannot plot ICON: no ensemble dataset found in search of {postprocpath}"
        )
    elif len(ensemble_datasets) > 1:
        raise ValueError(
            f"Cannot plot ICON: search of {postprocpath} is ambiguous, more than one ensemble dataset found"
        )
    else:
        ensemble_dataset = Path(ensemble_datasets[0])
        if ensemble_dataset != postprocpath / f"{ensemble_name}.zarr":
            logger.warning(
                "plotting of ICON ensemble dataset which doesn't match the ensemble name"
            )
        one_ensemble.main(
            ensemble_dataset=ensemble_dataset, model_name="ICON", savefigpath=figpath
        )


# %% ----------------------------- MAIN PROGRAM ------------------------------ #
def main():
    ### --- SCRIPT INPUT PARAMETERS --- ###
    args = parse_arguments()
    path2build = args.path2build.resolve()
    path2bindings = (
        args.path2bindings.resolve() if args.path2bindings is not None else path2build
    )
    do_inputfiles = args.do_inputfiles
    do_run = args.do_run
    do_postproc = args.do_postproc
    do_plot = args.do_plot
    ensemble_name = args.ensemble_name
    ensemble_size = args.ensemble_size

    ### directories for specific ensemble
    path2ensemble = path2build / "icon" / ensemble_name
    tmppath = path2ensemble / "tmp"
    binpath = path2ensemble / "bin"
    postprocpath = path2ensemble / "postproc"
    resultspath = postprocpath / "results"

    if do_inputfiles:
        logger.info("generating inputfiles")
        make_directories(
            path2ensemble,
            tmppath,
            binpath,
            postprocpath,
            savefigpaths=[resultspath],
        )
        inputfiles(tmppath, binpath, ensemble_name, ensemble_size)
        logger.info("generating inputfiles -> completed")

    if do_run:
        logger.info("running ICON 1-D KiD model")
        run_model(path2bindings, tmppath)
        logger.info("running ICON 1-D KiD model -> completed")

    if do_postproc:
        logger.info("post-processing ICON 1-D KiD output")
        postprocess(tmppath, binpath, postprocpath)
        logger.info("post-processing ICON 1-D KiD output -> completed")

    if do_plot:
        logger.info("plotting results of ICON 1-D KiD")
        plot_results(postprocpath, ensemble_name, resultspath)
        logger.info("plotting results of ICON 1-D KiD -> completed")

    if not do_inputfiles and not do_run and not do_postproc and not do_plot:
        logger.warning("run ICON called without any action")


# %% ----------------------------- RUN PROGRAM ------------------------------- #
if __name__ == "__main__":
    main()
