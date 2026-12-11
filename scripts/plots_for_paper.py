"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: plots_for_paper.py
Project: scripts
Created Date: Friday 11th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Compare Cleo and PySDM 1-D KiD ensembles run with different
collision kernels, ventilation, thermodynamic settings etc.

Example usage:
# all defaults:
uv run python scripts/plots_for_paper.py
# specific ensemble_names, empty cleo_only, default pysdm_only:
uv run python scripts/plots_for_paper.py --ensemble_names berry1967 long1974 --cleo_only
"""

# %% ---------------------------- GLOBAL IMPORTS ----------------------------- #
import logging

logging.basicConfig(
    format="%(levelname)s: %(name)s(%(funcName)s): %(message)s", level=logging.INFO
)
logger = logging.getLogger("plots_for_paper." + __name__)

# %%
import argparse
from pathlib import Path

from sdm_1d_kid.plot import for_paper as p4p
from sdm_1d_kid.plot.plot_helpers import save_or_show_figure, set_seaborn_plot_style

parser = argparse.ArgumentParser()
parser.add_argument(
    "--path2build",
    type=Path,
    default=Path("/work/mh0731/m300950/SDM-1D-KiD/kid_runs/"),
    help="build directory containing cleo/ and pysdm/ ensembles",
)
parser.add_argument(
    "--ensemble_names",
    nargs="+",
    default=[
        "berry1967",
        "condevap_only",
        "consteffhydro_0p75",
        "long1974",
        "long1974_exner",
        "long1974_approxdrhod",
        "long1974_nsupers8",
        "long1974_nsupers16",
        "long1974_nsupers32",
        "long1974_nsupers64",
        "long1974_nsupers128",
    ],
    help="ensembles to load for both Cleo and PySDM",
)
parser.add_argument(
    "--cleo_only",
    nargs="*",
    default=["long1974_exneruniformrho"],
    help="extra ensembles to load for Cleo only",
)
parser.add_argument(
    "--pysdm_only",
    nargs="*",
    default=["condevap_only_nofv", "consteffhydro_0p75_nofv", "long1974_nofv"],
    help="extra ensembles to load for PySDM only",
)
parser.add_argument(
    "--figlabel",
    type=str,
    default="testing",
    help="Label to attach to figures (e.g. filenames and titles)",
)
parser.add_argument(
    "--savefigpath",
    type=Path,
    default="/home/m/m300950/SDM-1D-KiD/build/results/testing",
    help="Path to directory to save figures in",
)
args, _ = parser.parse_known_args()  # ignores extra args, e.g. from a Jupyter kernel
if args.savefigpath is not None:
    args.savefigpath = args.savefigpath.resolve()
    if not args.savefigpath.is_dir():
        raise FileNotFoundError(
            f"Save figure path is not a directory: {args.savefigpath}"
        )
set_seaborn_plot_style()

cleo_cat = p4p.get_ensembles_catalog(
    "cleo", args.path2build, args.ensemble_names + args.cleo_only
)
pysdm_cat = p4p.get_ensembles_catalog(
    "pysdm", args.path2build, args.ensemble_names + args.pysdm_only
)

# %%
colours = {
    "berry1967": "blue",
    "condevap_only": "red",
    "consteffhydro_0p75": "green",
    "long1974": "orange",
    "long1974_exner": "black",
    "long1974_approxdrhod": "purple",
    "long1974_nsupers8": "limegreen",
    "long1974_nsupers16": "maroon",
    "long1974_nsupers32": "brown",
    "long1974_nsupers64": "pink",
    "long1974_nsupers128": "skyblue",
    "long1974_exneruniformrho": "aqua",
    "condevap_only_nofv": "grey",
    "consteffhydro_0p75_nofv": "darkgreen",
    "long1974_nofv": "violet",
}

# %% Plot Effect of Kernel Choices
import matplotlib.pyplot as plt
import xarray as xr

fig, axes = plt.subplots(nrows=6, ncols=1, figsize=(12, 16))

axs = axes
for name, ds in cleo_cat.items():
    ds = xr.open_zarr(ds)
    kwargs = {"color": colours[name], "label": name, "linestyle": "solid", "alpha": 0.4}
    p4p.plot_lwp(axs[0], ds, **kwargs)
for name, ds in pysdm_cat.items():
    ds = xr.open_zarr(ds)
    kwargs = {
        "color": colours[name],
        "label": name,
        "linestyle": "dashed",
        "alpha": 0.4,
    }
    p4p.plot_lwp(axs[0], ds, **kwargs)
# p4p.plot_rolling_surfprecip(axs[1])
# p4p.plot_accumulated_surfprecip(axs[2])
# p4p.plot_incloud_mean_numconc(axs[3])
# p4p.plot_dvol(axs[4])
# p4p.plot_dvol_sigma(axs[5])
# plot_cloud_base_mid_top()
filename = "testing"
save_or_show_figure(fig, args.savefigpath, filename)
# %%
