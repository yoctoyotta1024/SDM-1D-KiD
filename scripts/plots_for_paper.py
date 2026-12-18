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

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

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
        "condevap_only",
        "consteffhydro_0p75",
        "long1974",
        "long1974_7200s",
        "berry1967",
        "condevap_only_exner",
        "condevap_only_approxdrhod",
        "long1974_exner",
        "long1974_approxdrhod",
        "long1974_nsupers8",
        "long1974_nsupers16",
        "long1974_nsupers32",
        "long1974_nsupers64",
        "long1974_nsupers128",
        "long1974_numconc150_7200s",
        "long1974_numconc300_7200s",
        "long1974_w2_numconc50",
        "long1974_w2_numconc150",
        "long1974_w2_numconc300",
        "long1974_w4_numconc50",
        "long1974_w4_numconc150",
        "long1974_w4_numconc300",
    ],
    help="ensembles to load for both Cleo and PySDM",
)
parser.add_argument(
    "--cleo_only",
    nargs="*",
    default=["condevap_only_exneruniformrho", "long1974_exneruniformrho"],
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

# %% set plot line/label/colour styles
cleo_model = "Cleo"
pysdm_model = "PySDM"
cleo_lstyle = [cleo_model, "dashed"]
pysdm_lstyle = [pysdm_model, "dotted"]
cleo_markers = [cleo_model, "o", "k"]  # model, marker, markercolor
pysdm_markers = [pysdm_model, "s", "mediumblue"]

### for diff kernels (order in dict is also zorder on plot)
alpha = 0.8
lwdth = 1.5
styles_kernels = {  # name: [label, colour, alpha, linewidth]
    "long1974": ["Long 1974", "tab:blue", alpha, lwdth],
    "consteffhydro_0p75": [r"Const. $E_{\mathrm{coll}}$", "tab:green", alpha, lwdth],
    "berry1967": ["Berry 1967", "tab:brown", alpha, lwdth],
    "condevap_only": ["no collisions", "tab:red", alpha, lwdth],
}

### for ventilation (order in dict is also zorder on plot)
alpha = 0.8
lwdth = 1.5
styles_fv = {  # name: [label, colour, alpha, linewidth]
    "long1974": styles_kernels["long1974"],
    "consteffhydro_0p75": styles_kernels["consteffhydro_0p75"],
    "condevap_only": styles_kernels["condevap_only"],
    "long1974_nofv": [r"Long 1974 - no $f_{\mathrm{v}}$", "tab:cyan", alpha, lwdth],
    "consteffhydro_0p75_nofv": [
        r"Const. $E_{\mathrm{coll}}$ - no $f_{\mathrm{v}}$",
        "tab:olive",
        alpha,
        lwdth,
    ],
    "condevap_only_nofv": [
        r"no collisions - no $f_{\mathrm{v}}$",
        "tab:orange",
        alpha,
        lwdth,
    ],
}

### for diff aerosol/updraught (order in dict is also zorder on plot)
alpha = 0.8
styles_numconc_updraught = {  # name: [label, colour, alpha, linewidth]
    "long1974_7200s": [
        r"$\tilde{w}_1=3\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        *styles_kernels["long1974"][1:-1],
        1.5,
    ],
    "long1974_numconc150_7200s": [
        r"$\tilde{w}_1=3\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "tab:blue",
        alpha,
        2.0,
    ],
    "long1974_numconc300_7200s": [
        r"$\tilde{w}_1=3\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "tab:blue",
        alpha,
        2.5,
    ],
    "long1974_w2_numconc50": [
        r"$\tilde{w}_1=2\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#009E73",
        alpha,
        1.5,
    ],
    "long1974_w2_numconc150": [
        r"$\tilde{w}_1=2\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#009E73",
        alpha,
        2.0,
    ],
    "long1974_w2_numconc300": [
        r"$\tilde{w}_1=2\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#009E73",
        alpha,
        2.5,
    ],
    "long1974_w4_numconc50": [
        r"$\tilde{w}_1=4\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#E69F00",
        alpha,
        1.5,
    ],
    "long1974_w4_numconc150": [
        r"$\tilde{w}_1=4\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#E69F00",
        alpha,
        2.0,
    ],
    "long1974_w4_numconc300": [
        r"$\tilde{w}_1=4\,\mathrm{kg\,m^{-2}\,s^{-1}}$",
        "#E69F00",
        alpha,
        2.5,
    ],
}

### diff thermo (order in dict is also zorder on plot)
alpha = 0.8
lwdth = 1.5
styles_thermo = {  # name: [label, colour, alpha, linewidth]
    "condevap_only": ["$H$", *styles_kernels["condevap_only"][1:]],
    "long1974": ["$H$", *styles_kernels["long1974"][1:]],
    "condevap_only_approxdrhod": [
        "$H$, approx. $d\u03c1/dz$",
        "lightseagreen",
        alpha,
        lwdth,
    ],
    "condevap_only_exner": ["$\u03a0$", "darkviolet", alpha, lwdth],
    "condevap_only_exneruniformrho": [
        "$\u03a0$, const. $\u03c1_{d}$",
        "palevioletred",
        1.0,
        lwdth,
    ],
}
styles_thermo["long1974_approxdrhod"] = styles_thermo["condevap_only_approxdrhod"]
styles_thermo["long1974_exner"] = styles_thermo["condevap_only_exner"]
styles_thermo["long1974_exneruniformrho"] = styles_thermo[
    "condevap_only_exneruniformrho"
]

### nsupers (order in dict is also zorder on plot)
alpha = 0.8
lwdth = 1.5
colors = mpl.colormaps["plasma"](np.linspace(0.0, 0.95, 6))
styles_nsupers = {  # name: [label, colour, alpha, linewidth]
    "long1974_nsupers8": ["$n=8$", colors[0], alpha, lwdth],
    "long1974_nsupers16": ["$n=16$", colors[1], alpha, lwdth],
    "long1974_nsupers32": ["$n=32$", colors[2], alpha, lwdth],
    "long1974_nsupers64": ["$n=64$", colors[3], alpha, lwdth],
    "long1974_nsupers128": ["$n=128$", colors[4], alpha, lwdth],
    "long1974": ["$n=256$", colors[5], alpha, lwdth],
}

all_styles = (
    set(styles_kernels)
    | set(styles_fv)
    | set(styles_numconc_updraught)
    | set(styles_thermo)
    | set(styles_nsupers)
)
for name in set(cleo_cat) | set(pysdm_cat):
    if name not in all_styles:
        raise ValueError(f"{name} has not plotting style")


def open_ds_to_km(dataset):
    ds = xr.open_zarr(dataset)
    return ds.assign_coords(height=(ds.height / 1000).assign_attrs(units="km"))


# %% Plot Difference in thermo for one example
mask_colour = "honeydew"

fig, axes = plt.subplots(
    nrows=3,
    ncols=3,
    figsize=(14, 14),
    sharex=True,
    sharey=True,
    gridspec_kw={"wspace": 0.45, "hspace": 0.25},
)

variables = {  # variable name: [colourmap, cbarlabel, cmap norm, |diff. vmin/max|]
    "theta": ["plasma", r"$\theta$", Normalize(vmin=298, vmax=312), 0.01],
    "relh": [
        "coolwarm_r",
        r"$\mathrm{RH}$",
        TwoSlopeNorm(vmin=50, vcenter=100, vmax=104),
        0.5,
    ],
    "qliq": ["YlGnBu", r"$q_{l}$", Normalize(vmin=0.0, vmax=1.4), 0.3],
}

cleo_ds = open_ds_to_km(cleo_cat["long1974"])
pysdm_ds = open_ds_to_km(pysdm_cat["long1974"])
for axs, (var, (cmap, cbar_label, norm, maxdiff)) in zip(axes, variables.items()):
    p4p.thermodynamics_comparison_plot(
        axs,
        cleo_ds,
        pysdm_ds,
        var,
        cbar_label=cbar_label,
        kwargs={"cmap": cmap, "norm": norm},
        kwargs_diff={"vmin": -maxdiff, "vmax": maxdiff},
        add_stipple=True,  # dots where difference larger than "variability error"
        use_standard_error=False,  # False, "variability error" is run-to-run variability
        mask_insignificant=True,  # mask where difference ≤ combined standard error (no systematic difference)
        mask_colour=mask_colour,
    )
for ax in axes[1, :2]:  # RH row: Cleo and PySDM panels (not the difference)
    cbar_ax = ax.child_axes[0]  # inset axes holding the colourbar
    cbar_ax.set_yticks([50, 60, 70, 80, 90, 100, 101, 102, 103, 104])

cloud_lines = {"cloud base": "--", "cloud top": ":"}  # label: linestyle
for i, (ds, model, diff_colour) in enumerate(
    zip([cleo_ds, pysdm_ds], ["Cleo", "PySDM"], ["dimgrey", "darkred"])
):
    cloud_base, _, cloud_top = p4p.get_cloud_heights(ds)
    for (label, lstyle), heights in zip(cloud_lines.items(), (cloud_base, cloud_top)):
        for ax, color in zip(axes[:, i], ["w", "k", "k"]):  # model's own column
            ax.plot(heights.time, heights, color=color, linestyle=lstyle, linewidth=1)
        for ax in axes[:, -1]:  # difference column: both models
            ax.plot(
                heights.time,
                heights,
                color=diff_colour,
                linestyle=lstyle,
                linewidth=1,
                label=f"{model} {label}",
            )
order = [0, 2, 1, 3]  # Cleo base, PySDM base, Cleo top, PySDM top
handles, labels = axes[0, -1].get_legend_handles_labels()
handles = [handles[i] for i in order]
labels = [labels[i] for i in order]
mask_handle = Patch(facecolor=mask_colour, label=r"within $\pm\sigma_{\bar{x}}$")
handles.append(mask_handle)
labels.append(mask_handle.get_label())
axes[0, -1].legend(handles, labels, loc="upper right")

cloud_handles = [
    Line2D([], [], color="dimgrey", linestyle=lstyle, linewidth=1, label=label)
    for label, lstyle in cloud_lines.items()
]
axes[0, 0].legend(handles=cloud_handles, loc="upper right")
axes[0, 1].legend(handles=cloud_handles, loc="upper right")

for ax in axes[:-1, :].flatten():
    ax.set_xlabel("")
for ax in axes[:, 1:].flatten():
    ax.set_ylabel("")
for ax in axes[-1, :]:
    ax.set_xlabel("time / s")
for ax in axes[:, 0]:
    ax.set_ylabel("height / km")

axes[0, 0].set_xlim([0.0, 3600])  # sharex=True -> xlim applies to all axes
axes[0, 0].set_ylim([0.0, 3])  # sharey=True -> ylim applies to all axes

for ax, model in zip(axes[0, :], ("Cleo", "PySDM", "Cleo - PySDM")):
    ax.set_title(model, fontweight="bold")

for ax, letter in zip(axes.flatten(), "abcdefghi"):
    ax.set_title(f"{letter})", loc="left", fontweight="bold")

filename = "testing_fig3"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Effect of Kernel Choices
fig, axes = plt.subplots(nrows=6, ncols=1, figsize=(12, 16), sharex=True)
axs = axes

for name, (label, color, alpha, lwdth) in styles_kernels.items():
    for dataset, (model, lstyle) in zip(
        [cleo_cat[name], pysdm_cat[name]], [cleo_lstyle, pysdm_lstyle]
    ):
        ds = open_ds_to_km(dataset)
        full_label = f"{model}: {label}"
        kwargs = {
            "linestyle": lstyle,
            "label": full_label,
            "color": color,
            "alpha": alpha,
            "linewidth": lwdth,
        }
        p4p.plot_lwp(axs[0], ds, **kwargs)
        p4p.plot_rolling_surfprecip(axs[1], ds, **kwargs)
        p4p.plot_accumulated_surfprecip(axs[2], ds, **kwargs)
        p4p.plot_incloud_mean_numconc(axs[3], ds, **kwargs)
        p4p.plot_dvol(axs[4], ds, **kwargs)
        p4p.plot_dvol_sigma(axs[5], ds, **kwargs)

axs[0].legend()
axs[4].set_yscale("log")
axs[5].set_yscale("log")

axs[0].set_xlim(0, 3600)  # sharex=True -> xlim applies to all axes

fig.tight_layout()

filename = "testing_fig5_raw"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)


# %% Plot Effect of Ventilation Choices (PySDM only)
fig, axes = plt.subplots(nrows=6, ncols=1, figsize=(12, 16), sharex=True)
axs = axes

for name, (label, color, alpha, lwdth) in styles_fv.items():
    dataset = pysdm_cat[name]
    model, lstyle = pysdm_lstyle
    ds = open_ds_to_km(dataset)
    full_label = f"{model}: {label}"
    kwargs = {
        "linestyle": lstyle,
        "label": full_label,
        "color": color,
        "alpha": alpha,
        "linewidth": lwdth,
    }
    p4p.plot_lwp(axs[0], ds, **kwargs)
    p4p.plot_rolling_surfprecip(axs[1], ds, **kwargs)
    p4p.plot_accumulated_surfprecip(axs[2], ds, **kwargs)
    p4p.plot_incloud_mean_numconc(axs[3], ds, **kwargs)
    p4p.plot_dvol(axs[4], ds, **kwargs)
    p4p.plot_dvol_sigma(axs[5], ds, **kwargs)

axs[0].legend()
axs[4].set_yscale("log")
axs[5].set_yscale("log")

axs[0].set_xlim(0, 3600)  # sharex=True -> xlim applies to all axes

fig.tight_layout()

filename = "testing_fig6_raw"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Effect of Thermo choices (partially Cleo only)
fig, axes = plt.subplots(nrows=6, ncols=1, figsize=(12, 16), sharex=True)
axs = axes

for name, (label, color, alpha, lwdth) in styles_thermo.items():
    if "condevap_only" in name:
        continue
    for cat, (model, lstyle) in [
        (cleo_cat, cleo_lstyle),
        (pysdm_cat, pysdm_lstyle),
    ]:
        if name not in cat:
            continue  # e.g. Cleo-only ensemble
        dataset = cat[name]

        ds = open_ds_to_km(dataset)
        full_label = f"{model}: {label}"
        kwargs = {
            "linestyle": lstyle,
            "label": full_label,
            "color": color,
            "alpha": alpha,
            "linewidth": lwdth,
        }
        p4p.plot_lwp(axs[0], ds, **kwargs)
        p4p.plot_rolling_surfprecip(axs[1], ds, **kwargs)
        p4p.plot_accumulated_surfprecip(axs[2], ds, **kwargs)
        p4p.plot_incloud_mean_numconc(axs[3], ds, **kwargs)
        p4p.plot_dvol(axs[4], ds, **kwargs)
        p4p.plot_dvol_sigma(axs[5], ds, **kwargs)

axs[0].legend()
axs[4].set_yscale("log")
axs[5].set_yscale("log")

axs[0].set_xlim(0, 3600)  # sharex=True -> xlim applies to all axes

fig.tight_layout()

filename = "testing_fig7_raw"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot combined figure of kernel, ventilation, and thermo differences
fig, axes = plt.subplots(nrows=6, ncols=2, figsize=(12, 16), sharex=True)

use_stderr = False
time_slice = slice(None, 3600)

axs = axes[:, 0]
kernels2plot = ["consteffhydro_0p75", "berry1967"]
kernel_ref = ["long1974"] * 2
for name, ref in zip(kernels2plot, kernel_ref):
    label, color, alpha, lwdth = styles_kernels[name]
    for dataset, dataset_ref, (model, lstyle) in zip(
        [cleo_cat[name], pysdm_cat[name]],
        [cleo_cat[ref], pysdm_cat[ref]],
        [cleo_lstyle, pysdm_lstyle],
    ):
        ds = open_ds_to_km(dataset).sel(time=time_slice, time_sds=time_slice)
        ds_ref = open_ds_to_km(dataset_ref).sel(time=time_slice, time_sds=time_slice)
        full_label = f"{model}: {label}"
        kwargs = {
            "linestyle": lstyle,
            "label": full_label,
            "color": color,
            "alpha": alpha,
            "linewidth": lwdth,
        }
        p4p.plot_lwp(axs[0], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
        p4p.plot_rolling_surfprecip(
            axs[1], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_accumulated_surfprecip(
            axs[2], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_incloud_mean_numconc(
            axs[3], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_dvol(axs[4], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
        p4p.plot_dvol_sigma(
            axs[5], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )

axs = axes[:, 0]
vent2plot = ["long1974_nofv", "consteffhydro_0p75_nofv", "condevap_only_nofv"]
vent_ref = ["long1974", "consteffhydro_0p75", "condevap_only"]
model, lstyle = pysdm_lstyle
for name, ref in zip(vent2plot, vent_ref):
    label, color, alpha, lwdth = styles_fv[name]
    dataset = pysdm_cat[name]
    dataset_ref = pysdm_cat[ref]

    ds = open_ds_to_km(dataset).sel(time=time_slice, time_sds=time_slice)
    ds_ref = open_ds_to_km(dataset_ref).sel(time=time_slice, time_sds=time_slice)
    full_label = f"{model}: {label}"
    kwargs = {
        "linestyle": lstyle,
        "label": full_label,
        "color": color,
        "alpha": alpha,
        "linewidth": lwdth,
    }
    p4p.plot_lwp(axs[0], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
    p4p.plot_rolling_surfprecip(
        axs[1], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
    )
    p4p.plot_accumulated_surfprecip(
        axs[2], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
    )
    p4p.plot_incloud_mean_numconc(
        axs[3], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
    )
    p4p.plot_dvol(axs[4], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
    p4p.plot_dvol_sigma(axs[5], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)

axs = axes[:, 1]
thermo2plot = ["long1974_approxdrhod", "long1974_exner", "long1974_exneruniformrho"]
thermo_ref = ["long1974_7200s"] * 3
for name, ref in zip(thermo2plot, thermo_ref):
    label, color, alpha, lwdth = styles_thermo[name]
    for cat, (model, lstyle) in [
        (cleo_cat, cleo_lstyle),
        (pysdm_cat, pysdm_lstyle),
    ]:
        if name not in cat or ref not in cat:
            continue  # e.g. Cleo-only ensemble
        dataset = cat[name]
        dataset_ref = cat[ref]

        ds = open_ds_to_km(dataset).sel(time=time_slice, time_sds=time_slice)
        ds_ref = open_ds_to_km(dataset_ref).sel(time=time_slice, time_sds=time_slice)
        full_label = f"{model}: {label}"
        kwargs = {
            "linestyle": lstyle,
            "label": full_label,
            "color": color,
            "alpha": alpha,
            "linewidth": lwdth,
        }
        p4p.plot_lwp(axs[0], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
        p4p.plot_rolling_surfprecip(
            axs[1], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_accumulated_surfprecip(
            axs[2], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_incloud_mean_numconc(
            axs[3], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )
        p4p.plot_dvol(axs[4], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs)
        p4p.plot_dvol_sigma(
            axs[5], ds, ref=ds_ref, use_standard_error=use_stderr, **kwargs
        )

for ax in axes[0, :]:
    ax.legend()

axes[0, 0].set_xlim(0, 3600)  # sharex=True -> xlim applies to all axes

fig.tight_layout()

filename = "testing_fig567"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Effect of Updraught and Numconc
fig, axes = plt.subplots(nrows=6, ncols=3, figsize=(16, 24), sharex=True)

col0 = ["long1974_7200s", "long1974_w2_numconc50", "long1974_w4_numconc50"]
col1 = ["long1974_numconc150_7200s", "long1974_w2_numconc150", "long1974_w4_numconc150"]
col2 = ["long1974_numconc300_7200s", "long1974_w2_numconc300", "long1974_w4_numconc300"]

for a, col in enumerate([col0, col1, col2]):
    axs = axes[:, a]
    for name in col:
        label, color, alpha, lwdth = styles_numconc_updraught[name]
        for dataset, (model, lstyle) in zip(
            [cleo_cat[name], pysdm_cat[name]], [cleo_lstyle, pysdm_lstyle]
        ):
            ds = open_ds_to_km(dataset)
            full_label = f"{model}: {label}"
            kwargs = {
                "linestyle": lstyle,
                "label": full_label,
                "color": color,
                "alpha": alpha,
                "linewidth": lwdth,
            }
            p4p.plot_lwp(axs[0], ds, **kwargs)
            p4p.plot_rolling_surfprecip(axs[1], ds, **kwargs)
            p4p.plot_accumulated_surfprecip(axs[2], ds, **kwargs)
            p4p.plot_incloud_mean_numconc(axs[3], ds, **kwargs)
            p4p.plot_dvol(axs[4], ds, **kwargs)
            p4p.plot_dvol_sigma(axs[5], ds, **kwargs)

axes[0, 0].legend()
axes[0, 0].set_title(r"$N_{\mathrm{a}}=50\,\mathrm{cm^{-3}}$")
axes[0, 1].set_title(r"$N_{\mathrm{a}}=150\,\mathrm{cm^{-3}}$")
axes[0, 2].set_title(r"$N_{\mathrm{a}}=300\,\mathrm{cm^{-3}}$")
axes[0, 0].set_xlim(0, 7200)  # sharex=True -> xlim applies to all axes
for ax in axes[4, :]:
    ax.set_yscale("log")
for ax in axes[5, :]:
    ax.set_yscale("log")
for ax in axes[-1, :]:
    ax.set_xlabel("time / s")

fig.tight_layout()

filename = "testing_fig4"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Hill Figure 2 for different thermodynamics (Partially Cleo only)
experiment_stems = ["condevap_only", "long1974"]
for stem in experiment_stems:
    fig, axes = plt.subplots(nrows=4, ncols=3, figsize=(16, 24), sharey=True)

    time2plot = 600  # [s]

    col0 = [stem, f"{stem}_approxdrhod"]
    col1 = [f"{stem}_exner"]
    col2 = [f"{stem}_exneruniformrho"]
    for a, col in enumerate([col0, col1, col2]):
        axs = axes[:, a]
        for name in col:
            label, color, alpha, lwdth = styles_thermo[name]
            for cat, (model, lstyle) in [
                (cleo_cat, cleo_lstyle),
                (pysdm_cat, pysdm_lstyle),
            ]:
                if name not in cat:
                    continue  # e.g. Cleo-only ensemble
                dataset = cat[name]
                ds = open_ds_to_km(dataset)
                full_label = f"{model}: {label}"
                kwargs = {
                    "linestyle": lstyle,
                    "label": full_label,
                    "color": color,
                    "alpha": alpha,
                    "linewidth": lwdth,
                }
                p4p.plot_lwc_vertical_profile(axs[0], ds, time2plot, **kwargs)
                p4p.plot_incloud_numconc_vertical_profile(
                    axs[1], ds, time2plot, **kwargs
                )
                p4p.plot_dvol_vertical_profile(axs[2], ds, time2plot, **kwargs)
                p4p.plot_dvol_sigma_vertical_profile(axs[3], ds, time2plot, **kwargs)

    axes[0, 0].legend()

    axes[0, 0].set_title(r"$H$ Profiles")
    axes[0, 1].set_title(r"$\Pi$ Profiles (Shipway and Hill 2012)")
    axes[0, 2].set_title(r"$\Pi$, const. $\rho_{d}$ (Hill et al. 2023)")

    axes[0, 0].set_ylim(0, 3)  # sharey=True -> ylim applies to all axes
    for ax in axes[0, :]:
        ax.set_xlim([0, 3])
    for ax in axes[1, :]:
        ax.set_xlim([0, 65])
    for ax in axes[2, :]:
        ax.set_xlim([10, 100])
        ax.set_xscale("log")
    for ax in axes[3, :]:
        ax.set_xlim([1e-1, 100])
        ax.set_xscale("log")
    for ax in axes[0, :]:
        ax.set_ylabel("height / km")

    fig.tight_layout()

    filename = f"testing_fig4_vertical_thermoprofiles_{stem}"
    plt.show()
    save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Hill Figure 2 for different numconcs and kernels
fig, axes = plt.subplots(nrows=4, ncols=4, figsize=(16, 24), sharey=True)

time2plot = 600  # [s]

col0 = ["berry1967", "condevap_only"]
col1 = ["long1974", "consteffhydro_0p75"]
col2 = ["long1974_numconc150_7200s"]
col3 = ["long1974_numconc300_7200s"]

for a, col in enumerate([col0, col1, col2, col3]):
    axs = axes[:, a]
    for name in col:
        if name in styles_kernels:
            label, color, alpha, lwdth = styles_kernels[name]
        else:
            label, color, alpha, lwdth = styles_numconc_updraught[name]
        for cat, (model, lstyle) in [
            (cleo_cat, cleo_lstyle),
            (pysdm_cat, pysdm_lstyle),
        ]:
            if name not in cat:
                continue  # e.g. Cleo-only ensemble
            dataset = cat[name]
            ds = open_ds_to_km(dataset)
            full_label = f"{model}: {label}"
            kwargs = {
                "linestyle": lstyle,
                "label": full_label,
                "color": color,
                "alpha": alpha,
                "linewidth": lwdth,
            }
            p4p.plot_lwc_vertical_profile(axs[0], ds, time2plot, **kwargs)
            p4p.plot_incloud_numconc_vertical_profile(axs[1], ds, time2plot, **kwargs)
            p4p.plot_dvol_vertical_profile(axs[2], ds, time2plot, **kwargs)
            p4p.plot_dvol_sigma_vertical_profile(axs[3], ds, time2plot, **kwargs)

axes[0, 0].legend()

wtitle = r"$\tilde{w}_1=3\,\mathrm{kg\,m^{-2}\,s^{-1}}$"
axes[0, 0].set_title(
    "Cond./Evap. Dominant\n" + r"$N_{\mathrm{a}}=50\,\mathrm{cm^{-3}}$; " + wtitle
)
axes[0, 1].set_title(r"$N_{\mathrm{a}}=50\,\mathrm{cm^{-3}}$; " + wtitle)
axes[0, 2].set_title(r"$N_{\mathrm{a}}=150\,\mathrm{cm^{-3}}$; " + wtitle)
axes[0, 3].set_title(r"$N_{\mathrm{a}}=300\,\mathrm{cm^{-3}}$; " + wtitle)

axes[0, 0].set_ylim(0, 3)  # sharey=True -> ylim applies to all axes
for ax in axes[0, :]:
    ax.set_xlim([0, 3])
axes[1, 0].set_xlim([0, 65])
axes[1, 1].set_xlim([0, 65])
axes[1, 2].set_xlim([0, 175])
axes[1, 3].set_xlim([0, 325])
for ax in axes[2, :]:
    ax.set_xlim([10, 100])
    ax.set_xscale("log")
for ax in axes[3, :]:
    ax.set_xlim([1e-1, 100])
    ax.set_xscale("log")
for ax in axes[0, :]:
    ax.set_ylabel("height / km")

fig.tight_layout()

filename = "testing_fig4_vertical_numconckernels"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Effect of Nsupers
fig, axes = plt.subplots(nrows=6, ncols=1, figsize=(12, 16), sharex=True)
axs = axes

for name, (label, color, alpha, lwdth) in styles_nsupers.items():
    for dataset, (model, lstyle) in zip(
        [cleo_cat[name], pysdm_cat[name]], [cleo_lstyle, pysdm_lstyle]
    ):
        ds = open_ds_to_km(dataset)
        full_label = f"{model}: {label}"
        kwargs = {
            "linestyle": lstyle,
            "label": full_label,
            "color": color,
            "alpha": alpha,
            "linewidth": lwdth,
        }
        p4p.plot_lwp(axs[0], ds, **kwargs)
        p4p.plot_rolling_surfprecip(axs[1], ds, **kwargs)
        p4p.plot_accumulated_surfprecip(axs[2], ds, **kwargs)
        p4p.plot_incloud_mean_numconc(axs[3], ds, **kwargs)
        p4p.plot_dvol(axs[4], ds, **kwargs)
        p4p.plot_dvol_sigma(axs[5], ds, **kwargs)

axs[0].legend()
axs[4].set_yscale("log")
axs[5].set_yscale("log")

axs[0].set_xlim(0, 3600)  # sharex=True -> xlim applies to all axes

fig.tight_layout()

filename = "testing_fig8_raw"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %% Plot Nsupers Convergence
fig, axes = plt.subplots(nrows=5, ncols=2, figsize=(12, 16), sharex=True)

x_offsets = {cleo_model: 0.90, pysdm_model: 1.10}  # * offset so models don't overlap
time_slice = slice(None, 3600)


def plot_median_and_mean(ax, metric, ds, x, marker, color, model=None):
    """Plot median with 16th-84th percentile bars (grey, shifted right) and mean +/- std
    (in 'color') of 'metric(ds)' at 'x'. If 'model' is given, add legend labels."""
    errorbar_kwargs = {"fmt": marker, "fillstyle": "none", "capsize": 3}

    def errorbars_from_spread(y1, lower, upper):
        return [[max(y1 - lower, 0.0)], [max(upper - y1, 0.0)]]  # asymmetric bars

    _, (lower, median, upper) = metric(ds, quantiles=(0.16, 0.5, 0.84))
    ax.errorbar(
        x * 1.06,
        median,
        yerr=errorbars_from_spread(median, lower, upper),
        color="grey",
        label=f"{model} (q16, q50, q84)" if model else None,
        **errorbar_kwargs,
    )

    mean, (lower, upper) = metric(ds, use_stddev=True)
    ax.errorbar(
        x,
        mean,
        yerr=errorbars_from_spread(mean, lower, upper),
        color=color,
        label=model + r" ($\mu \pm \sigma$)" if model else None,
        **errorbar_kwargs,
    )


metrics = [
    (p4p.max_lwp, r"max. LWP / kg m$^{-2}$"),
    (p4p.mean_lwp, r"$\overline{\mathrm{LWP}}$ / kg m$^{-2}$"),
    (
        p4p.max_rolling_surfprecip,
        "max. rolling mean\nsurface precip. rate / mm hr$^{-1}$",
    ),
    (p4p.max_accumulated_surfprecip, "total accumulated\nsurface precip. / mm"),
    (p4p.t10, r"$t_{10}$ / s"),
    (p4p.precip_onset_time, "surface precip. onset time / s"),
    (p4p.mean_incloud_numconc, r"in-cloud mean $\overline{N_{d}}$ / cm$^{-3}$"),
    (p4p.max_incloud_numconc, r"max. in-cloud mean $N_{d}$ / cm$^{-3}$"),
    (p4p.max_cloudbase_dvol, r"max. $D_{\mathrm{vol}}$ at cloud base / $\mu$m"),
    (p4p.max_cloudbase_sigma, r"max. $\sigma$ at cloud base / $\mu$m"),
]
for i, (name, (label, _, _, _)) in enumerate(styles_nsupers.items()):
    nsupers = int(label.strip("$").split("=")[-1])  # e.g. "$n=8$" -> 8
    for dataset, (model, marker, color) in zip(
        [cleo_cat[name], pysdm_cat[name]], [cleo_markers, pysdm_markers]
    ):
        ds = open_ds_to_km(dataset).sel(time=time_slice, time_sds=time_slice)
        x = nsupers * x_offsets[model]
        func_args = [ds, x, marker, color, model if i == 0 else None]
        for ax, (func, _) in zip(axes.flatten(), metrics):
            plot_median_and_mean(ax, func, *func_args)

for ax, (_, ylabel) in zip(axes.flatten(), metrics):
    ax.set_ylabel(ylabel)

axes[0, 1].legend()
xticks = [8, 16, 32, 64, 128, 256]
axes[0, 0].set_xscale("log", base=2)
axes[0, 0].set_xticks(xticks)
axes[0, 0].set_xticklabels([str(x) for x in xticks])
for ax in axes[-1, :]:
    ax.set_xlabel(r"$n_{\mathrm{SD}}$")

fig.tight_layout()

filename = "testing_fig8"
plt.show()
save_or_show_figure(fig, args.savefigpath, filename)

# %%
from importlib import reload

p4p = reload(p4p)
