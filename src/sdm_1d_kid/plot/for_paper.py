"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: for_paper.py
Project: plot
Created Date: Friday 11th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Source script for functions to plot Cleo and PySDM 1-D KiD
ensembles run with different collision kernels,
ventilation, thermodynamic settings etc.
"""

# %% ---------------------------- GLOBAL IMPORTS ----------------------------- #
import logging

logger = logging.getLogger(__name__)


# %% ------------------------- FUNCTION DEFINITIONS -------------------------- #
def get_ensembles_catalog(model, path2build, names):
    """Return {ensemble name: path to post-processed dataset} of 'model' for each
    ensemble in 'names' whose dataset exists in path2build (others are skipped with a warning)."""
    paths = {e: path2build / model / e / "postproc" / f"{e}.zarr" for e in names}
    for e, p in paths.items():
        if not p.is_dir():
            logger.warning(f"{model} {e} dataset doesn't exist: {p}")
    return {e: p for e, p in paths.items() if p.is_dir()}


def get_cloud_heights(ds, qcloud_threshold=0.01):
    """Heights of the base, middle and top of the cloud [m] from the ensemble mean cloud
    water mixing ratio, "qcloud" [g/kg], at the time of maximum ensemble mean liquid water
    path in dataset 'ds' (Cleo or PySDM).

    Cloud is where qcloud > 'qcloud_threshold' [g/kg]. Cloud-base and cloud-top are the
    lowest and highest cloudy gridbox centres and mid-cloud is halfway between them.
    Returns (cloud-base height, mid-cloud height, cloud-top height, reference time).
    """
    lwp = ds.lwp.mean("ensemble")
    time_ref = float(lwp.idxmax("time"))
    qcloud = ds.qcloud.mean("ensemble").sel(time=time_ref).compute()
    cloud_heights = qcloud.height.where(qcloud > qcloud_threshold, drop=True)
    if cloud_heights.size == 0:
        raise ValueError(
            f"no cloud (qcloud > {qcloud_threshold} g/kg) at time of max. LWP"
        )

    cloud_base, cloud_top = float(cloud_heights.min()), float(cloud_heights.max())
    cloud_mid = 0.5 * (cloud_base + cloud_top)

    return cloud_base, cloud_mid, cloud_top, time_ref


def _set_ylabel(ax, da, label):
    """Set y label of 'ax' to 'label' and the units of 'da' (if it has any)."""
    units = da.attrs.get("units", "")
    ax.set_ylabel(f"{label}\n/ {units}" if units else label)


def _plot_ensemble_mean_std(
    ax, x, da, dim, step=None, plot_each_member=False, **kwargs
):
    """Plot ensemble mean of 'da' (dims: ensemble, dim) against x, with shading for
    mean +/- one sample standard deviation (ddof=1) across ensemble members.
    Shading lower limit is clipped at 0."""
    da = da.transpose("ensemble", dim)
    mean = da.mean("ensemble")
    std = da.std("ensemble", ddof=1)
    if step is not None:
        if plot_each_member:
            ax.step(x, da.T, where=step, color="grey", linewidth=0.5, alpha=0.3)
        (line,) = ax.step(x, mean, where=step, **kwargs)
    else:
        if plot_each_member:
            ax.plot(x, da.T, color="grey", linewidth=0.5, alpha=0.3)
        (line,) = ax.plot(x, mean, **kwargs)
    ax.fill_between(
        x,
        (mean - std).clip(min=0),
        mean + std,
        step=step,
        color=line.get_color(),
        alpha=0.3,
        linewidth=0,
    )


def plot_lwp(ax, ds, **kwargs):
    """Plot liquid water path against time: ensemble mean (line) and std
    across ensemble members (shading). kwargs are passed to the line plot (e.g. color, label)."""

    _plot_ensemble_mean_std(ax, ds.time, ds.lwp, "time", **kwargs)
    _set_ylabel(ax, ds.lwp, "LWP")


def plot_rolling_surfprecip(ax, ds, plot_each_member=False, **kwargs):
    """Plot (centred) rolling mean of surface precipitation rate against time: ensemble mean
    (line), std across ensemble members (shading) and, if 'plot_each_member'
    is True, each member (thin lines). kwargs are passed to the line plot."""

    da = ds.surfprecip_rolling
    _plot_ensemble_mean_std(
        ax, ds.time, da, "time", plot_each_member=plot_each_member, **kwargs
    )
    _set_ylabel(ax, da, "rolling mean\nsurface precip. rate")


def plot_accumulated_surfprecip(ax, ds, plot_each_member=False, **kwargs):
    """Plot accumulated surface precipitation against time: ensemble mean (line),
    std across ensemble members (shading) and, if 'plot_each_member' is True, each member
    (thin lines). kwargs are passed to the line plot."""

    da = ds.surfprecip_cumulative
    _plot_ensemble_mean_std(
        ax, ds.time, da, "time", plot_each_member=plot_each_member, **kwargs
    )
    _set_ylabel(ax, da, "accumulated\nsurface precip.")


def plot_incloud_mean_numconc(ax, ds, **kwargs):
    """Plot in-cloud mean droplet number concentration against (superdroplet diagnostics)
    time: ensemble mean (line) and std across ensemble members (shading).
    The in-cloud mean is over the gridboxes with N_d > 0, i.e. where LWC > 1e-5 kg m^-3, as
    in Hill et al. (2023) (numconc_d is zero outside cloud). kwargs are passed to the line plot.
    """
    da = ds.numconc_d.where(ds.numconc_d > 0.0).mean("height")
    _plot_ensemble_mean_std(ax, ds.time_sds, da, "time_sds", **kwargs)
    _set_ylabel(ax, ds.numconc_d, "in-cloud mean $N_d$")


def _at_height(da, height):
    """'da' in the gridbox nearest to 'height' [m] (logged)."""
    da = da.sel(height=height, method="nearest")
    logger.info(f"{da.name} plotted at height = {float(da.height)} m")
    return da


def plot_dvol(ax, ds, height=700.0, **kwargs):
    """Plot mean volume diameter, D_vol, at 'height' [m] (nearest gridbox; default 700 m,
    just above cloud base as in Hill et al. 2023) against (superdroplet diagnostics) time:
    ensemble mean (line) and std across ensemble members (shading).
    kwargs are passed to the line plot."""
    da = _at_height(ds.dvol, height)
    _plot_ensemble_mean_std(ax, ds.time_sds, da, "time_sds", **kwargs)
    _set_ylabel(ax, da, f"$D_{{vol}}$ at {height:.0f} m")


def plot_dvol_sigma(ax, ds, height=700.0, **kwargs):
    """Plot standard deviation, sigma, of the droplet diameters about D_vol at 'height' [m]
    (nearest gridbox; default 700 m) against (superdroplet diagnostics) time: ensemble mean
    (line) and std across ensemble members (shading).
    kwargs are passed to the line plot."""
    da = _at_height(ds.dvol_sigma, height)
    _plot_ensemble_mean_std(ax, ds.time_sds, da, "time_sds", **kwargs)
    _set_ylabel(ax, da, f"$\\sigma$ at {height:.0f} m")
