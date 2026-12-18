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


def get_cloud_heights(ds, lwc_threshold=1e-5):
    """Cloud-base, mid-cloud and cloud-top heights [km] at each time in dataset 'ds' (Cleo or
    PySDM) from the ensemble mean cloud liquid water content, LWC = qcloud * rho_dry
    [kg m^-3]. Cloudy gridboxes are those with LWC > 'lwc_threshold' (default 1e-5 kg m^-3,
    as in Hill et al. 2023). Cloud-base and cloud-top are the lowest and highest cloudy
    gridbox centres and mid-cloud is halfway between them. All are NaN at times with no cloud.
    Returns (cloud_base, cloud_mid, cloud_top), each a DataArray with dims (time).
    """
    lwc = (ds.qcloud * 1e-3 * ds.rho_dry).mean("ensemble")  # [g/kg] -> [kg m^-3]
    cloudy_heights = lwc.height.where(
        lwc > lwc_threshold
    )  # (height, time), NaN if not cloudy

    cloud_base = cloudy_heights.min("height")
    cloud_top = cloudy_heights.max("height")
    cloud_mid = 0.5 * (cloud_base + cloud_top)

    attrs = {"units": "km"}
    return (
        cloud_base.assign_attrs(attrs, long_name="cloud-base height"),
        cloud_mid.assign_attrs(attrs, long_name="mid-cloud height"),
        cloud_top.assign_attrs(attrs, long_name="cloud-top height"),
    )


def _set_ylabel(ax, da, label, on_xaxis=False):
    """Set y label of 'ax' to 'label' and the units of 'da' (if it has any)."""
    units = da.attrs.get("units", "")
    if on_xaxis:
        ax.set_xlabel(f"{label}\n/ {units}" if units else label)
    else:
        ax.set_ylabel(f"{label}\n/ {units}" if units else label)


def _plot_ensemble_mean_spread(
    ax,
    da,
    dim,
    step=None,
    plot_each_member=False,
    quantiles=(0.16, 0.84),
    plot_std=False,
    **kwargs,
):
    """Plot ensemble mean of 'da' (dims: ensemble, dim) against coordinate 'dim',
    with shading for quantiles or for mean +/- one sample standard deviation (ddof=1)
    with shading lower limit clipped at 0 across ensemble members."""
    da = da.transpose("ensemble", dim).dropna(dim, how="all")
    x = da[dim]  # x matching the dropped NaNs

    ### plot mean
    mean = da.mean("ensemble")
    if step is not None:
        if plot_each_member:
            ax.step(x, da.T, where=step, color="grey", linewidth=0.5, alpha=0.3)
        (line,) = ax.step(x, mean, where=step, **kwargs)
    else:
        if plot_each_member:
            ax.plot(x, da.T, color="grey", linewidth=0.5, alpha=0.3)
        (line,) = ax.plot(x, mean, **kwargs)

    ### plot spread, either as standard deviation or as quantiles
    if plot_std:
        std = da.std("ensemble", ddof=1)
        lower, upper = (mean - std).clip(min=0), mean + std
    else:
        lower, upper = da.chunk({"ensemble": -1}).quantile(quantiles, dim="ensemble")
    ax.fill_between(
        x,
        lower,
        upper,
        step=step,
        color=line.get_color(),
        alpha=0.3,
        linewidth=0,
    )


def _plot_vertical_ensemble_mean_spread(
    ax,
    da,
    dim,
    plot_each_member=False,
    quantiles=(0.16, 0.84),
    plot_std=False,
    **kwargs,
):
    """Plot ensemble mean of 'da' (dims: ensemble, dim) against coordinate 'dim',
    vertically, i.e. with 'dim' on the yaxis, with shading for quantiles or for
    mean +/- one sample standard deviation (ddof=1) with shading lower limit
    clipped at 0 across ensemble members."""
    da = da.transpose("ensemble", dim).dropna(dim, how="all")
    y = da[dim]  # y matching the dropped NaNs

    ### plot mean
    mean = da.mean("ensemble")
    if plot_each_member:
        ax.plot(da.T, y, color="grey", linewidth=0.5, alpha=0.3)
    (line,) = ax.plot(mean, y, **kwargs)

    ### plot spread, either as standard deviation or as quantiles
    if plot_std:
        std = da.std("ensemble", ddof=1)
        lower, upper = (mean - std).clip(min=0), mean + std
    else:
        lower, upper = da.chunk({"ensemble": -1}).quantile(quantiles, dim="ensemble")
    ax.fill_betweenx(
        y,
        lower,
        upper,
        color=line.get_color(),
        alpha=0.3,
        linewidth=0,
    )


def _plot_ensemble_diffmean_diffspread(
    ax,
    da,
    ref_da,
    dim,
    step=None,
    use_standard_error=False,
    **kwargs,
):
    """Plot difference of ensemble means, mean('da') - mean('ref_da') (dims: ensemble, dim),
    against coordinate 'dim' of 'da', with shading for +/- the combined spread of the two
    ensembles, sqrt(std_da^2 + std_ref^2), using the sample (ddof=1) standard deviations
    across ensemble members or, if 'use_standard_error' is True, their standard errors of
    the mean, std / sqrt(ensemble size)."""
    import numpy as np

    da = da.transpose("ensemble", dim).dropna(dim, how="all")
    x = da[dim]  # x matching the dropped NaNs

    def mean_and_spread_sqrd(d):
        variance = d.var("ensemble", ddof=1)
        if use_standard_error:
            variance = variance / d.count("ensemble")
        return d.mean("ensemble"), variance

    mean, spread_sqrd = mean_and_spread_sqrd(da)
    ref_mean, ref_spread_sqrd = mean_and_spread_sqrd(ref_da)

    ### plot difference of means
    diffmean = mean - ref_mean
    if step is not None:
        (line,) = ax.step(x, diffmean, where=step, **kwargs)
    else:
        (line,) = ax.plot(x, diffmean, **kwargs)

    ### plot combined spread (NaN, i.e. no shading, if either ensemble has one member)
    diffspread = np.sqrt(spread_sqrd + ref_spread_sqrd)
    ax.fill_between(
        x,
        diffmean - diffspread,
        diffmean + diffspread,
        step=step,
        color=line.get_color(),
        alpha=0.3,
        linewidth=0,
    )


def _plot_ensemble_colourmap(ax, da, cbar_label, cbar_kwargs=None, **kwargs):
    """Colourmap of 'da' (dims: height, time) with time on the x-axis and height
    on the y-axis, and its colourbar just to the right of the axes (so that
    the axes keep the same width as axes without a colourbar)."""
    cax = ax.inset_axes([1.02, 0.0, 0.03, 1.0])
    da.plot.pcolormesh(
        ax=ax,
        x="time",
        y="height",
        cbar_ax=cax,
        cbar_kwargs={"label": cbar_label, **(cbar_kwargs or {})},
        **kwargs,
    )


def plot_lwp(ax, ds, ref=None, use_standard_error=False, **kwargs):
    """Plot liquid water path (or difference from ref) against time: ensemble mean
    (line) and spread across ensemble members (shading).
    kwargs are passed to the line plot
    (e.g. color, label)."""
    da = ds.lwp
    ylabel = "LWP"
    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        da_ref = ref.lwp
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(ax, da, "time", **kwargs)
    _set_ylabel(ax, da, ylabel)


def plot_rolling_surfprecip(
    ax, ds, ref=None, use_standard_error=False, plot_each_member=False, **kwargs
):
    """Plot (centred) rolling mean of surface precipitation rate (or difference from ref)
    against time: ensemble mean (line), spread across ensemble members (shading).
    if 'plot_each_member' is True, each member (thin lines) - not possible for difference plot.
    kwargs are passed to the line plot."""

    da = ds.surfprecip_rolling
    ylabel = "rolling mean\nsurface precip. rate"
    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        da_ref = ref.surfprecip_rolling
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(
            ax, da, "time", plot_each_member=plot_each_member, **kwargs
        )
    _set_ylabel(ax, da, ylabel)


def plot_accumulated_surfprecip(
    ax, ds, ref=None, use_standard_error=False, plot_each_member=False, **kwargs
):
    """Plot accumulated surface precipitation (or difference from ref) against time:
    ensemble mean (line), spread across ensemble members (shading).
    if 'plot_each_member' is True, each member (thin lines) - not possible for difference plot.
    kwargs are passed to the line plot."""

    da = ds.surfprecip_cumulative
    ylabel = "accumulated\nsurface precip."
    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        da_ref = ref.surfprecip_cumulative
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(
            ax, da, "time", plot_each_member=plot_each_member, **kwargs
        )
    _set_ylabel(ax, da, ylabel)


def plot_incloud_mean_numconc(ax, ds, ref=None, use_standard_error=False, **kwargs):
    """Plot in-cloud mean droplet number concentration (or difference from ref)
    against (superdroplet diagnostics) time: ensemble mean (line) and spread across
    ensemble members (shading). The in-cloud mean is over the gridboxes
    with N_d > 0, i.e. where LWC > 1e-5 kg m^-3, as in Hill et al. (2023)
    (numconc_d is zero outside cloud). kwargs are passed to the line plot.
    """
    da = ds.numconc_d.where(ds.numconc_d > 0.0).mean("height")
    ylabel = r"in-cloud mean $N_{d}$"
    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        da_ref = ref.numconc_d.where(ref.numconc_d > 0.0).mean("height")
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time_sds", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(ax, da, "time_sds", **kwargs)
    _set_ylabel(ax, ds.numconc_d, ylabel)


def _at_height(da, height):
    """'da' in the gridbox nearest to 'height' [km] (logged)."""
    da = da.sel(height=height, method="nearest")
    logger.info(f"{da.name} plotted at height = {float(da.height)} km")
    return da


def _at_cloud_base(da, ds):
    """'da' (dims: ..., height, time_sds) in the cloud-base gridbox at each time (see
    get_cloud_heights). NaN at times with no cloud."""
    cloud_base = get_cloud_heights(ds)[0]
    cloud_base = cloud_base.sel(time=da.time_sds, method="nearest").drop_vars("time")
    cloud_base = cloud_base.compute()  # dims: time_sds
    has_cloud = cloud_base.notnull()
    heights = cloud_base.fillna(float(da.height[0]))  # any valid height, masked below
    logger.info(f"{da.name} plotted at cloud base")
    return da.sel(height=heights, method="nearest").where(has_cloud)


def plot_dvol(ax, ds, ref=None, use_standard_error=False, height=None, **kwargs):
    """Plot mean volume diameter, D_vol, at 'height' [km] (nearest gridbox) or, if height is
    None (default), at cloud base (lowest height with LWC > 1e-5 kg m^-3) at each time
    (or plot difference from ref at its 'height'), against (superdroplet diagnostics)
    time: ensemble mean (line) and spread across ensemble members (shading).
    kwargs are passed to the line plot."""
    if height is None:
        da = _at_cloud_base(ds.dvol, ds)
        height_label = "cloud base"
    else:
        da = _at_height(ds.dvol, height)
        height_label = f"{height:.2f} km"
    ylabel = r"$D_{\mathrm{vol}}$" + f" at {height_label}"

    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        if height is None:
            da_ref = _at_cloud_base(ref.dvol, ref)
        else:
            da_ref = _at_height(ref.dvol, height)
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time_sds", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(ax, da, "time_sds", **kwargs)
    _set_ylabel(ax, da, ylabel)


def plot_dvol_sigma(ax, ds, ref=None, use_standard_error=False, height=None, **kwargs):
    """Plot standard deviation, sigma, of the droplet diameters about D_vol at 'height' [km]
    (nearest gridbox) or, if height is None (default), at cloud base (lowest height with
    LWC > 1e-5 kg m^-3) at each time, (or plot difference from ref at its 'height'),
    against (superdroplet diagnostics) time: ensemble mean (line) and spread across
    ensemble members (shading). kwargs are passed to the line plot."""
    if height is None:
        da = _at_cloud_base(ds.dvol_sigma, ds)
        height_label = "cloud base"
    else:
        da = _at_height(ds.dvol_sigma, height)
        height_label = f"{height:.2f} km"
    ylabel = f"$\\sigma$ at {height_label}"

    if ref is not None:
        ylabel = r"$\Delta$" + ylabel
        if height is None:
            da_ref = _at_cloud_base(ref.dvol_sigma, ref)
        else:
            da_ref = _at_height(ref.dvol_sigma, height)
        _plot_ensemble_diffmean_diffspread(
            ax, da, da_ref, "time_sds", use_standard_error=use_standard_error, **kwargs
        )
    else:
        _plot_ensemble_mean_spread(ax, da, "time_sds", **kwargs)
    _set_ylabel(ax, da, ylabel)


def plot_lwc_vertical_profile(ax, ds, time2plot, **kwargs):
    """Plot liquid water content at time nearest 'time2plot' against height:
    ensemble mean (line) and spread across ensemble members (shading).
    kwargs are passed to the line plot
    (e.g. color, label)."""
    ylabel = "LWC"
    da = ds.lwc.sel(time=time2plot, method="nearest")
    logger.info(f"{da.name} vertical profile plotted at time = {float(da.time)} s")

    _plot_vertical_ensemble_mean_spread(ax, da, "height", **kwargs)
    _set_ylabel(ax, da, ylabel, on_xaxis=True)


def plot_incloud_numconc_vertical_profile(ax, ds, time2plot, **kwargs):
    """Plot in-cloud droplet number concentration at time nearest 'time2plot'
    against height: ensemble mean (line) and spread across
    ensemble members (shading). The in-cloud mean is over the gridboxes
    with N_d > 0, i.e. where LWC > 1e-5 kg m^-3, as in Hill et al. (2023)
    (numconc_d is zero outside cloud). kwargs are passed to the line plot.
    """
    ylabel = r"in-cloud $N_{d}$"
    da = ds.numconc_d.sel(time_sds=time2plot, method="nearest")
    logger.info(f"{da.name} vertical profile plotted at time = {float(da.time_sds)} s")

    _plot_vertical_ensemble_mean_spread(ax, da, "height", **kwargs)
    _set_ylabel(ax, ds.numconc_d, ylabel, on_xaxis=True)


def plot_dvol_vertical_profile(ax, ds, time2plot, **kwargs):
    """Plot mean volume diameter, D_vol, at time nearest 'time2plot'
    against height: ensemble mean (line) and spread across ensemble members (shading).
    kwargs are passed to the line plot."""
    ylabel = r"$D_{\mathrm{vol}}$"
    da = ds.dvol.sel(time_sds=time2plot, method="nearest")
    logger.info(f"{da.name} vertical profile plotted at time = {float(da.time_sds)} s")

    _plot_vertical_ensemble_mean_spread(ax, da, "height", **kwargs)
    _set_ylabel(ax, da, ylabel, on_xaxis=True)


def plot_dvol_sigma_vertical_profile(ax, ds, time2plot, **kwargs):
    """Plot standard deviation, sigma, of the droplet diameters about D_vol at
    time nearest 'time2plot' against height: ensemble mean (line) and spread across
    ensemble members (shading). kwargs are passed to the line plot."""
    ylabel = r"$\sigma$"
    da = ds.dvol_sigma.sel(time_sds=time2plot, method="nearest")
    logger.info(f"{da.name} vertical profile plotted at time = {float(da.time_sds)} s")

    _plot_vertical_ensemble_mean_spread(ax, da, "height", **kwargs)
    _set_ylabel(ax, da, ylabel, on_xaxis=True)


def thermodynamics_comparison_plot(
    axs,
    cleo_ds,
    pysdm_ds,
    var,
    cbar_label="",
    kwargs=None,
    kwargs_diff=None,
    add_stipple=True,
    use_standard_error=False,
    mask_insignificant=True,
    mask_colour="honeydew",
):
    """Colourmaps (time on x, height [km] on y) of the ensemble mean of 'var' for Cleo
    (axs[0]) and PySDM (axs[1]) on the same colour scale, and of their difference,
    Cleo - PySDM, on a colour scale symmetric about zero (axs[2]). PySDM is interpolated onto
    Cleo's time and height coordinates for the difference. 'kwargs' and 'kwargs_diff' are
    dicts passed to the pcolormesh of the models and of the difference respectively.

    If 'add_stipple' is True, the difference is stippled where it is significant: where
    |Cleo mean - PySDM mean| > sqrt(std_Cleo^2 + std_PySDM^2). If use_standard_error is False,
    std_Cleo and std_PySDM are the sample (ddof=1) standard deviations across each model's
    ensemble members, i.e. stippling tests if difference in means < run-to-run variability.
    If use_standard_error is True, std_Cleo and std_PySDM are standard errors of the mean,
    i.e. stippling tests if difference in means < ensemble-to-ensemble mean's variability
    (caused by having a different sample 'ensemble_size' number of runs).

    If 'mask_insignificant' is True, the difference is filled in 'mask_colour' where it is
    not significant by the standard error test, i.e. where
    |Cleo mean - PySDM mean| <= sqrt(SE_Cleo^2 + SE_PySDM^2) (no systematic difference).
    """
    import numpy as np
    from matplotlib.colors import ListedColormap

    ### --- check coords for plot --- ###
    coord_differs = [
        c for c in ("time", "height") if not cleo_ds[c].equals(pysdm_ds[c])
    ]
    if coord_differs:
        logger.warning(
            f"Cleo and PySDM {' and '.join(coord_differs)} coords differ, so PySDM is "
            "interpolated onto Cleo's coords for the difference plots"
        )

    ### --- ensemble means and difference with height --- ###
    def interp_to_cleo_coords(da):
        return da.interp(time=cleo_ds.time, height=cleo_ds.height)

    cleo = cleo_ds[var].mean("ensemble").compute()
    pysdm = pysdm_ds[var].mean("ensemble").compute()
    diff = cleo - interp_to_cleo_coords(pysdm)
    units = cleo_ds[var].attrs.get("units", "")

    ### --- Cleo and PySDM with the same colour scale --- ###
    kwargs = kwargs or {}
    if "norm" not in kwargs:
        kwargs = {
            "vmin": float(min(cleo.min(), pysdm.min())),
            "vmax": float(max(cleo.max(), pysdm.max())),
            **kwargs,
        }
    _plot_ensemble_colourmap(axs[0], cleo, f"mean {cbar_label} / {units}", **kwargs)
    _plot_ensemble_colourmap(axs[1], pysdm, f"mean {cbar_label} / {units}", **kwargs)

    ### --- difference, symmetric about zero --- ###
    maxdiff = float(np.abs(diff).max())
    kwargs_diff = {
        "vmin": -maxdiff,
        "vmax": maxdiff,
        "cmap": "RdGy",
        **(kwargs_diff or {}),
    }
    _plot_ensemble_colourmap(
        axs[2], diff, f"difference of mean {cbar_label} / {units}", **kwargs_diff
    )

    ### --- combined spread of the two ensembles on Cleo's coords --- ###
    def combined_spread(use_standard_error):
        """sqrt(std_Cleo^2 + std_PySDM^2), or of their standard errors of the mean."""

        def spread_sqrd(ds):
            variance = ds[var].var("ensemble", ddof=1)
            if use_standard_error:
                variance = variance / ds.sizes["ensemble"]
            return variance

        return np.sqrt(
            spread_sqrd(cleo_ds) + interp_to_cleo_coords(spread_sqrd(pysdm_ds))
        )

    ### --- fill where difference is not significant by standard error --- ###
    if mask_insignificant:
        is_insignificant = (
            np.abs(diff) <= combined_spread(use_standard_error=True)
        ).compute()
        is_insignificant.where(is_insignificant).astype(float).plot.pcolormesh(
            ax=axs[2],
            x="time",
            y="height",
            cmap=ListedColormap([mask_colour]),
            add_colorbar=False,
            add_labels=False,
        )
        logger.info(
            f"{var} difference not significant (standard error) in "
            f"{float(is_insignificant.mean()) * 100:.3g}% of (time, height) points"
        )

    ### --- stippling where difference exceeds combined spread of ensembles --- ###
    if add_stipple:
        is_significant = (
            np.abs(diff) > combined_spread(use_standard_error=use_standard_error)
        ).compute()
        axs[2].contourf(
            is_significant.time,
            is_significant.height,
            is_significant.transpose("height", "time").astype(float),
            levels=[0.5, 1.5],
            colors="none",
            hatches=["...."],
            hatchcolor="k",
            hatch_linewidth=0.5,
        )
        logger.info(
            f"{var} difference significant in {float(is_significant.mean()) * 100:.3g}% "
            "of (time, height) points"
        )

    relative = maxdiff / float(np.abs(cleo).where(cleo != 0).mean()) * 100
    logger.info(
        f"{var} max difference = {maxdiff:.3g} {units} ({relative:.3g}% relative to mean)"
    )


# %% ------------------- SUMMARY STATISTICS OF ENSEMBLES -------------------- #
def _ensemble_spread(da, quantiles=(0.16, 0.5, 0.84), stddev=False, std_err=False):
    """Spread of 'da' across its ensemble members (dimension "ensemble").

    Returns the mean +/- standard error of the ensemble mean, std / sqrt(n), if 'std_err' is True,
    else the mean +/- sample (ddof=1) standard deviation if 'stddev' is True, else
    the 'quantiles' of the members (with a new "quantile" dimension). NaN members
    (e.g. at times without cloud) are ignored, so n is the number of members with a value.
    """
    import numpy as np

    if stddev or std_err:
        mean = da.mean(dim="ensemble")
        std = da.std(dim="ensemble", ddof=1)
        if std_err:
            err = std / np.sqrt(da.count("ensemble"))
            return mean - err, mean + err
        else:
            return mean - std, mean + std
    else:
        return da.chunk({"ensemble": -1}).quantile(quantiles, dim="ensemble")


def _first_time(condition, dim):
    """Value of coordinate 'dim' when 'condition' (dims: ensemble, dim) is first True, for
    each ensemble member (NaN for members where it is never True)."""
    condition = condition.compute()  # small (ensemble, dim), so index with numpy
    first = condition.argmax(dim)  # index of first True (0 if never True)
    time = condition[dim].isel({dim: first}).drop_vars(dim, errors="ignore")
    return time.where(condition.any(dim))


# %% ------------------------- ENSEMBLE METRICS --------------------------- #
def max_meanlwp(
    ds,
    tol=1e-6,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Maximum over time of the ensemble mean liquid water path (LWP), averaged over all
    times when the ensemble mean LWP is within 'tol' [kg m^-2] of its maximum, and the spread
    across ensemble members of their LWP at those times (see _ensemble_spread).
    """
    ensemble_mean = ds.lwp.mean(dim="ensemble")
    is_near_max = (ensemble_mean >= ensemble_mean.max("time") - tol).compute()
    lwp_near_max = ds.lwp.where(is_near_max, drop=True).mean("time")

    max_meanlwp = lwp_near_max.mean(
        "ensemble"
    )  # mean over ensemble of max LWP (within tolerance)
    spread = _ensemble_spread(
        lwp_near_max, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(max_meanlwp), [float(s) for s in spread]


def max_lwp(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Ensemble mean of the maximum over time of each member's liquid water path (LWP), and
    the spread of those maxima across ensemble members (see _ensemble_spread)."""
    lwp = ds.lwp.load()
    da = lwp.max("time")  # one value per member
    time_of_max = lwp.idxmax("time")
    logger.info(f"max. LWP at mean time = {float(time_of_max.mean())} s")

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def mean_lwp(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Mean over time and ensemble of liquid water path (LWP),
    and the spread of the time mean LWP across ensemble members.
    """
    da = ds.lwp.mean("time").load()
    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def max_rolling_surfprecip(
    ds, quantiles=(0.16, 0.5, 0.84), use_stddev=False, use_standard_error=False
):
    """Ensemble mean of the maximum over time of each member's (centred) rolling mean surface
    precipitation rate, and the spread of those maxima across ensemble members (see
    _ensemble_spread)."""
    rolling = ds.surfprecip_rolling.load()
    da = rolling.max("time")  # one value per member
    time_of_max = rolling.idxmax("time")
    logger.info(
        f"max. rolling surface precip. rate at mean time = {float(time_of_max.mean())} s"
    )

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def max_accumulated_surfprecip(
    ds, quantiles=(0.16, 0.5, 0.84), use_stddev=False, use_standard_error=False
):
    """Ensemble mean of the maximum over time (i.e. final) of each member's
    accumulated surface precipitation, and the spread of those maxima across
    ensemble members (see _ensemble_spread)."""
    accumulated = ds.surfprecip_cumulative.load()
    da = accumulated.max("time")  # one value per member
    time_of_max = accumulated.idxmax("time")
    logger.info(
        f"max. accumulated surface precip. at mean time = {float(time_of_max.mean())} s"
    )

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def precip_onset_time(
    ds,
    threshold=1e-4,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Ensemble mean of the time of precipitation onset of each member, i.e. the first time
    its surface precipitation rate > 'threshold' [mm hr^-1], and the spread of those times
    across ensemble members (see _ensemble_spread). Members without precipitation (onset
    NaN) are ignored."""
    da = _first_time(ds.surfprecip_rate > threshold, "time")  # one value per member
    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def t10(
    ds,
    radius=40e-6,
    fraction=0.1,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Ensemble mean of the first time when at least 'fraction' (default 10%) of the total
    liquid mass in the domain (above the surface) is in drops with radius > 'radius' [m]
    (default 40 um) in each member, and the spread of those times across ensemble members
    (see _ensemble_spread). Members where this never happens (time NaN) are ignored.

    Uses the size distribution "mass_distrib", so the times are superdroplet diagnostics
    times, "time_sds", and drops are in a bin if the bin's centre radius > 'radius'.
    Assumes all gridboxes have the same volume.
    """
    mass = ds.mass_distrib.where(ds.height_lower >= 0.0).sum("height")
    total_mass = mass.sum("radius_bin")
    large_mass = mass.where(ds.radius_bin > radius).sum("radius_bin")
    is_rain = (large_mass >= fraction * total_mass) & (total_mass > 0.0)
    da = _first_time(is_rain, "time_sds")  # one value per member
    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def mean_incloud_numconc(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Mean over time and ensemble of the in-cloud mean droplet number
    concentration (mean over gridboxes with N_d > 0, see plot_incloud_mean_numconc; times
    without cloud are ignored), and the spread of those time means across ensemble members
    (see _ensemble_spread)."""
    incloud = ds.numconc_d.where(ds.numconc_d > 0.0).mean("height")
    da = incloud.mean("time_sds").load()
    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def max_incloud_numconc(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Mean over ensembles of the maximum over time of the in-cloud mean droplet number
    concentration (mean over gridboxes with N_d > 0, see plot_incloud_mean_numconc; times
    without cloud are ignored), and the spread of those maxima across ensemble members
    (see _ensemble_spread)."""
    incloud = ds.numconc_d.where(ds.numconc_d > 0.0).mean("height").load()
    da = incloud.max("time_sds")
    time_of_max = incloud.idxmax("time_sds")
    logger.info(f"max. in-cloud mean N_d at mean time = {float(time_of_max.mean())} s")

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def max_cloudbase_dvol(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Ensemble mean of the maximum over time of each member's D_vol at cloud base,
    and the spread of those maxima across ensemble members (see _ensemble_spread)."""
    dvol = _at_cloud_base(ds.dvol, ds).load()
    da = dvol.max("time_sds")  # one value per member
    time_of_max = dvol.idxmax("time_sds")
    logger.info(f"max. cloud-base D_vol at mean time = {float(time_of_max.mean())} s")

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]


def max_cloudbase_sigma(
    ds,
    quantiles=(0.16, 0.5, 0.84),
    use_stddev=False,
    use_standard_error=False,
):
    """Ensemble mean of the maximum over time of each member's D_vol sigma at cloud base,
    and the spread of those maxima across ensemble members (see _ensemble_spread)."""
    sigma = _at_cloud_base(ds.dvol_sigma, ds).load()
    da = sigma.max("time_sds")  # one value per member
    time_of_max = sigma.idxmax("time_sds")
    logger.info(f"max. cloud-base sigma at mean time = {float(time_of_max.mean())} s")

    mean = da.mean(dim="ensemble")
    spread = _ensemble_spread(
        da, quantiles=quantiles, stddev=use_stddev, std_err=use_standard_error
    )
    return float(mean), [float(s) for s in spread]
