"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: postprocess.py
Project: icon
Created Date: Friday 18th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
Post-process ensemble of (one or more) runs of 1-D kid test case with the ICON 1-moment
bulk scheme into single dataset. The steps, variable names and units follow
``sdm_1d_kid.cleo.postprocess`` so that both datasets can be compared with the same
diagnostics.
"""

# %% ---------------------------- GLOBAL IMPORTS ----------------------------- #
import logging

logger = logging.getLogger(__name__)


# %% ------------------------- FUNCTION DEFINITIONS -------------------------- #
def parse_arguments():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "config_filename", type=Path, help="Path to .yaml config file of (any) one run"
    )
    parser.add_argument(
        "run_datasets", nargs="+", type=Path, help="Paths to .zarr datasets"
    )
    parser.add_argument(
        "--postprocpath",
        type=Path,
        default=None,
        help="Path to directory to write post-processed ensemble Zarr dataset in",
    )
    return parser.parse_args()


def load_config(config_filename):
    """Returns the configuration of a run from its .yaml config file."""
    import yaml

    with open(config_filename) as config_file:
        return yaml.safe_load(config_file)


# %% ------------------------ OPEN ENSEMBLE OF RUNS -------------------------- #
def open_ensemble(run_datasets):
    """Open ICON datasets of each ensemble member as one dataset with an "ensemble"
    dimension.

    All members must have identical output times (join="exact" raises an error otherwise).

    Args:
        run_datasets (list[str]): Paths to the "*.zarr" dataset of each ensemble member.

    Returns:
        xarray.Dataset with dimensions (ensemble, zfull, time) and coordinate "zhalf".
    """
    from pathlib import Path

    import xarray as xr

    ds = xr.open_mfdataset(
        run_datasets,
        engine="zarr",
        combine="nested",
        concat_dim="ensemble",
        consolidated=False,
        data_vars="all",
        coords="minimal",
        compat="override",
        join="exact",
    )

    members = [Path(d).stem for d in run_datasets]
    return ds.assign_coords(
        ensemble=("ensemble", members, {"long_name": "ensemble member (run name)"})
    ).assign(
        sources=(
            "ensemble",
            run_datasets,
            {"long_name": "path to dataset of each ensemble member"},
        )
    )


# %% ------------------------- POST-PROCESSING STEPS ------------------------- #
def add_height(ds):
    """Replace "zfull" with height of gridbox centres and add gridbox bounds (from "zhalf").

    The coordinates are named as in the post-processed Cleo dataset. Unlike Cleo, ICON's bulk
    scheme has no gridbox volume (it is not needed for any of its diagnostics).

    Args:
        ds (xarray.Dataset): Dataset with "zfull" dimension and "zhalf" coordinate [m].
    """
    zhalf = ds.zhalf.values
    assert len(zhalf) == ds.sizes["zfull"] + 1, "gridbox bounds do not match heights"

    ds = ds.rename({"zfull": "height"}).drop_vars("zhalf")
    return ds.assign_coords(
        height=ds.height.assign_attrs(units="m", long_name="height of gridbox centre"),
        height_lower=(
            "height",
            zhalf[:-1],
            {"units": "m", "long_name": "height of gridbox lower boundary"},
        ),
        height_upper=(
            "height",
            zhalf[1:],
            {"units": "m", "long_name": "height of gridbox upper boundary"},
        ),
    )


def drop_ice(ds):
    """Drop the mass mixing ratios of ice-phase hydrometeors (cloud ice, snow and graupel).

    The 1-D KiD test case here is warm, so these are always zero and are not in Cleo's
    output.

    Args:
        ds (xarray.Dataset): Dataset with (some of) "qice", "qsnow" and "qgrau".
    """
    return ds.drop_vars(["qice", "qsnow", "qgrau"], errors="ignore")


def rename_to_cleo(ds):
    """Rename ICON's cloud water (in the KiD driver called "qcond") to "qcloud", as for the
    cloud water in the post-processed Cleo dataset (in Cleo, "qcond" is all liquid water).

    The changes in cloud water from the saturation adjustments and the whole microphysics
    timestep are renamed accordingly, e.g. "dqcond_satadj1" -> "dqcloud_satadj1".
    """
    names = {"qcond": "qcloud"}
    for name in ("satadj1", "satadj2", "net"):
        names[f"dqcond_{name}"] = f"dqcloud_{name}"
    return ds.rename({k: v for k, v in names.items() if k in ds})


def convert_units(ds):
    """Convert pressure and mass mixing ratios (and their changes) to the units of Cleo's
    output.

    Pressure [Pa] -> [hPa] and mass mixing ratios [kg/kg] -> [g/kg]; all other attributes
    are kept. Also writes the units of the dry air density in the same style as Cleo's
    post-processed variables ("kg m-3" -> "kg m^-3").

    Args:
        ds (xarray.Dataset): Dataset with "press" [Pa], "rhod" [kg m-3] and mass mixing
          ratios ("qvap", "qcloud", ...) and their changes ("dqvap_satadj1", ...) [kg/kg].
    """
    converted = {
        "press": (ds.press / 100).assign_attrs({**ds.press.attrs, "units": "hPa"})
    }
    names = ["qvap", "qcloud", "qice", "qrain", "qsnow", "qgrau"]
    for qname in ("qvap", "qcloud"):
        names += [f"d{qname}_{name}" for name in ("satadj1", "satadj2", "net")]
    for name in names:
        if name in ds:
            converted[name] = (ds[name] * 1000).assign_attrs(
                {**ds[name].attrs, "units": "g/kg"}
            )
    converted["rhod"] = ds.rhod.assign_attrs(
        units="kg m^-3", long_name="dry air density (prescribed by KiD driver)"
    )
    return ds.assign(converted)


def add_liquid_water(ds, qnc):
    """Add liquid water mass mixing ratio, droplet number concentration, liquid water
    content and liquid water path.

    The liquid water mass mixing ratio, "qliq" = qcloud + qrain, is named as the total
    liquid water of the superdroplets in the post-processed Cleo and PySDM datasets.

    ICON's bulk scheme assumes a constant cloud droplet number concentration, qnc, so the
    droplet number concentration "numconc" is qnc where there is cloud water (and zero
    elsewhere); it excludes raindrops.

    The mass mixing ratios are per unit mass of dry air (as in the KiD driver), so
    LWC = rhod * qliq. LWP is the finite-volume sum of LWC * dz over gridboxes above the
    surface (z >= 0), as for Cleo.

    Args:
        ds (xarray.Dataset): Dataset with "rhod" [kg m^-3], "qcloud" and "qrain" [g/kg] and
          gridbox bounds (see add_height).
        qnc (float): ICON's (constant) cloud droplet number concentration [m^-3].
    """
    qliq = (ds.qcloud + ds.qrain).assign_attrs(
        units="g/kg",
        long_name="liquid water mass mixing ratio",
        description="(cloud and rain water)",
    )
    numconc = ((ds.qcloud > 0.0) * (qnc / 1e6)).assign_attrs(
        units="cm^-3",
        long_name="droplet number concentration",
        description="(ICON's constant cloud droplet number concentration, qnc, "
        "where there is cloud water; excludes raindrops)",
    )
    lwc = (ds.rhod * qliq).assign_attrs(
        units="g m^-3",
        long_name="liquid water content",
        description="(cloud and rain water)",
    )  # [kg m^-3] * [g/kg] = [g m^-3]
    dz = ds.height_upper - ds.height_lower
    lwp = ((lwc * dz).where(ds.height_lower >= 0.0).sum("height") / 1000).assign_attrs(
        units="kg m^-2",
        long_name="liquid water path (above surface)",
        description="(cloud and rain water)",
    )

    return ds.assign(qliq=qliq, numconc=numconc, lwc=lwc, lwp=lwp)


def add_surface_precipitation(ds, timestep, rolling_window=None):
    """Convert ICON's precipitation fluxes to the precipitation variables of Cleo's
    post-processed dataset and add surface precipitation accumulation and (optionally)
    rolling mean rate.

    ICON's surface rain rate, "prr_gsp" [kg m^-2 s^-1], at each output time is the rate
    over the preceding timestep. It becomes "surfprecip_rate" [mm hr^-1] (1 kg m^-2 of
    water is 1 mm). ICON's total precipitation flux through the lower boundary of each
    gridbox, "pflx" [kg m^-2 s^-1], becomes "precip", the depth of water falling through
    each gridbox's lower boundary per output interval [mm], as for Cleo. The energy flux of
    precipitation through the surface, "pre_gsp" [W m^-2], becomes "surfprecip_eflux".

    Args:
        ds (xarray.Dataset): Dataset with "prr_gsp", "pflx" and "pre_gsp".
        timestep (float): Time between outputs (== microphysics timestep) [s].
        rolling_window (int, optional): Width of centred rolling mean window [number of output
          steps]. No rolling mean if None. Note: values within half a window of the
          start/end of the run are NaN.
    """
    import numpy as np

    if "prr_gsp" not in ds:
        logger.warning("no 'prr_gsp' in dataset, skipping surface precipitation")
        return ds

    assert np.allclose(np.diff(ds.time.values), timestep), (
        "expected ICON output at every timestep"
    )

    rate = (
        ds.prr_gsp * 3600
    ).assign_attrs(  # assumes 1 kg m⁻² of liquid water is 1 mm deep layer
        units="mm hr^-1", long_name="surface precipitation rate"
    )
    cumulative = (
        (rate * timestep / 3600)
        .cumsum("time")
        .assign_attrs(units="mm", long_name="accumulated surface precipitation")
    )
    precip = (ds.pflx * timestep).assign_attrs(
        units="mm",  # assumes 1 kg m⁻² of liquid water is 1 mm deep layer (ρ_w = 1000 kg m⁻³)
        long_name="depth of water falling through gridbox lower boundary per output interval",
    )
    eflux = ds.pre_gsp.assign_attrs(
        units="W m^-2",
        long_name="energy flux of precipitation through the surface",
    )
    ds = ds.drop_vars(["prr_gsp", "pflx", "pre_gsp"]).assign(
        surfprecip_rate=rate,
        surfprecip_cumulative=cumulative,
        precip=precip,
        surfprecip_eflux=eflux,
    )

    if rolling_window is not None:
        rolling = rate.rolling(time=rolling_window, center=True).mean()
        ds = ds.assign(
            surfprecip_rolling=rolling.assign_attrs(
                units="mm hr^-1",
                long_name="centred rolling mean of surface precipitation rate",
                rolling_window_nsteps=rolling_window,
            )
        )

    return ds


def add_var_metadata(ds):
    """Add a "long_name" attribute (and a "description" for some variables) to the
    ICON-specific variables. Variables that are not in the dataset are skipped."""
    attrs = {
        "qcloud": {"long_name": "cloud water mass mixing ratio"},
        "qrain": {"long_name": "rain water mass mixing ratio"},
    }
    for qname, qlabel in (("qcloud", "cloud water"), ("qvap", "water vapour")):
        for name, process in (
            ("satadj1", "first saturation adjustment"),
            ("satadj2", "second saturation adjustment"),
            ("net", "whole microphysics timestep"),
        ):
            attrs[f"d{qname}_{name}"] = {
                "long_name": f"change in {qlabel} mass mixing ratio from {process}",
                "description": "change over the timestep preceding each output time",
            }
    return ds.assign(
        {
            name: ds[name].assign_attrs({**ds[name].attrs, **var_attrs})
            for name, var_attrs in attrs.items()
            if name in ds
        }
    )


def add_config_metadata(ds, config_filename):
    """Copy the contents of the ICON .yaml config file into the dataset's global
    attributes, one attribute per (nested) key, e.g. "config.run_ensemble.run_name"."""
    config = load_config(config_filename)

    def flatten(d, prefix):
        attrs = {}
        for key, value in d.items():
            name = f"{prefix}.{key}"
            if isinstance(value, dict):
                attrs.update(flatten(value, name))
            else:
                attrs[name] = value
        return attrs

    return ds.assign_attrs(
        **flatten(config, "config"),
        config_filename=str(config_filename),
    )


# %% ----------------------- CREATE ENSEMBLE DATASET ------------------------- #
def create_ensemble_dataset(run_datasets, timestep, qnc, precip_rolling_window=None):
    """Combine ICON output of an ensemble of (one or more) runs into one post-processed
    dataset.

    Args:
        run_datasets (list): Paths to the ".zarr" dataset of each ensemble member.
        timestep (float): Time between outputs (== microphysics timestep) [s].
        qnc (float): ICON's (constant) cloud droplet number concentration [m^-3].
        precip_rolling_window (int, optional): Width of rolling mean of surface
          precipitation rate [number of output steps]; no rolling mean if None.

    Returns:
        xarray.Dataset with dimensions (ensemble, height, time).
    """
    import sdm_1d_kid.common as cmn

    if not run_datasets:
        raise ValueError("Cannot postprocess ICON runs: no run datasets given")
    run_datasets = sorted(str(d) for d in run_datasets)

    return (
        open_ensemble(run_datasets)
        .pipe(add_height)
        .pipe(drop_ice)
        .pipe(rename_to_cleo)
        .pipe(convert_units)
        .pipe(add_liquid_water, qnc)
        .pipe(add_surface_precipitation, timestep, precip_rolling_window)
        .pipe(add_var_metadata)
        .pipe(cmn.add_thermodynamics)
        .pipe(cmn.order_dimensions)
        .pipe(cmn.metadata_corrections)
    )


# %% -------------------------------- MAIN ----------------------------------- #
def main(
    config_filename,
    run_datasets,
    postprocpath=None,
):
    """Post-process an ensemble of ICON runs and (optionally) write it to
    'postprocpath/<ensemble_name>.zarr'.

    Args:
        config_filename (pathlib.Path): Path to .yaml config file of (any) one run, stored
          as metadata.
        run_datasets (list): Paths to the ".zarr" dataset of each ensemble member.
        postprocpath (pathlib.Path, optional): Directory to write the dataset in.
    """
    from sdm_1d_kid import common as cmn

    ### --- input parameters --- ###
    precip_rolling_window = 100  # [number of output steps]

    config = load_config(config_filename)
    ensemble_name = config["run_ensemble"]["ensemble_name"]
    ds = create_ensemble_dataset(
        run_datasets,
        float(config["kid_config"]["timestep"]),
        float(config["microphysics"]["qnc"]),
        precip_rolling_window=precip_rolling_window,
    ).pipe(add_config_metadata, config_filename)

    is_rhod_equal = cmn.check_dry_density(ds, logger, rtol=1e-4)
    if is_rhod_equal:
        ds = ds.drop_vars(["rhod"], errors="ignore")

    if postprocpath is not None:
        if not postprocpath.is_dir():
            raise ValueError(
                f"Cannot write post-processed dataset for ICON: parent directory doesn't exist, {postprocpath}"
            )
        filename = postprocpath / f"{ensemble_name}.zarr"
        ds.to_zarr(filename, mode="w", zarr_format=2)
        logger.info(f"post-processed ensemble dataset written to: {filename}")

    return ds


# %% --------------------------- RUN PROGRAM --------------------------------- #
if __name__ == "__main__":
    args = parse_arguments()
    main(
        args.config_filename,
        args.run_datasets,
        postprocpath=args.postprocpath,
    )
