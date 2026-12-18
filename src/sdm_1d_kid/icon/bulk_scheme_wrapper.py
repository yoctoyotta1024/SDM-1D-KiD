"""
Copyright (c) 2026 MPI-M, Clara Bayley


----- SDM-1D-KiD -----
File: bulk_scheme_wrapper.py
Project: icon
Created Date: Friday 18th December 2026
Author: Clara Bayley (CB)
Additional Contributors:
-----
License: BSD 3-Clause "New" or "Revised" License
https://opensource.org/licenses/BSD-3-Clause
-----
File Description:
File is adaptation from ``microphysics_testcases`` GitHub repository, copied from:
https://github.com/yoctoyotta1024/microphysics_testcases/blob/main/libs/icon_muphys/microphysics_scheme_wrapper.py
between v0.12.2 and v0.12.3

wrapper function for an instance of MicrophysicsScheme so it can be used by generic test cases
and run scripts.
NOTE: To use the wrapper, you must first export "AES_MUPHYS_PY_DIR". Currently on Levante, do:
export AES_MUPHYS_PY_DIR=/work/k20200/k202174/icon-mpim/ragnarok/build_py/src/aes_microphysics/
"""

import os
import sys

import numpy as np

from sdm_1d_kid.pympdata_driver.thermo.thermodynamics import Thermodynamics

sys.path.append(os.environ["AES_MUPHYS_PY_DIR"])
import aes_muphys_py


class MicrophysicsSchemeWrapper:
    """A class wrapping around C++ bindings to ICON AES one-moment MicrophysicsScheme
    (wrapper for compatibility purposes).

    This class wraps around the ICON AES microphysics to provide compatibility
    with the Python run scripts and tests in this project. It initializes ICON AES microphysics
    object and provides wrappers around methods to initialize, finalize, and run the microphysics.

    Args:
        nvec (int):
          Number of horizontal points.
        ke (int):
          Number of grid points in vertical direction.
        ivstart (int):
          Start index for horizontal direction.
        dz (np.ndarray):
          Layer thickness of full levels (m).
        qnc (float):
          Cloud number concentration.
        lrain (bool):
          Switch to enable precipitation
        run_microphys (bool):
          If False, only the (first) saturation adjustment is called, not the graupel scheme
          (i.e. microphysics) nor the second saturation adjustment.

    Attributes:
        nvec (int):
          Number of horizontal points.
        ke (int):
          Number of grid points in vertical direction.
        ivstart (int):
          Start index for horizontal direction.
        dz (np.ndarray):
          Layer thickness of full levels (m).
        qnc (float):
          Cloud number concentration.
        microphys (MicrophysicsScheme):
          instance of Python MicrophysicsScheme.

    """

    def __init__(self, nvec, ke, ivstart, dz, qnc, lrain, run_microphys):
        """Initialize the MicrophysicsSchemeWrapper object.

        Args:
          nvec (int):
            Number of horizontal points.
          ke (int):
            Number of grid points in vertical direction.
          ivstart (int):
            Start index for horizontal direction.
          dz (np.ndarray):
            Layer thickness of full levels (m).
          qnc (float):
            Cloud number concentration.
          lrain (bool):
            Switch to enable precipitation
          run_microphys (bool):
            If False, only the (first) saturation adjustment is called, not the graupel scheme
            (i.e. microphysics) nor the second saturation adjustment.

        """
        self.nvec = nvec
        self.ke = ke
        self.ivstart = ivstart
        # flip to ICON order (0th index is top of column) like other variables in run()
        self.dz = np.copy(np.flip(dz))
        self.qnc = np.float64(qnc)
        self.microphys = aes_muphys_py

        self.name = "Wrapper around " + "ICON AES microphysics"  # self.microphys.name
        self.lrain = lrain
        self.run_microphys = run_microphys

        # extra output of the microphysics written by the KiD driver at every output time
        # (vertical profiles are in KiD order, i.e. 0th index is bottom of column)
        self.diagnostics_metadata = {
            "prr_gsp": {
                "units": "kg m-2 s-1",
                "long_name": "surface rain rate (grid-scale)",
                "is_profile": False,
            },
            "pre_gsp": {
                "units": "W m-2",
                "long_name": "energy flux of precipitation through the surface",
                "is_profile": False,
            },
            "pflx": {
                "units": "kg m-2 s-1",
                "long_name": "total precipitation flux through lower boundary of gridbox",
                "is_profile": True,
            },
        }
        for qname, qlabel in (("qcond", "liquid water"), ("qvap", "water vapour")):
            for name, process in (
                ("satadj1", "first saturation adjustment"),
                ("satadj2", "second saturation adjustment"),
                ("net", "whole microphysics timestep"),
            ):
                self.diagnostics_metadata[f"d{qname}_{name}"] = {
                    "units": "kg/kg",
                    "long_name": f"change in {qlabel} mass mixing ratio from {process}",
                    "is_profile": True,
                }
        self.diagnostics = self._zero_diagnostics()

    def _zero_diagnostics(self):
        """Returns diagnostics (see ``diagnostics_metadata``) with all values equal to zero."""
        return {
            name: np.zeros(self.ke) if meta["is_profile"] else np.float64(0.0)
            for name, meta in self.diagnostics_metadata.items()
        }

    def initialize(self) -> int:
        """Initialise the microphysics scheme.

        This method calls the microphysics initialisation

        Returns:
            int: 0 upon successful initialisation
        """
        self.microphys.initialize()

        return 0

    def finalize(self) -> int:
        """Finalise the microphysics scheme.

        This method calls the microphysics finalisation.

        Returns:
            int: 0 upon successful finalisation.
        """

        self.microphys.finalize()

        return 0

    def run(self, timestep: float, thermo: Thermodynamics) -> Thermodynamics:
        """Run the microphysics computations.

        This method is a wrapper of the MicrophysicsScheme object's run function to call the
        microphysics computations in a way that's compatible with the test and scripts in this project.

        _NOTE!_ flip(...) (and copy) operations performed because ICON 'z' dimension is upside-down
        (0th index is top of atmosphere). Operation only works for 1-D or 0-D tests.

        _NOTE!_ ICON uses specific contents (kg per kg of moist air) whereas thermo has mass
        mixing ratios (kg per kg of dry air), so they are converted using the moist air density,
        rho, passed to ICON (the mass of each species per unit volume, rho * q = rhod * r, is
        unchanged by the conversion).

        Diagnostics of the microphysics (see ``diagnostics_metadata``) are stored in
        ``self.diagnostics``, e.g. so that the KiD driver can output them.

        Args:
            timestep (float):
              Time-step for integration of microphysics (s)
            thermo (Thermodynamics):
              Thermodynamic properties.

        Returns:
            Thermodynamics: Updated thermodynamic properties after microphysics computations.

        """

        dt = np.float64(timestep)
        t = np.copy(np.flip(thermo.temp))
        rhod = np.copy(np.flip(thermo.rhod))
        rho = np.copy(np.flip(thermo.moist_air_density()))
        p = np.copy(np.flip(thermo.press))

        def specific_content(r):
            """mass mixing ratio (kg/kg dry air) -> specific content (kg/kg moist air)"""
            return r * rhod / rho

        def massmix_ratio(q):
            """specific content (kg/kg moist air) -> mass mixing ratio (kg/kg dry air)"""
            return q * rho / rhod

        # mass mixing ratios (kg/kg dry air) -> specific contents (kg/kg moist air)
        qv, qc, qi, qr, qs, qg = [
            specific_content(np.flip(x)) for x in thermo.unpack_massmix_ratios()
        ]

        out_qv_massmix_init, out_qc_massmix_init = massmix_ratio(qv), massmix_ratio(qc)

        prr_gsp = np.zeros(self.nvec, dtype=np.float64)
        pri_gsp = np.zeros(self.nvec, dtype=np.float64)
        prs_gsp = np.zeros(self.nvec, dtype=np.float64)
        prg_gsp = np.zeros(self.nvec, dtype=np.float64)
        pre_gsp = np.zeros(self.nvec, dtype=np.float64)
        pflx = np.zeros((self.nvec, self.ke), np.float64)

        # call saturation adjustment
        total_ice = qg + qs + qi  # temporary variable
        aes_muphys_py.saturation_adjustment(
            ncells=self.nvec,
            nlev=self.ke,
            ta=t,
            qv=qv,
            qc=qc,
            qr=qr,
            total_ice=total_ice,
            rho=rho,
        )
        out_qv_massmix_satadj1, out_qc_massmix_satadj1 = (
            massmix_ratio(qv),
            massmix_ratio(qc),
        )
        out_qv_massmix_graupel, out_qc_massmix_graupel = (
            out_qv_massmix_satadj1,
            out_qc_massmix_satadj1,
        )  # unchanged if not run_microphys

        if self.run_microphys:
            # call ICON AES microphysics
            self.microphys.run(
                ncells=self.nvec,
                nlev=self.ke,
                dt=dt,
                dz=self.dz,
                t=t,
                rho=rho,
                p=p,
                qv=qv,
                qc=qc,
                qi=qi,
                qr=qr,
                qs=qs,
                qg=qg,
                qnc=self.qnc,
                prr_gsp=prr_gsp,
                pri_gsp=pri_gsp,
                prs_gsp=prs_gsp,
                prg_gsp=prg_gsp,
                pre_gsp=pre_gsp,
                pflx=pflx,
                lrain=self.lrain,
            )
            out_qv_massmix_graupel, out_qc_massmix_graupel = (
                massmix_ratio(qv),
                massmix_ratio(qc),
            )

            # call saturation adjustment
            total_ice = qg + qs + qi  # temporary variable
            aes_muphys_py.saturation_adjustment(
                ncells=self.nvec,
                nlev=self.ke,
                ta=t,
                qv=qv,
                qc=qc,
                qr=qr,
                total_ice=total_ice,
                rho=rho,
            )

        out_qv_massmix_final, out_qc_massmix_final = (
            massmix_ratio(qv),
            massmix_ratio(qc),
        )

        ### diagnostics in KiD order (0th index is bottom of column) for 1-D column
        self.diagnostics = {
            "prr_gsp": np.float64(prr_gsp[0]),
            "pre_gsp": np.float64(pre_gsp[0]),
            "pflx": np.flip(pflx[0]),
            "dqcond_satadj1": np.flip(out_qc_massmix_satadj1 - out_qc_massmix_init),
            "dqvap_satadj1": np.flip(out_qv_massmix_satadj1 - out_qv_massmix_init),
            "dqcond_satadj2": np.flip(out_qc_massmix_final - out_qc_massmix_graupel),
            "dqvap_satadj2": np.flip(out_qv_massmix_final - out_qv_massmix_graupel),
            "dqcond_net": np.flip(out_qc_massmix_final - out_qc_massmix_init),
            "dqvap_net": np.flip(out_qv_massmix_final - out_qv_massmix_init),
        }

        thermo.temp[:] = np.flip(t)
        thermo.press[:] = np.flip(p)
        # specific contents (kg/kg moist air) -> mass mixing ratios (kg/kg dry air)
        massmix_ratios = [np.flip(massmix_ratio(x)) for x in [qv, qc, qi, qr, qs, qg]]
        thermo.copy_massmix_ratios(*massmix_ratios)

        return thermo
