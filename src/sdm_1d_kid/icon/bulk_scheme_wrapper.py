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
        # mass mixing ratios (kg/kg dry air) -> specific contents (kg/kg moist air)
        qv, qc, qi, qr, qs, qg = [
            np.flip(x) * rhod / rho for x in thermo.unpack_massmix_ratios()
        ]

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

        thermo.temp[:] = np.flip(t)
        thermo.press[:] = np.flip(p)
        # specific contents (kg/kg moist air) -> mass mixing ratios (kg/kg dry air)
        massmix_ratios = [np.flip(x * rho / rhod) for x in [qv, qc, qi, qr, qs, qg]]
        thermo.copy_massmix_ratios(*massmix_ratios)

        return thermo
