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
