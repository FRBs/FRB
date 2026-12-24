""" Prior probability that the host galaxy is unseen, P(U), for PATH.

The values follow Andersen et al. 2026 (arXiv:2612.08498), Table 3,
which gives P(U) as a function of the FRB survey and the depth of the
imaging used to find host candidates.  Andersen+26 also cautions against
P(U)=0.

Andersen+26 derive P(U) from the host magnitudes of the FRBs that a survey
detects.  Here the survey is the 'telescope' of FRBs_base.csv, i.e. the
instrument that gave the precise localization.  This differs from the
discovery telescope for repeaters that were localized by another instrument
(e.g. CHIME repeaters localized by the EVN or VLA); the paper reporting that
localization is in the 'refs' of the FRB.
"""

from frb.frb import load_frb_data
from frb.surveys import survey_utils

# Used for telescopes without an entry below
PU_DEFAULT = 0.1

# P(U) for imaging limited at m_r < 22 (Pan-STARRS), 24 (Legacy Surveys)
# and 25 (deeper imaging).  Keys are the 'telescope' of FRBs_base.csv,
# i.e. the instrument that gave the precise localization.
CRAFT_ICS = {22: 0.13, 24: 0.03, 25: 0.01}
ANDERSEN26 = {
    'CHIME': {22: 0.30, 24: 0.10, 25: 0.05},
    'DSA': {22: 0.35, 24: 0.13, 25: 0.07},
    'ASKAP': CRAFT_ICS,
    # Not in Andersen+26; taken to be comparable to CRAFT ICS
    'EVN': CRAFT_ICS,
    'MeerKAT': CRAFT_ICS,
    'VLA': CRAFT_ICS,
}


def survey_depth(coord) -> int | None:
    """ m_r limit of the deepest public survey covering a coordinate

    Args:
        coord (astropy.coordinates.SkyCoord): Position of the FRB

    Returns:
        int: 24 (Legacy Surveys), 22 (Pan-STARRS) or None if neither
        covers the position.
    """
    if survey_utils.is_inside('DECaL', coord):
        return 24
    if survey_utils.is_inside('Pan-STARRS', coord):
        return 22
    return None


def imaging_depth(config:dict) -> int:
    """ m_r limit of the image that PATH runs on

    Args:
        config (dict): PATH configuration of the FRB (see frbs.py)

    Returns:
        int: 22 for a Pan-STARRS image, 24 for a DECaLS image, and 25
        for dedicated imaging (VLT, GMOS, LRIS, ...)
    """
    if config['filter'].startswith('Pan-STARRS'):
        return 22
    if config['filter'].startswith('DECaL'):
        return 24
    return 25


def get_PU(frb_name:str, config:dict) -> float:
    """ P(U) for an FRB from its survey and imaging depth

    Args:
        frb_name (str): e.g. FRB20180924B
        config (dict): PATH configuration of the FRB (see frbs.py)

    Returns:
        float: P(U) from Andersen+26 or PU_DEFAULT
    """
    frb_tbl = load_frb_data()
    telescope = frb_tbl.telescope[frb_tbl.Name == frb_name].values[0]
    return ANDERSEN26.get(telescope, {}).get(imaging_depth(config), PU_DEFAULT)
