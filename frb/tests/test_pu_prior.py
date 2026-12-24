""" Tests of the P(U) rules for PATH """
from frb.associate import pu_prior


def test_imaging_depth():
    assert pu_prior.imaging_depth(dict(filter='Pan-STARRS_r')) == 22
    assert pu_prior.imaging_depth(dict(filter='DECaL_r')) == 24
    assert pu_prior.imaging_depth(dict(filter='VLT_FORS2_I')) == 25


def test_get_PU():
    # Values from Table 3 of Andersen+26
    assert pu_prior.get_PU('FRB20180924B', dict(filter='VLT_FORS2_g')) == 0.01  # ASKAP, deeper
    assert pu_prior.get_PU('FRB20190523A', dict(filter='LRIS_R')) == 0.07  # DSA, deeper
    assert pu_prior.get_PU('FRB20181030A', dict(filter='Pan-STARRS_r')) == 0.30  # CHIME, Pan-STARRS
    # EVN, MeerKAT and VLA are treated like CRAFT ICS
    assert pu_prior.get_PU('FRB20180916B', dict(filter='Pan-STARRS_r')) == 0.13  # CHIME repeater localized by the EVN
    assert pu_prior.get_PU('FRB20210410D', dict(filter='r-SDSS')) == 0.01
    assert pu_prior.get_PU('FRB20121102A', dict(filter='GMOS_N_i')) == 0.01
