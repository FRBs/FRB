"""Define allowed quantities for FRB galaxies.

Uncertainty is valid for any quantity with ``_err`` add-on (e.g. ``W1_err``).
Also supports ``_loerr`` and ``_uperr`` suffixes.
"""

allowed_errors = ['_err', '_loerr', '_uperr']

##############################################################
# Redshift
valid_z = [
    'z',       # Preferred redshift, may derived from one of several ways
    'z_phot',  # Photometric redshift
    'z_spec',  # Spectroscopic redshift
    'z_FRB',   # FRB redshift
    'z_type',  # spec, phot or eff (effective redshift from the distance; very nearby host)
    'z_ref',   # Reference for z
]

##############################################################
# Error Ellipse
valid_e = [
    'a',       # Major axis
    'b',       # Minor axis
    'theta',   # Rotation of the major axis E from N (deg)
    'cl',      # Confidence level of the ellipse
    ]

##############################################################
# Photometry

# Upper limits are specified by setting the error to 999.0 in the host
# photometry tables.  The catalogs from frb.surveys instead flag them with an
# error of -99. (the magnitude is kept).  Both are understood by
# frb.surveys.catalog_utils.convert_mags_to_flux.
# No measurement is specified by -999.0 in the host photometry tables.
# The catalogs from frb.surveys instead mask bad or missing magnitudes
# with -99.
# No real magnitude is anywhere near these, so a magnitude at or below
# PHOTOM_MISSING_MAX is treated as no measurement.
PHOTOM_MISSING_MAX = -90.

# Filters
valid_filters = []

# SDSS
SDSS_bands = ['u', 'g', 'r', 'i', 'z']
for band in SDSS_bands:
    valid_filters.append('SDSS_{:s}'.format(band))

# WASP
WASP_bands = ['g', 'r', 'i', 'z']
for band in WASP_bands:
    valid_filters.append('WASP_{:s}'.format(band))
    
#PanSTARRS
PanSTARRS_bands = ['g','r','i','z','y']
for band in PanSTARRS_bands:
    valid_filters.append('Pan-STARRS_{:s}'.format(band))

# HSC
HSC_bands = ['g', 'r', 'i', 'z', 'Y']
for band in HSC_bands:
    valid_filters.append('HSC_{:s}'.format(band))

# VLT
VLT_FORS_bands = ['u', 'g', 'R', 'I','z']
for band in VLT_FORS_bands:
# FORS2
    valid_filters.append('VLT_FORS2_{:s}'.format(band))
# HAWK-I
VLT_HAWKI_bands = ['J', 'H', 'Ks']
for band in VLT_HAWKI_bands:
    valid_filters.append('VLT_HAWKI_{:s}'.format(band))

# GMOS
#south
GMOS_bands = ['u', 'g', 'r', 'i', 'z']
for band in GMOS_bands:
    valid_filters.append('GMOS_S_{:s}'.format(band))
#north
for band in GMOS_bands:
    valid_filters.append('GMOS_N_{:s}'.format(band))

#GTC OSIRIS
GTC_OSIRIS_bands = ['r']
for band in GTC_OSIRIS_bands:
    valid_filters.append('GTC_OSIRIS_{:s}'.format(band))

#NOT
NOT_bands = ['u', 'g','r','i','z']
for band in NOT_bands:
    valid_filters.append('NOT_{:s}'.format(band))

#NIRI
NIRI_bands = ['J']
for band in NIRI_bands:
    valid_filters.append('NIRI_{:s}'.format(band))

#Subaru
Subaru_bands = ['J']
for band in Subaru_bands:
    valid_filters.append('Subaru_MOIRCS_{:s}'.format(band))

#LRIS
LRISb_bands = ['U', 'G', 'V', 'B']
for band in LRISb_bands:
    valid_filters.append('LRISb_{:s}'.format(band))

LRISr_bands = ['V', 'R', 'I']
for band in LRISr_bands:
    valid_filters.append('LRISr_{:s}'.format(band))

#DEIMOS
DEIMOS_bands = ['r']
for band in DEIMOS_bands:
    valid_filters.append('DEIMOS_{:s}'.format(band))

# VISTA (VIRCAM)
VISTA_bands = ['Y','J','H','Ks']
for band in VISTA_bands:
    valid_filters.append('VISTA_{:s}'.format(band))

#MMT
MMIRS_bands = ['J','H','K']
for band in MMIRS_bands:
    valid_filters.append('MMIRS_{:s}'.format(band))

#2MASS
MASS_bands = ['j','h','k']
for band in MASS_bands:
    valid_filters.append('2MASS_{:s}'.format(band))
    valid_filters.append('WIRC_{:s}'.format(band))

#6dF
sixdF_bands = ['Bj', 'Rf', 'H', 'J', 'K']
for band in sixdF_bands:
    valid_filters.append('6dF_{:s}'.format(band))

# HST instruments
# WFC3
WFC3_bands = ['F300X', 'F110W', 'F160W', 'F763M']
for band in WFC3_bands:
    valid_filters.append('WFC3_{:s}'.format(band))

# WISE
WISE_bands = ['W1', 'W2', 'W3', 'W4']
for band in WISE_bands:
    valid_filters.append('WISE_{:s}'.format(band))

# Spitzer
Spitzer_bands = ['3.6', '4.5']
for band in Spitzer_bands:
    valid_filters.append('Spitzer_{:s}'.format(band))

# GALEX
GALEX_bands = ['FUV', 'NUV']
for band in GALEX_bands:
    valid_filters.append('GALEX_{:s}'.format(band))

# DECam-based surveys

# Generic
DECam_bands = ['u','g', 'r', 'i', 'z']
for band in DECam_bands:
    valid_filters.append("DECam_{:s}".format(band))

# NSC
NSC_bands = ['u','g', 'r', 'i', 'z', 'Y', 'VR']
for band in NSC_bands:
    valid_filters.append('NSC_{:s}'.format(band))

# DES
DES_bands = ['g', 'r', 'i', 'z', 'Y']
for band in DES_bands:
    valid_filters.append('DES_{:s}'.format(band))

# DELVE
DELVE_bands = ['g', 'r', 'i', 'z']
for band in DELVE_bands:
    valid_filters.append('DELVE_{:s}'.format(band))

# DECaLS / DESI Legacy Imaging Surveys (i: DR10 south and DR11, DECam)
DECaL_bands = ['g', 'r', 'i', 'z']
for band in DECaL_bands:
    valid_filters.append('DECaL_{:s}'.format(band))

# Euclid
Euclid_bands = ['VIS', 'J', 'H', 'Y']
for band in Euclid_bands:
    valid_filters.append('Euclid_{:s}'.format(band))

# SOAR Goodman
SOAR_bands = ['U','g','r','i','z','bessell_B','bessell_V','bessell_R',
            'cousins_R','stromgren_v','stromgren_b','stromgren_y']
for band in SOAR_bands:
    valid_filters.append("SOAR_{:s}".format(band))

# Gemini-S FLAMINGOS-2
F2_bands = ['Y', 'J', 'H', 'Ks']
for band in F2_bands:
    valid_filters.append('F2_{:s}'.format(band))

# JWST imaging: NIRCam + MIRI (filter names do not overlap). NIRISS is left out: it
# reuses NIRCam names. Curves: data/analysis/CIGALE/JWST_<band>.dat; CIGALE names in
# galaxies/cigale.py (jwst.nircam.* / jwst.miri.*)
JWST_bands = [
    # NIRCam short wavelength
    'F070W', 'F090W', 'F115W', 'F140M', 'F150W', 'F150W2', 'F162M', 'F164N',
    'F182M', 'F187N', 'F200W', 'F210M', 'F212N',
    # NIRCam long wavelength
    'F250M', 'F277W', 'F300M', 'F322W2', 'F323N', 'F335M', 'F356W', 'F360M',
    'F405N', 'F410M', 'F430M', 'F444W', 'F460M', 'F466N', 'F470N', 'F480M',
    # MIRI
    'F560W', 'F770W', 'F1000W', 'F1130W', 'F1280W', 'F1500W', 'F1800W', 'F2100W', 'F2550W']
for band in JWST_bands:
    valid_filters.append('JWST_{:s}'.format(band))


# For upper limits, the flux is 3sigma and the error is set to -99.0
valid_flux = [entry+'_flux' for entry in valid_filters]
valid_ref = [entry+'_ref' for entry in valid_filters]

valid_photom = valid_filters + ['EBV']  # Galactic

##############################################################
# Line measurements -- Use ppxf naming only!
#   Corrected for Galactic extinction, but not for internal dust extinction
#   Errors:
#     _err = 999.0  -- the flux is an upper limit (3 sigma).  build_hosts
#       computes no AV_nebular from it, and an SFR_nebular from it is a limit too
#     _err = -999.0 -- no error.  The flux is used as a detection
#   In a <paper>_nebular.csv table, a blank flux (or -999) is not measured and
#   is skipped; a flux with a blank error gets -999.0

valid_neb_lines = [  
    'Halpha',  # Halpha flux erg/s/cm^2; pPXF
    'Hbeta',  # Hbeta flux erg/s/cm^2; pPXF
    'Hgamma',  # Hgamma flux erg/s/cm^2; pPXF
    '[NII] 6548',  # [NII] 6584 flux erg/s/cm^2; 
    '[NII] 6584',  # [NII] 6584 flux erg/s/cm^2; pPXF
    '[OII] 3726',  # [OII] flux erg/s/cm^2; pPXF
    '[OII] 3729',  # [OII] flux erg/s/cm^2; pPXF
    '[OII] total',  # [OII] 3726 + 3729 flux erg/s/cm^2, for papers that give only the sum
    '[OIII] 4959',  # [OII] 4959 flux erg/s/cm^2; 
    '[OIII] 5007',  # [OII] 5007 flux erg/s/cm^2; pPXF
    '[SII] 6716',  # [SII] 6716 flux erg/s/cm^2; pPXF
    '[SII] 6731',  # [SII] 6731 flux erg/s/cm^2; pPXF
]
valid_neb_ref = [entry+'_ref' for entry in valid_neb_lines]

##############################################################
# Morphology

valid_morphology = [
    'reff_ang',   # Effective radius in arcsec; Galfit
    'reff_kpc',   # Effective radius in kpc; Galfit
    'reff_ref',   # Paper of the Galfit fit (reff, n, b/a); absent if the fit is ours
    'n',          # Sersic index; Galfit
    'PA',         # Position angle (deg); Galfit
    'b/a',        # Ellipticity; Galfit
    'ra',         # RA centroid inferred from Galfit
    'dec',        # DEC centroid inferred from Galfit
    'n',          # Sersic index from Galfit
    'q',          # galight??
    'amp',        # galight??
    'phi_G',      # galight??
]

##############################################################
# Offsets
valid_offsets = [
    'ang_best',   # Angular offset in arcsec from localization centroid to galaxy
    'ang_avg',    # Angular offset in arcsec averaging over localization
    'physical',   # Physical offset in kpc;  Uses ang_best
    ]


##############################################################
# Positional  (Astrometric and Source) Errors
valid_positional_error = [
    'ra_astrometric',   # error for astrometric tie in RA; arcsec
    'dec_astrometric',  # error for astrometric tie in Dec; arcsec
    'ra_source',        # RA error for source position (e.g. from source extractor); arcsec
    'dec_source',       # Dec error for source position; arcsec
]

##############################################################
# P_Ox
valid_path = [
    'P_Ox',   # Posterior for PATH
    'P_Ox_ref',   # Reference for P_Ox
]

##############################################################
# Derived quantities
#   Errors follow the host-table photometry convention above:
#     _err = 999.0  -- the value is an upper limit.  For SFR_nebular this is
#       also set by build_hosts when the line that it uses is an upper limit
#     _err = -999.0 -- no error/measurement
#     _err = -998.0 -- the value is a lower limit.  For SFR_nebular this is
#       set by build_hosts when the host's Spec_scaled flag (public_hosts.csv)
#       is False, i.e. the spectrum was not scaled to the integrated photometry
#       (slit/fibre losses).  A literature table may also carry -998.

valid_derived_photom = [
    'z_SED',           # Redshift; Prospector-derived
    'Mtotal',          # Total mass; linear in Msun; Prospector
    'Mstar',           # Stellar mass; linear in Msun. The method is set by Mstar_ref:
                      #   Prospector -- Gordon2023, Bhardwaj2021b, Michilli2023, Ibik2024,
                      #     Moroianu2026, Ravi2023b, Bhardwaj2025, Eftekhari2025, Caleb2026,
                      #     Sharma2024, Gordon2025, Gordon2024, Muller2026, Dong2026
                      #   ProSpect (not Prospector) -- LeeWaddell2023
                      #   pPXF -- Rajwade2022
                      #   g-r color and r-band luminosity -- McKinven2025
                      #   A method suffix on the ref overrides this list,
                      #     e.g. Leung2025b_CIGALE, Leung2025b_NEDLVS, Michilli2023_SDSS,
                      #     Gordon2025_Kband (K-band mass-to-light ratio of 0.6)
                      #   Gordon2025, Gordon2025_Kband, McKinven2025: errors of 0.3 dex, set by the repo
                      #   Other refs (e.g. Mahony2018, Bhardwaj2021): as given in that paper
                      #   No Mstar_ref: CIGALE run by the repo build
    'Mstar_spec',      # Stellar mass from pPXF; linear in Msun
    'f_AGN',           # Fraction of AGN contribution to light; CIGALE (or Prospector if Gordon2023)
    'agn_tau',         # Optical depth of AGN dust torus; Prospector 
    'u-r',             # Rest-frame; CIGALE
    'Lnu_r',           # Specific luminosity (J/s/Hz); CIGALE; cosmology dependent
    'M_r',             # Absolute magnitude, r-band rest-frame; CIGALE+
    'AV_young',        # Dust attenuation of young stellar light; magnitudes; Prospector
    'AV_old',          # Dust attenuation of old stellar light; magnitudes; Prospector
    'age_mass',        # Mass-weighted age (Gyr) from CIGALE (or Prospector if Gordon2023)
    'SFR_SED',         # 0-100 Myr integrated SFR in Msun/yr; Prospector
    'SFR_photom',      # SFR in Msun/yr from photometry; CIGALE (or SDSS+WISE fit if Chang2015,
                      #   or ProSpect if LeeWaddell2023, or the GALEX NUV flux alone
                      #   if Jahns-Schindler2026, or FAST++ (100 Myr average) if Caleb2026,
                      #   or resolved stars (90 Myr average) if Rao2027)
    'SFR_radio',       # SFR in Msun/yr from radio photometry
    'lg_sSFR',          # log of 0-100 Myr integrated specific SFR in yr ^-1; Prospector
    'EBV_photom',      # E(B-V) from photometry; CIGALE
    'EBV_spec',        # E(B-V) from spectral SED; pPXF
    'Z_photom',        # Metallicity from photometry; CIGALE
    'Z_spec',          # Metallicity from spectra; pPXF
    'Z_stellar',        # Stellar metallicity, linear in Zsun; Prospector (or FAST++ if Caleb2026)
    'Z_gas'            # Gas-phase metallicity, linear in Zsun; Prospector (or strong lines if
                      #   Muller2026, Dong2026, LeeWaddell2023 or Bhardwaj2021b, with
                      #   12+log(O/H) = 8.69 for the Sun). LeeWaddell2023 uses R23
                      #   (Kobulnicky & Kewley 2004) in one HII region, which gives about
                      #   0.2 dex more than the O3N2 of Dong2026. Bhardwaj2021b uses Pilyugin
                      #   & Grebel (2016), about 0.15 dex less than O3N2 for that galaxy.
                      #   Bruni2025 uses Curti et al. (2017), with no error
    ]

valid_derived_nebular = [
    'AV_nebular',      # AV from nebular line analysis (e.g. Ha/Hb)
    'SFR_nebular',     # SFR in Msun/yr from nebular emission (e.g. Halpha); pPXF+
    ]

# Local measurements (usually from high-spatial resolution imaging)
valid_derived_local = [
    'UV_filter', # name of UV filter
    'IR_filter', # name of UV filter
    'UV_SB', # comment='UV SB in UV_filter at FRB position')
    'IR_SB', # comment='IR SB in IR_filter at FRB position')
    'UV_global', # comment=UV photometry of entire galaxy
    'IR_global', # comment=IR photometry of entire galaxy
    'SSFR', # comment='Surface density of Star formation at FRB position (Msun / yr / kpc^2)')
    'SMStar', # comment='Surface density of Stars at FRB position')
    'reff_iso', # comment='Effective Isophotal radius (angular)')
    'UVff', # comment='Fractional flux at FRB location in UV_filter')
    'IRff', # comment='Fractional flux at FRB location in IR_filter')
    'IRfe', # comment='Enclosed flux at FRB location in IR_filter')
    'IRlim', # comment='Limiting IR flux (mag) at FRB location after subtracting off galfit model.')
]


valid_derived = valid_derived_photom + valid_derived_nebular + valid_derived_local
valid_derived_ref = [entry+'_ref' for entry in valid_derived]
