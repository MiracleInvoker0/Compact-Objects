"""Unit conversions. Geometric units: G = c = 1, lengths in km."""

# 1 solar mass expressed as a length, G*M_sun/c^2, in km
RG_KM = 1.47662504

# 1 MeV/fm^3 in other units
MEVFM3_TO_KM2 = 1.3237904e-6          # geometric (km^-2)
MEVFM3_TO_DYNCM2 = 1.602176634e33     # pressure (dyn/cm^2)
MEVFM3_TO_GCM3 = 1.782661921e12       # mass density, i.e. divided by c^2


def mevfm3_to_geom(x):
    return x * MEVFM3_TO_KM2


def geom_to_mevfm3(x):
    return x / MEVFM3_TO_KM2


def mevfm3_to_dyncm2(x):
    return x * MEVFM3_TO_DYNCM2


def dyncm2_to_mevfm3(x):
    return x / MEVFM3_TO_DYNCM2


def mevfm3_to_gcm3(x):
    return x * MEVFM3_TO_GCM3


def gcm3_to_mevfm3(x):
    return x / MEVFM3_TO_GCM3


def msun_to_km(m):
    return m * RG_KM


def km_to_msun(m_km):
    return m_km / RG_KM
