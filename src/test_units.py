from math import isclose
from . import units as u
pairs = [
    (u.mevfm3_to_geom, u.geom_to_mevfm3),
    (u.mevfm3_to_dyncm2, u.dyncm2_to_mevfm3),
    (u.mevfm3_to_gcm3, u.gcm3_to_mevfm3),
    (u.msun_to_km, u.km_to_msun),
]
for forward, back in pairs:
    for x in (1e-6, 1.0, 1.4, 1e4):
        assert isclose(back(forward(x)), x, rel_tol=1e-12), forward.__name__

assert isclose(u.msun_to_km(1.0), 1.47662504)
print("All unit tests passed")
