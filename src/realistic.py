import numpy as np
from numba import njit

from .eos import NAMES, make_lookup
from .solver import Star
from .units import mevfm3_to_geom
@njit
def rhs(r, m, p, grid_p, grid_eps):
    p = max(p, 10 ** grid_p[0])
    eps = 10 ** np.interp(np.log10(p), grid_p, grid_eps)
    dm = 4.0 * np.pi * r * r * eps
    dp = -(eps + p) * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
    return dm, dp
@njit
def integrate(eps_c, grid_p, grid_eps):
    r_arr = np.empty(20000)
    m_arr = np.empty(20000)
    p_arr = np.empty(20000)

    p = 10 ** np.interp(np.log10(eps_c), grid_eps, grid_p)
    p_stop = max(1e-10 * p, 10 ** grid_p[0])
    r = 1e-5
    m = 4.0 / 3.0 * np.pi * r**3 * eps_c
    r_arr[0], m_arr[0], p_arr[0] = r, m, p
    for i in range(1, 20000):
        k1m, k1p = rhs(r, m, p, grid_p, grid_eps)
        dr = 0.05
        if k1p < 0.0:
            dr = min(0.05, max(1e-5, 0.02 * p / -k1p))
        h = 0.5 * dr
        k2m, k2p = rhs(r + h, m + h * k1m, p + h * k1p, grid_p, grid_eps)
        k3m, k3p = rhs(r + h, m + h * k2m, p + h * k2p, grid_p, grid_eps)
        k4m, k4p = rhs(r + dr, m + dr * k3m, p + dr * k3p, grid_p, grid_eps)
        m_new = m + dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m)
        p_new = p + dr / 6.0 * (k1p + 2 * k2p + 2 * k3p + k4p)

        if p_new <= p_stop:
            s = (p - p_stop) / (p - p_new)
            r_arr[i] = r + s * dr
            m_arr[i] = m + s * (m_new - m)
            p_arr[i] = p_stop
            return r_arr[: i + 1], m_arr[: i + 1], p_arr[: i + 1]

        r, m, p = r + dr, m_new, p_new
        r_arr[i], m_arr[i], p_arr[i] = r, m, p

    raise RuntimeError("surface not reached")
def solve_star(eps_c, lookup):
    return Star(*integrate(eps_c, *lookup))


if __name__ == "__main__":
    density = 500
    eps_c = mevfm3_to_geom(density)

    print("\nONE TEST STAR FOR EACH MODEL")
    print(f"Central energy density: {density} MeV/fm^3 for all four")
    print("-" * 44)
    print(f"{'Model':<8}{'Mass (Suns)':>16}{'Radius (km)':>18}")
    print("-" * 44)

    for name in NAMES:
        star = solve_star(eps_c, make_lookup(name))
        print(f"{name:<8}{star.M:>16.2f}{star.R:>18.2f}")

    print("-" * 44)
    print("Same central density, different stars: each model")
    print("resists squeezing differently.")