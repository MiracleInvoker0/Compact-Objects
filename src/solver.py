"""Adaptive RK4 solver for Newtonian and TOV stars with P = K eps^Gamma.

Equations: Silbar & Reddy, Am. J. Phys. 72, 892 (2004).
"""
from dataclasses import dataclass

import numpy as np
from numba import njit

from .units import km_to_msun

K_DEFAULT = 100.0     # km^2
GAMMA_DEFAULT = 2.0


@njit(cache=True)
def eps_of_p(p, K, gamma):
    # RK4 trial stages can overshoot the surface, so clamp P <= 0.
    return (p / K) ** (1.0 / gamma) if p > 0.0 else 0.0


@njit(cache=True)
def rhs(r, m, p, K, gamma, relativistic):
    eps = eps_of_p(p, K, gamma)
    p = max(p, 0.0)
    dm = 4.0 * np.pi * r * r * eps
    if relativistic:
        dp = -(eps + p) * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
    else:
        dp = -m * eps / (r * r)
    return dm, dp


@njit(cache=True)
def integrate(eps_c, K, gamma, relativistic, f, dr_min, dr_max, max_steps):
    r_arr = np.empty(max_steps)
    m_arr = np.empty(max_steps)
    p_arr = np.empty(max_steps)

    p_c = K * eps_c**gamma
    p_stop = 1e-10 * p_c
    r = 1e-5                      # start off-centre to avoid 0/0
    m = 4.0 / 3.0 * np.pi * r**3 * eps_c
    p = p_c
    r_arr[0], m_arr[0], p_arr[0] = r, m, p

    for i in range(1, max_steps):
        k1m, k1p = rhs(r, m, p, K, gamma, relativistic)
        # step = fraction f of the pressure scale height, within bounds
        dr = dr_max
        if k1p < 0.0:
            dr = min(dr_max, max(dr_min, f * p / -k1p))
        h = 0.5 * dr
        k2m, k2p = rhs(r + h, m + h * k1m, p + h * k1p, K, gamma, relativistic)
        k3m, k3p = rhs(r + h, m + h * k2m, p + h * k2p, K, gamma, relativistic)
        k4m, k4p = rhs(r + dr, m + dr * k3m, p + dr * k3p, K, gamma, relativistic)
        m_new = m + dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m)
        p_new = p + dr / 6.0 * (k1p + 2 * k2p + 2 * k3p + k4p)

        if p_new <= p_stop:       # interpolate to the surface
            s = (p - p_stop) / (p - p_new)
            r_arr[i] = r + s * dr
            m_arr[i] = m + s * (m_new - m)
            p_arr[i] = p_stop
            return r_arr[: i + 1], m_arr[: i + 1], p_arr[: i + 1]

        r, m, p = r + dr, m_new, p_new
        r_arr[i], m_arr[i], p_arr[i] = r, m, p

    raise RuntimeError("surface not reached: increase max_steps")


@dataclass
class Star:
    r: np.ndarray      # km
    m: np.ndarray      # km (geometric mass)
    p: np.ndarray      # km^-2

    @property
    def R(self):
        return self.r[-1]

    @property
    def M(self):
        return km_to_msun(self.m[-1])


def solve_star(eps_c, relativistic=True, K=K_DEFAULT, gamma=GAMMA_DEFAULT,
               f=0.02, dr_min=1e-5, dr_max=0.05, max_steps=20000):
    return Star(*integrate(float(eps_c), float(K), float(gamma), relativistic,
                           f, dr_min, dr_max, max_steps))
