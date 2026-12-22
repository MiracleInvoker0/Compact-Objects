import time

import numpy as np
from scipy.optimize import minimize_scalar

from .solver import solve_star
def sweep(densities, relativistic):
    stars = [solve_star(e, relativistic) for e in densities]
    R = np.array([s.R for s in stars])
    M = np.array([s.M for s in stars])
    return R, M
def find_max():
    def negative_mass(log_eps):
        return -solve_star(10**log_eps).M
    res = minimize_scalar(negative_mass, bounds=(-4, np.log10(2e-2)),
                          method="bounded", options={"xatol": 1e-8})
    return 10**res.x, -res.fun
if __name__ == "__main__":
    densities = np.logspace(-4, np.log10(2e-2), 100)
    solve_star(1e-3)
    start = time.perf_counter()
    R, M = sweep(densities, True)
    print(f"100 TOV stars: {time.perf_counter() - start:.3f} s")
    eps_max, M_max = find_max()
    print(f"M_max = {M_max:.4f} M_sun at eps_c = {eps_max:.4e} km^-2")
    print(f"R at M_max = {solve_star(eps_max).R:.3f} km")

    R_n, M_n = sweep(densities, False)
    print(f"Highest density: TOV M = {M[-1]:.3f}, Newtonian M = {M_n[-1]:.3f}")