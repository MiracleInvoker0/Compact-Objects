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
    n = int(input("How many stars? "))
    densities = np.logspace(-4, np.log10(2e-2), n)
    solve_star(1e-3)

    start = time.perf_counter()
    R, M = sweep(densities, True)
    print(f"{n} TOV stars: {time.perf_counter() - start:.3f} s")

    eps_max, M_max = find_max()
    M_n = sweep(densities, False)[1]

    print("\nMAXIMUM MASS (TOV)")
    print("-" * 40)
    print(f"  {'M_max':<20}{M_max:>10.4f}  M_sun")
    print(f"  {'Central density':<20}{eps_max:>10.2e}  km^-2")
    print(f"  {'Radius':<20}{solve_star(eps_max).R:>10.3f}  km")

    print("\nAT THE HIGHEST DENSITY")
    print("-" * 40)
    print(f"  {'TOV mass':<20}{M[-1]:>10.3f}  M_sun")
    print(f"  {'Newtonian mass':<20}{M_n[-1]:>10.3f}  M_sun")