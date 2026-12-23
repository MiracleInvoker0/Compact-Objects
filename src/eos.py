from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

DATA = Path(__file__).resolve().parent.parent / "data"
NAMES = ["SLy4", "APR4", "MPA1", "MS1"]
def load_table(name):
    table = np.loadtxt(DATA / f"eos_{name}.csv", delimiter=",", skiprows=1)
    P = table[:, 3]
    eps = table[:, 4]
    return np.log10(P), np.log10(eps)
def make_lookup(name, n=5000):
    log_p, log_eps = load_table(name)
    spline = PchipInterpolator(log_eps, log_p)
    grid_eps = np.linspace(log_eps[0], log_eps[-1], n)
    grid_p = spline(grid_eps)
    return grid_p, grid_eps
if __name__ == "__main__":
    print("\nCHECKING THE EoS TABLES")
    print("-" * 56)
    print(f"{'Model':<8}{'Data points':>13}{'Pressure rises?':>18}{'Curve gap':>12}")
    print("-" * 56)

    for name in NAMES:
        log_p, log_eps = load_table(name)
        grid_p, grid_eps = make_lookup(name)
        cubic = CubicSpline(log_eps, log_p)
        diff = np.max(np.abs(cubic(grid_eps) - grid_p))
        percent = (10**diff - 1) * 100
        rises = "Yes" if np.all(np.diff(grid_p) > 0) else "NO"
        print(f"{name:<8}{len(log_p):>13}{rises:>18}{percent:>11.2f}%")

    print("-" * 56)
    print("Curve gap: largest pressure difference between two ways")
    print("of joining the data points. Smaller is better.")