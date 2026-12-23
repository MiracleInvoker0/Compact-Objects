import numpy as np
from scipy.optimize import brentq, minimize_scalar
from .eos import NAMES, load_table, make_lookup
from .realistic import solve_star
from .units import mevfm3_to_geom
import json
from .eos import DATA
def analyse(name):
    lookup = make_lookup(name)
    low = np.log10(mevfm3_to_geom(150))
    high = load_table(name)[1][-1] + np.log10(0.999)

    def star(x):
        return solve_star(10**x, lookup)
    res = minimize_scalar(lambda x: -star(x).M, bounds=(low, high),
                          method="bounded", options={"xatol": 1e-6})
    peak = res.x
    M_max = -res.fun
    x14 = brentq(lambda x: star(x).M - 1.4, low, peak)
    return M_max, star(x14).R,peak


if __name__ == "__main__":
    print("\nPREDICTIONS OF EACH MODEL")
    print("-" * 52)
    print(f"{'Model':<8}{'Max mass (Suns)':>18}{'Radius at 1.4 Suns':>22}")
    print("-" * 52)

    radii = {}
    for name in NAMES:
        M_max, R14, _ = analyse(name)
        radii[name] = R14
        print(f"{name:<8}{M_max:>18.3f}{R14:>19.2f} km")
    print("-" * 52)

    with open(DATA / "observational_constraints.json") as file:
        data = json.load(file)
    low, high = data["gw170817"]["radius_1p4"]["band_km"]

    print(f"\nGW170817 RADIUS TEST: {low} to {high} km")
    for name, R14 in radii.items():
        if low <= R14 <= high:
            print(f"  {name}: passes ({R14:.2f} km is inside the range)")
        else:
            print(f"  {name}: DISFAVOURED ({R14:.2f} km is outside the range)")
    print("Source: data/observational_constraints.json")
    print("Original measurement: Abbott et al. (2018), 90% interval")