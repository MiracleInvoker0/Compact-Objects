import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse

from .eos import DATA, NAMES, load_table, make_lookup
from .realistic import solve_star
from .units import mevfm3_to_geom


def mr_curve(name,n):
    lookup = make_lookup(name)
    low = np.log10(mevfm3_to_geom(150))
    high = load_table(name)[1][-1] + np.log10(0.999)
    stars = [solve_star(10**x, lookup) for x in np.linspace(low, high, n)]
    R = np.array([s.R for s in stars])
    M = np.array([s.M for s in stars])
    return R, M
def min_chi2(R, M, obs):
    s = np.linspace(0, 1, 5000)
    i = np.linspace(0, 1, len(M))
    R_fine = np.interp(s, i, R)
    M_fine = np.interp(s, i, M)
    chi2 = (((R_fine - obs["R_km"]) / obs["sigma_R_km"])**2
            + ((M_fine - obs["M_Msun"]) / obs["sigma_M_Msun"])**2)
    return chi2.min()
if __name__ == "__main__":
    n = int(input("How many stars per model? (e.g. 200) "))
    with open(DATA / "observational_constraints.json") as file:
        data = json.load(file)

    fig, ax = plt.subplots(figsize=(8, 6))

    for pulsar, obs in data["nicer"].items():
        for level, style in [("1sigma", "-"), ("2sigma", "--")]:
            e = obs["ellipses"][level]
            ax.add_patch(Ellipse((e["center_R_km"], e["center_M_Msun"]),
                                 2 * e["semi_major"], 2 * e["semi_minor"],
                                 fill=False, linestyle=style, color="grey"))
        ax.text(obs["R_km"], obs["M_Msun"], pulsar[4:9], ha="center")

    low, high = data["gw170817"]["radius_1p4"]["band_km"]
    ax.plot([low, high], [1.4, 1.4], color="black", lw=4, label="GW170817 radius")
    band = data["pulsar_mass_floor"]["band_1sigma_Msun"]
    ax.axhspan(*band, color="gold", alpha=0.3, label="J0740 mass")
    print("\nNICER TEST: does the curve pass through the 95% ellipse?")
    print("(a score of 5.99 or less passes; smaller is better)")
    print("-" * 46)
    print(f"{'Model':<8}{'J0030':>18}{'J0740':>18}")
    print("-" * 46)

    for name in NAMES:
        R, M = mr_curve(name,n)
        top = M.argmax() + 1
        line, = ax.plot(R[:top], M[:top], label=name)
        ax.plot(R[top - 1:], M[top - 1:], ":", color=line.get_color())

        row = f"{name:<8}"
        for obs in data["nicer"].values():
            score = min_chi2(R[:top], M[:top], obs)
            verdict = "PASS" if score <= 5.99 else "FAIL"
            row += f"{score:>11.2f} {verdict:>6}"
        print(row)
    print("-" * 46)

    ax.set_xlim(8, 18)
    ax.set_ylim(0.2, 3.0)
    ax.set_xlabel("Radius (km)")
    ax.set_ylabel(r"Mass ($M_\odot$)")
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/mr_curves.png", dpi=200)
    print("Saved figures/mr_curves.png")
    plt.show()