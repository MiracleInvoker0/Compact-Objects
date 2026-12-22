import matplotlib.pyplot as plt
import numpy as np

from .solver import solve_star
from .sweep import sweep, find_max
from .units import km_to_msun
def plot_profiles():
    densities = [3e-4, 1e-3, 3e-3]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    for i, eps_c in enumerate(densities):
        for rel, name, style in [(False, "Newtonian", "--"), (True, "TOV", "-")]:
            star = solve_star(eps_c, rel)
            axes[0, i].plot(star.r, star.p / star.p[0], style, label=name)
            axes[1, i].plot(star.r, km_to_msun(star.m), style, label=name)
        axes[0, i].set_title(f"eps_c = {eps_c:.0e} km$^{{-2}}$")
        axes[0, i].legend()
        axes[1, i].set_xlabel("r (km)")

    axes[0, 0].set_ylabel("$P/P_c$")
    axes[1, 0].set_ylabel(r"$m\ (M_\odot)$")
    fig.tight_layout()
    fig.savefig("figures/profiles.png", dpi=200)
def plot_mass_curve():
    densities = np.logspace(-4, np.log10(2e-2), 100)
    M_tov = sweep(densities, True)[1]
    M_newt = sweep(densities, False)[1]
    eps_max, M_max = find_max()
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(densities, M_newt, "--", label="Newtonian")
    ax.plot(densities, M_tov, label="TOV")
    ax.plot(eps_max, M_max, "ko", label=rf"$M_{{max}} = {M_max:.2f}\,M_\odot$")
    ax.axvspan(eps_max, densities[-1], color="grey", alpha=0.2, label="TOV unstable")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\varepsilon_c$ (km$^{-2}$)")
    ax.set_ylabel(r"$M\ (M_\odot)$")
    ax.legend()
    fig.tight_layout()
    fig.savefig("figures/mass_curve.png", dpi=200)
if __name__ == "__main__":
    plot_profiles()
    plot_mass_curve()
    print("Saved 2 figures")
    plt.show()
