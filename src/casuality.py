import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from .curves import analyse
from .eos import NAMES, load_table
from .units import geom_to_mevfm3


def acausal_start(name):
    log_p, log_eps = load_table(name)
    spline = PchipInterpolator(log_eps, log_p)
    slope = spline.derivative()

    def excess(x):
        return 10 ** (spline(x) - x) * slope(x) - 1
    ratio = np.diff(10**log_p) / np.diff(10**log_eps)
    bad = np.where(ratio > 1)[0]
    if len(bad) == 0:
        return None

    i = bad[0]
    start = max(i - 1, 0)
    end = min(i + 2, len(log_eps) - 1)
    x = np.linspace(log_eps[start], log_eps[end], 300)
    j = np.argmax(excess(x) > 0)
    return brentq(excess, x[j - 1], x[j])
if __name__ == "__main__":
    print("\nCAUSALITY TEST: is sound slower than light inside every stable star?")
    print("Densities are in MeV/fm^3")
    print("-" * 62)
    print(f"{'Model':<8}{'Densest stable star':>21}{'Breaks limit at':>18}{'Verdict':>12}")
    print("-" * 62)
    for name in NAMES:
        peak = analyse(name)[2]
        eps_max = geom_to_mevfm3(10**peak)
        x = acausal_start(name)
        if x is None:
            where, verdict = "never", "PASS"
        else:
            eps_c = geom_to_mevfm3(10**x)
            where = f"{eps_c:.0f}"
            if abs(eps_c - eps_max) / eps_max < 0.005:
                verdict = "MARGINAL"
            elif eps_c > eps_max:
                verdict = "PASS"
            else:
                verdict = "FAIL"
        print(f"{name:<8}{eps_max:>21.0f}{where:>18}{verdict:>12}")
    print("-" * 62)