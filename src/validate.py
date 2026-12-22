import numpy as np
from scipy.integrate import solve_ivp
from .solver import solve_star, rhs,K_DEFAULT,GAMMA_DEFAULT
from .units import km_to_msun
def check_lane_emden():
    star = solve_star(1e-3, relativistic= False)
    exact = np.sqrt(np.pi*K_DEFAULT/2)
    error =abs(star.R/exact -1)
    print(f"Lane-Emden: R={star.R:.6f},exact={exact:.6f},error={error:.1e}")
def reference(eps_c, relativistic):
    r0 = 1e-5
    p_c = K_DEFAULT * eps_c**GAMMA_DEFAULT
    m0 = 4 / 3 * np.pi * r0**3 * eps_c
    def f(r, y):
        m, p = y
        return rhs(r, m, p, K_DEFAULT, GAMMA_DEFAULT, relativistic)
    def surface(r, y):
        return y[1] - 1e-10 * p_c
    surface.terminal = True
    sol = solve_ivp(f, (r0, 100), [m0, p_c], events=surface,
                    rtol=1e-10, atol=[1e-14, 1e-18])
    R = sol.t_events[0][0]
    M = km_to_msun(sol.y_events[0][0][0])
    return R, M
def compare(relativistic):
    star = solve_star(1e-3, relativistic)
    R, M = reference(1e-3, relativistic)
    fine = solve_star(1e-3, relativistic, f=0.01, dr_max=0.025)
    name = "TOV" if relativistic else "Newtonian"
    print(f"{name}: vs solve_ivp  dR={abs(star.R/R-1):.1e}, dM={abs(star.M/M-1):.1e}")
    print(f"{name}: half step     dR={abs(star.R/fine.R-1):.1e}, dM={abs(star.M/fine.M-1):.1e}")
if __name__ == "__main__":
    check_lane_emden()
    compare(True)
    compare(False)

