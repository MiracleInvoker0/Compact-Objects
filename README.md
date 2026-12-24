# Inside a Neutron Star

A solver for the Tolman-Oppenheimer-Volkoff (TOV) equations, used to test four neutron-star equations of state (EoS) against observations.

## Setup

Python 3.12, run from the repository root:

    pip install -r requirements.txt

## How to run

| Command | Use |
|---|---|
| `python -m src.test_units` | tests the unit conversions |
| `python -m src.validate` | checks the solver against `solve_ivp` and Lane-Emden |
| `python -m src.sweep` | toy-model maximum mass (asks for the number of stars; use 100) |
| `python -m src.plots` | saves `profiles.png` and `mass_curve.png` |
| `python -m src.eos` | checks the EoS tables |
| `python -m src.realistic` | one test star per EoS |
| `python -m src.curves` | maximum mass, radius at 1.4 solar masses, GW170817 test |
| `python -m src.causality` | sound-speed test |
| `python -m src.mr_plot` | NICER test and `mr_curves.png` |

Figures are saved in `figures/`. Close the plot windows to return to the prompt.

## Level 1: toy polytrope

P = K eps^2 with K = 100 km^2.

- TOV maximum mass: **1.351 solar masses**, radius 7.53 km.
- Newtonian gravity: the mass keeps rising (33.95 solar masses at the highest density tried, against 1.12 for TOV).
- Solver agrees with `solve_ivp` and Lane-Emden to about 1e-5 or better.

![Profiles](figures/profiles.png)
![Mass curve](figures/mass_curve.png)

## Level 2: realistic equations of state

| EoS | Max mass (solar) | Radius at 1.4 (km) | NICER score J0030 | NICER score J0740 |
|---|---|---|---|---|
| SLy4 | 2.048 | 11.68 | 1.41 | 3.78 |
| APR4 | 2.188 | 11.29 | 2.27 | 2.39 |
| MPA1 | 2.457 | 12.40 | 0.28 | 0.00 |
| MS1 | 2.753 | 14.87 | 2.62 | 4.95 |

![Mass-radius curves](figures/mr_curves.png)

### Final Result

| EoS | Heavy pulsar | NICER | GW170817 radius | Causality |
|---|---|---|---|---|
| SLy4 | pass | pass | pass | marginal |
| APR4 | pass | pass | pass | fail |
| MPA1 | pass | pass | pass | fail |
| MS1 | pass | pass | fail | pass |

**SLy4 is the only model with no outright fail**, although its causality result is borderline.

## How to interpret the results

- **Mass-radius curve:** each point is one star, and each curve is one model's prediction. Solid parts are stable stars; dotted parts are unstable.
- **Maximum mass:** the top of a curve. It must be at least 2.01 solar masses, because a pulsar that heavy has been observed.
- **NICER score:** the squared distance from the measurement, in units of its uncertainty. 5.99 or less means the curve enters the 95% ellipse. Smaller is a closer fit.
- **GW170817:** the radius at 1.4 solar masses should lie between 10.5 and 13.3 km (90% interval).
- **Causality:** sound must not travel faster than light in any stable star.
- **Pass** means "not excluded", not "proven correct". **Fail** on an observation means "disfavoured", not impossible.

## Limitations

- The EoS tables are piecewise-polytrope fits, so the causality failures of APR4 and MPA1 may partly come from the fitting.
- The NICER ellipses are simple uncorrelated Gaussian approximations.
## References

- Silbar & Reddy, Am. J. Phys. 72, 892 (2004)
- Read et al., Phys. Rev. D 79, 124032 (2009)
- Fonseca et al., ApJL 915, L12 (2021)
- Miller et al., ApJL 887, L24 (2019)
- Riley et al., ApJL 918, L27 (2021)
- Abbott et al., Phys. Rev. Lett. 121, 161101 (2018)
