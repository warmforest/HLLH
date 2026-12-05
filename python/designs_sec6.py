"""Simulation designs of Section 6 (blocks E1-E6).

Common structure: p components with scales sigma_l log-uniform on [0.1, 10]; change points at
60, 115, 180 (n = 250) or 100, 200, 300, 400 (n = 500); each change point affects s components
drawn at random (independently across change points), jump +-m tau_l with tau_l the long-run s.d.
of component l.  (s, m) = (0, 0) is the null design.

noise:
  'G-iid'          E1  Gaussian, independent
  't5', 't3'       E2  t_df scaled to unit variance, independent
  'G-ar'           E3  Gaussian AR(1), phi_l ~ U[0, 0.8]
  'equi0.3',       E4  cross-sectional equicorrelation 0.3 / three N(0,1)-loaded factors,
  'factor3'            independent over time, unit variance before scaling by sigma_l
  'mixed-ar'       E6  innovations N(0,1), scaled t_5, scaled uniform (one third each), AR(1),
                       phi_l ~ U[0, 0.8]
E5 (transient changes, n = 700) is designs_panel.bump_data with dep 'iidG' or 'arG'.
gen_new returns (X, cps, tau); tau is used only by the oracle-scaled ESAC.
"""
import numpy as np

from designs_supp import cps_for, crossdep_noise
import designs_panel as DP


def noise_new(rng, n, p, noise):
    if noise == "G-iid":
        return DP.panel_noise(rng, n, p, "iidG")
    if noise == "G-ar":
        return DP.panel_noise(rng, n, p, "arG")
    if noise == "mixed-ar":
        return DP.panel_noise(rng, n, p, "ar")
    sig = np.exp(rng.uniform(np.log(0.1), np.log(10), p))
    if noise in ("t5", "t3"):
        df = int(noise[1])
        return rng.standard_t(df, (n, p)) / np.sqrt(df / (df - 2)) * sig, sig
    if noise in ("equi0.3", "factor3"):
        return crossdep_noise(rng, n, p, noise) * sig, sig
    raise ValueError(noise)


def gen_new(rng, n, p, noise, s, m):
    if noise.startswith("bump-"):
        X, cps = DP.bump_data(rng, n, p, noise[5:], s, m)
        return X, cps, None
    E, tau = noise_new(rng, n, p, noise)
    if s == 0:
        return E, [], tau
    cps = cps_for(n)
    for z in cps:
        comps = rng.choice(p, size=s, replace=False)
        E[z - 1:, comps] += rng.choice([-1.0, 1.0], size=s) * m * tau[comps]
    return E, cps, tau
