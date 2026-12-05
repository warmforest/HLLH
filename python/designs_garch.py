"""Noise designs of Supplementary Section S6.2 (volatility clustering and long memory).  All return (E, tau) with E of size n x p; component scales log-uniform on [0.1, 10].
  garch-ind    independent GARCH(1,1) per component: s2_t = 0.05 + 0.10 e2_{t-1} + 0.85 s2_{t-1}
  garch-common one GARCH(1,1) volatility shared by all components (market-wide volatility clusters)
  arfima0.3    ARFIMA(0, 0.3, 0) per component (long memory), MA(inf) truncated at 2000 lags
"""
import numpy as np

import designs_sec6 as DS
from designs_supp import cps_for


def _garch_vol(rng, n, k, omega=0.05, al=0.10, be=0.85, burn=500):
    z = rng.standard_normal((n + burn, k))
    s2 = np.full(k, omega / (1 - al - be))
    e = np.empty((n + burn, k)); v = np.empty((n + burn, k))
    for t in range(n + burn):
        v[t] = np.sqrt(s2)
        e[t] = v[t] * z[t]
        s2 = omega + al * e[t] ** 2 + be * s2
    return v[burn:]


def noise_garch(rng, n, p, noise):
    if noise in ("garch-ind", "garch-common"):
        sig = np.exp(rng.uniform(np.log(0.1), np.log(10), p))
        v = _garch_vol(rng, n, p if noise == "garch-ind" else 1)
        return v * rng.standard_normal((n, p)) * sig, sig
    if noise == "arfima0.3":
        sig = np.exp(rng.uniform(np.log(0.1), np.log(10), p))
        d, L = 0.3, 2000
        j = np.arange(1, L)
        psi = np.concatenate([[1.0], np.cumprod((j - 1 + d) / j)])
        z = rng.standard_normal((n + L - 1, p))
        m = n + L - 1 + L - 1
        nf = 1 << int(np.ceil(np.log2(m)))
        E = np.fft.irfft(np.fft.rfft(z, nf, axis=0) * np.fft.rfft(psi, nf)[:, None], nf, axis=0)[L - 1:L - 1 + n]
        E = E / np.sqrt((psi ** 2).sum())
        return E * sig, sig
    return DS.noise_new(rng, n, p, noise)


def gen_garch(rng, n, p, noise, s, m):
    E, tau = noise_garch(rng, n, p, noise)
    if s == 0:
        return E, []
    cps = cps_for(n)
    for z in cps:
        comps = rng.choice(p, size=s, replace=False)
        E[z - 1:, comps] += rng.choice([-1.0, 1.0], size=s) * m * tau[comps]
    return E, cps
