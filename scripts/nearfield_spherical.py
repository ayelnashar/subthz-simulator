"""Plane-wave versus spherical-wave mean gain of a broadside ULA under Gaussian angular sway.

Convention: x_n = [n - (N-1)/2] * lambda/2; r_n = sqrt(d^2 + x_n^2 - 2 d x_n sin(theta));
equal element weights; squared coherent sums averaged over theta in linear power;
the result is the dB difference plane minus spherical. Writes results/nearfield_spherical.csv.
"""
import numpy as np, pandas as pd, os
C = 299_792_458.0

def mean_gain(f, N, d, sigma_deg, n_theta=20001, seed=1):
    lam = C / f; k = 2*np.pi/lam
    x = (np.arange(N) - (N-1)/2) * lam/2
    if sigma_deg == 0:
        th = np.array([0.0]); w = np.array([1.0])
    else:
        s = np.deg2rad(sigma_deg)
        th = np.linspace(-6*s, 6*s, n_theta); w = np.exp(-0.5*(th/s)**2); w /= w.sum()
    plane = np.abs(np.exp(-1j*k*np.outer(np.sin(th), x)).sum(1))**2 / N**2
    r = np.sqrt(d**2 + x[None, :]**2 - 2*d*x[None, :]*np.sin(th)[:, None])
    sph = np.abs(np.exp(-1j*k*(r - d)).sum(1))**2 / N**2
    return 10*np.log10((w*plane).sum()), 10*np.log10((w*sph).sum())

rows = []
for f, d, s in [(300e9, dd, 0.10) for dd in (5, 10, 20, 30, 50, 100)] + [(140e9, 50, 0.10), (140e9, 50, 0.0)]:
    gp, gs = mean_gain(f, 256, d, s)
    rows.append(dict(f_GHz=f/1e9, N=256, d_m=d, sigma_deg=s, plane_dB=gp, spherical_dB=gs, plane_minus_spherical_dB=gp-gs))
out = os.path.join(os.path.dirname(__file__), '..', 'results', 'nearfield_spherical.csv')
df = pd.DataFrame(rows); df.to_csv(out, index=False); print(df.round(3).to_string(index=False))
