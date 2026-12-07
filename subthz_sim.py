"""Sub-THz link-level simulator, v10.0.1 (importable library).

Generated from the notebook SubTHz_Simulator.ipynb (same code, no plotting).
Companion code for ITUJ-2026-0081 "Sub-Terahertz as a 6G Capacity Layer:
A Deployment and Use Cases Survey" and the sub-THz book chapter.

    import subthz_sim as s
    s.threshold_snr("QPSK", 2e9, 6.0)          # measured Es/N0 threshold (cached)
    s.optimal_operating_point(s.LinkBudget(Gt_dbi=30, Gr_dbi=15), 140e9, 50)
"""
import os
import numpy as np
import pandas as pd



import numpy as np
C0 = 299_792_458.0
KB = 1.380_649e-23
T0 = 290.0


# ============================================================================
# 1. FREE-SPACE PATH LOSS  (Friis)
# ============================================================================
def fspl_db(f_hz, d_m):
    """Free-space path loss in dB.  FSPL = 20 log10(4*pi*d*f / c)."""
    f_hz = np.asarray(f_hz, dtype=float)
    d_m = np.asarray(d_m, dtype=float)
    return 20.0 * np.log10(4.0 * np.pi * np.outer(d_m, f_hz) / C0).squeeze()


def fspl_scalar(f_hz, d_m):
    """Scalar FSPL (no broadcasting)."""
    return 20.0 * np.log10(4.0 * np.pi * d_m * f_hz / C0)

# ============================================================================
# 2. ITU-R P.676 GASEOUS ATTENUATION
#    ABSORPTION_MODEL = 'full'    -> complete P.676 Annex 1 line-by-line (itur)
#    ABSORPTION_MODEL = 'reduced' -> legacy v1-v6 reduced line set
# ============================================================================
# Spectroscopic line data: subset of dominant O2 and H2O lines that matter
# in 1-500 GHz. Each entry: (f0 [GHz], strength a1, width a2) for O2
# and (f0, b1, b2, b3) for H2O, following the ITU-R P.676 Annex 1 form.
# We use a reduced but physically faithful set; coefficients are the standard
# ITU-R tabulated values (subset) so the resonance positions are correct.

# Oxygen lines (GHz) - the 60 GHz complex + 118 GHz line dominate the band.
_O2_LINES = np.array([
    # f0[GHz]   a1        a2
    [ 50.474214, 0.975,   9.651],
    [ 50.987745, 2.529,   8.653],
    [ 51.503360, 6.193,   7.709],
    [ 52.021429, 14.320,  6.819],
    [ 52.542418, 31.240,  5.983],
    [ 53.066934, 64.290,  5.201],
    [ 53.595775, 124.600, 4.474],
    [ 54.130025, 227.300, 3.800],
    [ 54.671180, 389.700, 3.182],
    [ 55.221384, 627.100, 2.618],
    [ 55.783815, 945.300, 2.109],
    [ 56.264774, 543.400, 0.014],
    [ 56.363399, 1331.800,1.654],
    [ 56.968211, 1746.600,1.255],
    [ 57.612486, 2120.100,0.910],
    [ 58.323877, 2363.700,0.621],
    [ 58.446588, 1442.100,0.083],
    [ 59.164204, 2379.900,0.387],
    [ 59.590983, 2090.700,0.207],
    [ 60.306056, 2103.400,0.207],
    [ 60.434778, 2438.000,0.386],
    [ 61.150562, 2479.500,0.621],
    [ 61.800158, 2275.900,0.910],
    [ 62.411220, 1915.400,1.255],
    [ 62.486253, 1503.000,0.083],
    [ 62.997984, 1490.200,1.654],
    [ 63.568526, 1078.000,2.108],
    [ 64.127775, 728.700, 2.617],
    [ 64.678910, 461.300, 3.181],
    [ 65.224078, 274.000, 3.800],
    [ 65.764779, 153.000, 4.473],
    [ 66.302096, 80.400,  5.200],
    [ 66.836834, 39.800,  5.982],
    [ 67.369601, 18.560,  6.818],
    [ 67.900868, 8.172,   7.708],
    [ 68.431006, 3.397,   8.652],
    [ 68.960312, 1.334,   9.650],
    [118.750334, 940.300, 0.010],
    [368.498246, 67.400,  0.048],
    [424.763020, 637.700, 0.044],
    [487.249273, 237.400, 0.049],
])

# Water-vapour lines (GHz) - 22, 183, 325, 380, 448 GHz dominate.
_H2O_LINES = np.array([
    # f0[GHz]    b1        b2      b3
    [ 22.235080, 0.1130,   2.143,  2.811],
    [ 67.803960, 0.0012,   8.735,  2.858],
    [119.995940, 0.0008,   8.356,  2.948],
    [183.310087, 2.4200,   0.668,  3.050],
    [321.225630, 0.0483,   6.181,  2.303],
    [325.152888, 1.4990,   1.540,  2.783],
    [380.197353, 11.5200,  1.048,  2.693],
    [390.134508, 0.0011,   9.694,  2.227],
    [439.150807, 0.3340,   3.595,  3.180],
    [443.018343, 0.5100,   5.048,  3.290],
    [448.001085, 4.7450,   1.405,  2.230],
])


def _water_vapor_density(T_C, RH_percent, P_hPa=1013.25):
    """Absolute humidity rho [g/m^3] from temperature, RH and pressure.

    Uses the Magnus formula for saturation vapour pressure.
    """
    T = T_C
    # Saturation vapour pressure [hPa] (Magnus, over water)
    e_s = 6.1121 * np.exp((17.502 * T) / (T + 240.97))
    e = RH_percent / 100.0 * e_s                      # partial pressure [hPa]
    rho = 216.7 * e / (T + 273.15)                    # g/m^3 (ITU-R P.453)
    return rho, e


def _gaseous_attenuation_reduced(f_ghz, T_C=20.0, RH_percent=60.0,
                                 P_hPa=1013.25):
    """LEGACY reduced model (v1-v6). Kept only to reproduce earlier results.

    WARNING: 41 O2 and 11 H2O lines, none above 448 GHz. The far wings of the
    strong H2O lines at 557, 752 GHz and above are missing, so absorption is
    UNDERESTIMATED by about 25-30% at 300 GHz (3.78 vs 5.25 dB/km at the ITU-R
    reference atmosphere). Use ABSORPTION_MODEL = 'full' for new work.

    Reduced implementation of the ITU-R P.676 line-by-line method:
    sum of Lorentzian line shapes for O2 and H2O plus continua. Captures the
    correct resonance positions (60, 118, 183, 325, 380, 448 GHz, etc.) and
    the humidity dependence, which is what the paper's Figs 2/3/6/7 rely on.
    """
    f = np.atleast_1d(np.asarray(f_ghz, dtype=float))
    rho, e = _water_vapor_density(T_C, RH_percent, P_hPa)
    theta = 300.0 / (T_C + 273.15)
    p_dry = P_hPa - e                                 # dry-air pressure [hPa]

    # ---- Oxygen ----
    f0 = _O2_LINES[:, 0][:, None]
    a1 = _O2_LINES[:, 1][:, None]
    a2 = _O2_LINES[:, 2][:, None]
    S_o2 = a1 * 1e-7 * p_dry * theta**3 * np.exp(a2 * (1.0 - theta))
    # line width (pressure broadening)
    df_o2 = 1.0e-4 * (p_dry * theta**0.8 + 1.1 * e * theta)
    df_o2 = np.sqrt(df_o2**2 + 2.25e-6)
    F_o2 = (f / f0) * (df_o2 / ((f0 - f)**2 + df_o2**2)
                       + df_o2 / ((f0 + f)**2 + df_o2**2))
    N_o2 = np.sum(S_o2 * F_o2, axis=0)

    # ---- Water vapour ----
    fw = _H2O_LINES[:, 0][:, None]
    b1 = _H2O_LINES[:, 1][:, None]
    b2 = _H2O_LINES[:, 2][:, None]
    b3 = _H2O_LINES[:, 3][:, None]
    S_h2o = b1 * 1e-1 * e * theta**3.5 * np.exp(b2 * (1.0 - theta))
    df_h2o = 2.85e-3 * (p_dry * theta**0.6 + 4.80 * e * theta**1.1)
    df_h2o = 0.535 * df_h2o + np.sqrt(0.217 * df_h2o**2
                                      + 2.1316e-12 * fw**2 / theta)
    F_h2o = (f / fw) * (df_h2o / ((fw - f)**2 + df_h2o**2)
                        + df_h2o / ((fw + f)**2 + df_h2o**2))
    N_h2o = np.sum(S_h2o * F_h2o, axis=0)

    # ---- Dry continuum (Debye + pressure-induced N2) ----
    d = 5.6e-4 * (p_dry + e) * theta**0.8
    N_dry = f * p_dry * theta**2 * (
        6.14e-5 / (d * (1.0 + (f / d)**2))
        + 1.4e-12 * p_dry * theta**1.5 / (1.0 + 1.9e-5 * f**1.5)
    )
    # ---- Water-vapour continuum ----
    N_wcont = (3.57 * theta**7.5 * e + 0.113 * p_dry) * 1e-7 * e * f * theta**3

    N_total = N_o2 + N_h2o + N_dry + N_wcont          # imaginary refractivity
    gamma = 0.1820 * f * N_total                      # dB/km  (ITU-R P.676)
    return gamma if gamma.size > 1 else float(gamma[0])


# ----------------------------------------------------------------------------
# Full model: ITU-R P.676 Annex 1 line-by-line calculation as implemented in
# the open-source `itur` package (MIT licence), version 0.4.0, which
# implements Recommendation ITU-R P.676-12 (44 oxygen and 35 water-vapour
# lines plus the dry continuum).
#
# v9 FIX (independent audit): the itur kernel takes the DRY-air pressure p
# and computes the vapour pressure e from rho internally (total = p + e).
# v7/v8 passed the total pressure 1013.25 hPa as p, i.e. counted e twice.
# At 300 GHz, 20 C, 90% RH this changes 11.85 to 11.67 dB/km.
# ----------------------------------------------------------------------------
ABSORPTION_MODEL = 'full'          # 'full' (default) or 'reduced' (legacy)
P676_IMPLEMENTATION = "ITU-R P.676-12 Annex 1 (itur 0.4.0: 44 O2 + 35 H2O lines)"


def _itur_gamma(f_ghz, P_total_hPa, rho_gm3, T_C):
    from itur.models import itu676
    T_K = np.asarray(T_C, float) + 273.15
    e = np.asarray(rho_gm3, float)*T_K/216.7           # vapour pressure [hPa]
    return np.asarray(itu676.gamma_exact(f_ghz, P_total_hPa - e, rho_gm3, T_K).value, float)


def _gaseous_attenuation_full(f_ghz, T_C=20.0, RH_percent=60.0, P_hPa=1013.25):
    f = np.atleast_1d(np.asarray(f_ghz, dtype=float))
    rho, _ = _water_vapor_density(T_C, RH_percent, P_hPa)
    g = np.atleast_1d(_itur_gamma(f, P_hPa, rho, T_C))
    return g if g.size > 1 else float(g[0])


def gaseous_attenuation_rho(f_ghz, T_C, rho_gm3, P_hPa=1013.25):
    """Specific attenuation [dB/km] from water-vapour density (full model,
    total pressure P_hPa). rho may be an array."""
    return _itur_gamma(f_ghz, P_hPa, np.asarray(rho_gm3, float), T_C)


def gaseous_attenuation_db_per_km(f_ghz, T_C=20.0, RH_percent=60.0,
                                  P_hPa=1013.25, model=None):
    """Specific gaseous attenuation [dB/km].

    model = None uses the global ABSORPTION_MODEL ('full' by default).
    """
    m = (model or ABSORPTION_MODEL).lower()
    if m == 'full':
        return _gaseous_attenuation_full(f_ghz, T_C, RH_percent, P_hPa)
    if m == 'reduced':
        return _gaseous_attenuation_reduced(f_ghz, T_C, RH_percent, P_hPa)
    raise ValueError("model must be 'full' or 'reduced'")


# ============================================================================
# 3. LINK BUDGET: noise scaled to the bandwidth actually used
# ============================================================================
class LinkBudget:
    """Point-to-point link budget (Table 4 parameters by default).

    snr_db() and shannon_capacity_bps() take the noise power in the bandwidth
    passed to them (v8 fix of the v1-v7 Fig. 8 error).  Pt is the PA output
    power at the calibration point (QPSK, 6 dB input back-off); the deployment
    engines add tx_power_offset_db(mod, IBO) for other modulations/back-offs.
    """

    def __init__(self, Pt_dbm=10.0, Gt_dbi=45.0, Gr_dbi=15.0,
                 B_hz=2.16e9, NF_db=10.0, T_C=20.0):
        self.Pt, self.Gt, self.Gr = Pt_dbm, Gt_dbi, Gr_dbi
        self.B, self.NF, self.T_C = B_hz, NF_db, T_C

    def rx_power_dbm(self, f_hz, d_m, RH_percent=60.0):
        gamma = gaseous_attenuation_db_per_km(f_hz/1e9, self.T_C, RH_percent)
        return self.Pt + self.Gt + self.Gr - fspl_scalar(f_hz, d_m) - gamma*d_m/1000.0

    def rx_power_dbm_rho(self, f_hz, d_m, T_C, rho_gm3):
        gamma = gaseous_attenuation_rho(f_hz/1e9, T_C, rho_gm3)
        return self.Pt + self.Gt + self.Gr - fspl_scalar(f_hz, d_m) - gamma*d_m/1000.0

    def noise_power_dbm(self, B_hz=None):
        B = self.B if B_hz is None else B_hz
        return 10.0*np.log10(KB*T0*B/1e-3) + self.NF

    def snr_db(self, f_hz, d_m, RH_percent=60.0, B_hz=None):
        return self.rx_power_dbm(f_hz, d_m, RH_percent) - self.noise_power_dbm(B_hz)

    def shannon_capacity_bps(self, f_hz, d_m, RH_percent=60.0, B_hz=None):
        """Flat-channel capacity: centre-frequency loss applied to the whole band."""
        B = self.B if B_hz is None else B_hz
        return B*np.log2(1.0 + 10.0**(self.snr_db(f_hz, d_m, RH_percent, B)/10.0))

    def capacity_integrated_bps(self, f_lo_hz, f_hi_hz, d_m, RH_percent=60.0, n=801):
        """Capacity integrated over the channel, C = int log2(1 + SNR(f)) df,
        with the transmit power spread uniformly over [f_lo, f_hi] (flat PSD)
        and FSPL and P.676 absorption evaluated at every frequency."""
        f = np.linspace(f_lo_hz, f_hi_hz, n)
        B = f_hi_hz - f_lo_hz
        gamma = np.atleast_1d(gaseous_attenuation_db_per_km(f/1e9, self.T_C, RH_percent))
        prx = self.Pt + self.Gt + self.Gr - fspl_scalar(f, d_m) - gamma*d_m/1000.0
        snr = 10**((prx - self.noise_power_dbm(B))/10.0)   # per-Hz SNR is flat-PSD ratio
        return float(np.trapezoid(np.log2(1 + snr), f)) if hasattr(np, 'trapezoid') \
            else float(np.trapz(np.log2(1 + snr), f))


# IEEE 802.15.3d channel 69 (the full 69.12 GHz channel) and the 300 GHz-
# centred alternatives used for comparison in Fig. 8.
IEEE_CH69 = (252.72e9, 321.84e9)


def far_field_distance_m(gain_dbi, f_hz, efficiency=1.0):
    """Fraunhofer distance 2 D^2 / lambda of a circular aperture whose
    directivity is gain_dbi at aperture efficiency `efficiency`."""
    lam = C0/f_hz
    G = 10**(gain_dbi/10)
    D = lam/np.pi*np.sqrt(G/efficiency)
    return 2*D**2/lam, D


# ============================================================================
# 4. ABG MEASUREMENT-BASED PATH LOSS (ETSI GR THz 003 parameters)
#    synth_measurement_campaign() and fit_abg() are a self-check of the
#    fitting routine on model-generated data; they are NOT measurements and
#    are not used in any figure.
# ============================================================================
# Alpha-Beta-Gamma model:  PL = 10*alpha*log10(d/d0) + beta + 10*gamma*log10(f/f0) + X_sigma
# Parameters of ETSI GR THz 003 Table 9 (line-of-sight ABG models).
ABG_ENVIRONMENTS = {
    "Office":            dict(alpha=1.67, beta=16.1, gamma=2.87, sigma=2.12,
                              f_lo=86, f_hi=294, d_lo=1, d_hi=30),
    "Corridor":          dict(alpha=1.65, beta=16.4, gamma=2.79, sigma=1.95,
                              f_lo=86, f_hi=313, d_lo=1, d_hi=40),
    "Factory":           dict(alpha=1.89, beta=12.6, gamma=2.96, sigma=1.90,
                              f_lo=86, f_hi=305, d_lo=1, d_hi=35),
    "(Sub)urban street": dict(alpha=2.12, beta=25.8, gamma=2.20, sigma=1.63,
                              f_lo=86, f_hi=220, d_lo=5, d_hi=80),
}


def abg_pathloss(d_m, f_ghz, alpha, beta, gamma, f0_ghz=1.0, d0_m=1.0):
    """Deterministic ABG path loss [dB] (no shadow fading)."""
    return (10.0 * alpha * np.log10(d_m / d0_m)
            + beta
            + 10.0 * gamma * np.log10(f_ghz / f0_ghz))


def synth_measurement_campaign(env, n_points=140, rng=None):
    """Generate a synthetic measurement cloud for one environment.

    Draws random (distance, frequency) measurement points within the
    environment's measured ranges, evaluates the deterministic ABG model, and
    adds zero-mean Gaussian shadow fading X_sigma -> exactly how a real
    measurement campaign scatters around the fitted model.
    Returns (d, f, PL_measured).
    """
    if rng is None:
        rng = np.random.default_rng(0)
    p = ABG_ENVIRONMENTS[env]
    d = rng.uniform(p["d_lo"], p["d_hi"], n_points)
    f = rng.uniform(p["f_lo"], p["f_hi"], n_points)
    pl = abg_pathloss(d, f, p["alpha"], p["beta"], p["gamma"])
    pl += rng.normal(0.0, p["sigma"], n_points)       # shadow fading
    return d, f, pl


def fit_abg(d, f, pl, f0_ghz=1.0, d0_m=1.0):
    """Least-squares recovery of (alpha, beta, gamma) from measurements.

    Linear model:  PL = 10*alpha*log10(d) + beta + 10*gamma*log10(f)
    Demonstrates the simulator actually *fits* the data rather than echoing
    the table values.
    """
    A = np.column_stack([
        10.0 * np.log10(d / d0_m),
        np.ones_like(d),
        10.0 * np.log10(f / f0_ghz),
    ])
    coef, *_ = np.linalg.lstsq(A, pl, rcond=None)
    alpha, beta, gamma = coef
    resid = pl - A @ coef
    sigma = float(np.std(resid))
    return dict(alpha=float(alpha), beta=float(beta),
                gamma=float(gamma), sigma=sigma)

# ============================================================================
# 5. UNIFORM LINEAR ARRAY  (array factor, gain, squinting, misalignment)
# ============================================================================
class ULA:
    """Uniform linear array model.

    Element spacing is half-wavelength at the design (carrier) frequency.
    Phase shifters are set for a target steering angle at the carrier; when
    evaluated at other frequencies the beam 'squints' -> reproduced exactly
    by the physics, not assumed.
    """

    def __init__(self, N, fc_hz, d_spacing=None, steer_deg=0.0):
        self.N = N
        self.fc = fc_hz
        lam_c = C0 / fc_hz
        self.d = (lam_c / 2.0) if d_spacing is None else d_spacing
        self.steer = np.deg2rad(steer_deg)
        # analog phase weights fixed at carrier for the steering angle
        n = np.arange(N)
        self.phase_weights = np.exp(-1j * 2 * np.pi * self.d / lam_c
                                    * n * np.sin(self.steer))

    def array_factor(self, theta_rad, f_hz):
        """Complex array factor at angle theta and frequency f."""
        lam = C0 / f_hz
        n = np.arange(self.N)
        steering = np.exp(1j * 2 * np.pi * self.d / lam
                          * np.outer(np.sin(theta_rad), n))
        af = steering @ self.phase_weights
        return af

    def gain_dbi_boresight(self):
        """Ideal coherent array gain at carrier, boresight (10log10 N + element)."""
        return 10.0 * np.log10(self.N)

    def peak_gain_vs_freq(self, f_array_hz, scan_deg=None):
        """Peak realized array gain [dB rel. single element] vs frequency.

        Captures beam squinting: at off-carrier frequencies the main lobe
        shifts away from the intended angle, lowering the gain seen at the
        intended direction. We report the gain at the *intended* steering
        angle (what the receiver actually sees).
        """
        if scan_deg is None:
            scan = self.steer
        else:
            scan = np.deg2rad(scan_deg)
        gains = []
        for f in f_array_hz:
            af = self.array_factor(np.array([scan]), f)[0]
            g = 20.0 * np.log10(np.abs(af) / self.N + 1e-12)  # normalized
            gains.append(g + 20.0 * np.log10(self.N))         # back to dB scale
        return np.array(gains)


def stochastic_gain_loss(N, fc_hz, var_m2, link_dist_m=50.0,
                         n_mc=4000, base_gain_dbi=21.5, rng=None):
    """Monte-Carlo mean array gain under random pointing error.

    A lateral displacement with variance var_m2 at range link_dist_m maps to
    an angular pointing error sigma_theta = sqrt(var)/link_dist (small angle).
    For each Monte-Carlo trial we draw a Gaussian angular error and evaluate
    the ULA array-factor loss relative to boresight, then average.
    """
    if rng is None:
        rng = np.random.default_rng(1)
    if var_m2 <= 0:
        return base_gain_dbi
    sigma_theta = np.sqrt(var_m2) / link_dist_m            # rad (small angle)
    ula = ULA(N, fc_hz, steer_deg=0.0)
    theta_err = rng.normal(0.0, sigma_theta, n_mc)
    af = ula.array_factor(theta_err, fc_hz)
    rel_loss_db = 20.0 * np.log10(np.abs(af) / N + 1e-12)  # <=0
    mean_lin = np.mean(10.0 ** (rel_loss_db / 10.0))       # average in linear
    mean_loss_db = 10.0 * np.log10(mean_lin)
    return base_gain_dbi + mean_loss_db

# ---- planar arrays consistent with the link-budget gains --------------------
class UPA:
    """Square uniform planar array, lambda/2 spacing, element gain Ge [dBi].
    Gain = 10log10(N^2) + Ge (ideal aperture, no feed or scan loss).
    The pattern is the product of two ULA factors."""

    def __init__(self, N, fc_hz, Ge_dbi=5.0):
        self.N, self.fc, self.Ge = N, fc_hz, Ge_dbi
        self._ula = ULA(N, fc_hz)

    @property
    def gain_dbi(self):
        return 20*np.log10(self.N) + self.Ge

    def loss_db(self, th_az, th_el):
        a = np.abs(self._ula.array_factor(np.atleast_1d(th_az), self.fc))/self.N
        b = np.abs(self._ula.array_factor(np.atleast_1d(th_el), self.fc))/self.N
        return 20*np.log10(a*b + 1e-300)

    def hpbw_deg(self):
        """Full -3 dB beamwidth of one principal cut, by root bracketing
        between boresight and the first null (sin theta = 2/N)."""
        from scipy.optimize import brentq
        f = lambda th: 20*np.log10(np.abs(self._ula.array_factor(np.array([th]), self.fc)[0])/self.N) + 3.0
        th_null = np.arcsin(min(1.0, 2.0/self.N))
        hi = th_null*(1 - 1e-9)
        return 2*np.degrees(brentq(f, 0.0, hi, xtol=1e-12))


TX_ARRAY = dict(N=56, Ge_dbi=5.0)   # 10log10(56^2) + 5 = 39.96 dBi
RX_ARRAY = dict(N=10, Ge_dbi=5.0)   # 10log10(10^2) + 5 = 25.0 dBi


def pointing_loss_db(arr, model, sigma_theta_deg, n, rng):
    """Per-terminal pointing loss [dB, <= 0] for n trials.
    'sway'     : fixed links; per-axis Gaussian angular sway, sigma constant
                 with range (mast/rooftop motion).
    'tracking' : indoor/nomadic links under beam management, stationary
                 snapshot; per-axis error = codebook quantization, uniform
                 over +/- HPBW/4 (2x-oversampled codebook), plus Gaussian
                 tracking jitter with sigma = HPBW/10.  No motion, update
                 latency or re-acquisition is modelled.
    """
    if model == "sway":
        s = np.radians(sigma_theta_deg)
        e1, e2 = rng.normal(0, s, n), rng.normal(0, s, n)
    elif model == "tracking":
        hp = np.radians(arr.hpbw_deg()); q = hp/2.0
        e1 = rng.uniform(-q/2, q/2, n) + rng.normal(0, hp/10, n)
        e2 = rng.uniform(-q/2, q/2, n) + rng.normal(0, hp/10, n)
    elif model == "none":
        return np.zeros(n)
    else:
        raise ValueError(model)
    return arr.loss_db(e1, e2)


# ============================================================================
# 6. RF IMPAIRMENTS, OVERSAMPLED SC-FDE WAVEFORM AND RECEIVER  (v9)
# ============================================================================
# v9 rebuild (independent audit of v8):
#  * the transmit signal is an oversampled root-raised-cosine waveform
#    (roll-off 0.3, SPS samples per symbol); the PA, phase noise, I/Q
#    imbalance and frequency responses act on that waveform, so the PA sees
#    the inter-symbol envelope peaks; the receiver applies the matched RRC
#    filter and samples once per symbol;
#  * every block carries a real cyclic prefix of CP_LEN symbols;
#  * bits are mapped with explicit Gray (or optimised, for 8-APSK) labels and
#    bit errors are counted by Hamming distance; no SER/m shortcut and no
#    EVM-to-BER switch;
#  * the radiated power for a given input back-off is measured on the same
#    waveform and PA calibration (pa_output_power_db);
#  * receiver: MMSE regularisation N0/Es with N0 estimated from the pilot
#    blocks; the final complex gain and the LLR noise variance are estimated
#    from the embedded pilots, never from the payload.
#
# Chain (physical order):
#   bits -> labels -> symbols (+ pilots, + CP) -> RRC pulse shaping (SPS)
#   -> Tx I/Q imbalance -> LO phase noise -> PA linear frequency response
#   -> PA compression (Saleh AM-AM/AM-PM) -> Rx mixer frequency response
#   -> AWGN -> matched RRC -> symbol sampling -> remove CP -> receiver
#
# SNR convention: snr_db is Es/N0 at the receiver, with Es the received
# energy per symbol (total received power / R_s) and N0 = k T0 F.  This is
# the quantity the link budget computes as P_rx - 10log10(k T0 F R_s).

import scipy.fft as sp_fft

SPS            = 4       # samples per symbol of the simulated waveform
RRC_BETA       = 0.3     # roll-off (Table 7)
RRC_SPAN       = 24      # filter span in symbols
BLOCK_LEN      = 512     # symbols per SC-FDE block
CP_LEN         = 32      # cyclic prefix, symbols (> RRC span/2 + memory)
N_PILOT_BLOCKS = 4       # training blocks per frame (channel estimation)
PILOT_SPACING  = 16      # one embedded pilot every 16 symbols in data blocks
CHEST_BINS     = 15      # circular frequency smoothing of the channel estimate
ND_OPERATIONAL = 192     # data blocks per frame of the operational frame

IMP = dict(
    iq_amp_db=1.0, iq_ph_deg=4.0,                 # Tx I/Q imbalance
    pa_ripple_db=6.0, pa_ripple_period_hz=4e9,    # PA gain ripple (p-p)
    mix_ripple_db=3.0, mix_ripple_period_hz=8e9,  # mixer gain ripple (p-p)
    ibo_db=6.0,                                   # PA input back-off (Saleh)
    pn_dbc_hz=-85.0,                              # PLL plateau L(f)
    pn_pll_bw_hz=1e6, pn_floor_dbc_hz=-140.0,     # loop bandwidth, floor
)


def ripple_phases_for(k):
    """Stratified (Kronecker / R2 low-discrepancy) PA and mixer ripple phases
    for frame k. The ripple phase fixes where the channel sits on the
    hardware ripple; frames sweep it evenly so that every measurement
    averages over the same ensemble of ripple placements."""
    a1, a2 = 0.7548776662466927, 0.5698402909980532          # R2 sequence
    return (2*np.pi*((0.5 + a1*k) % 1.0), 2*np.pi*((0.5 + a2*k) % 1.0))


def rs_words_per_frame(mod, n_data_blocks=None):
    """Complete RS(255,239) words carried by one frame (words are packed
    within a frame; leftover channel bits carry no information)."""
    n = ND_OPERATIONAL if n_data_blocks is None else n_data_blocks
    return data_bits_per_frame(mod, n)//(8*255)


def frame_duration_s(symrate_hz, n_data_blocks=None):
    n = ND_OPERATIONAL if n_data_blocks is None else n_data_blocks
    return (n + N_PILOT_BLOCKS)*(BLOCK_LEN + CP_LEN)/symrate_hz


def frame_efficiency(n_data_blocks=ND_OPERATIONAL):
    """Fraction of channel symbols that carry payload:
    data blocks / all blocks x (1 - 1/PILOT_SPACING) x L/(L+CP)."""
    return (n_data_blocks/(n_data_blocks + N_PILOT_BLOCKS)
            * (1 - 1/PILOT_SPACING) * BLOCK_LEN/(BLOCK_LEN + CP_LEN))


# --- constellations with bit labels -----------------------------------------
def _gray(n):
    return np.array([i ^ (i >> 1) for i in range(n)])


def _int_to_bits(v, m):
    return ((np.asarray(v)[:, None] >> np.arange(m - 1, -1, -1)) & 1).astype(np.uint8)


def _apsk_points():
    inner = 1.0*np.exp(1j*(np.pi/4 + np.pi*np.arange(2)))
    outer = 2.3*np.exp(1j*(np.pi/6*(2*np.arange(6))))
    pts = np.concatenate([inner, outer])
    return pts/np.sqrt(np.mean(np.abs(pts)**2))


def _best_labels(pts, m, es_n0_db=12.0):
    """Exhaustive search over all labelings for the one that minimises the
    pairwise-error union bound sum_ij Hamming(i,j) Q(d_ij / sqrt(2 N0))."""
    from itertools import permutations
    from scipy.special import erfc
    M = len(pts)
    n0 = 10**(-es_n0_db/10)
    d = np.abs(pts[:, None] - pts[None, :])
    w = 0.5*erfc(d/np.sqrt(4*n0)); np.fill_diagonal(w, 0)
    ham = np.array([[bin(a ^ b).count('1') for b in range(M)] for a in range(M)])
    perms = np.array(list(permutations(range(M))), dtype=np.int16)
    best, cost = None, np.inf
    for k in range(0, len(perms), 4096):
        P = perms[k:k+4096]                      # P[p, i] = label of point i
        c = np.einsum('ij,pij->p', w, ham[P[:, :, None], P[:, None, :]])
        j = int(np.argmin(c))
        if c[j] < cost:
            cost, best = c[j], P[j].copy()
    return best.astype(int)


_CONST = {}


def constellation(mod):
    """(points, labels, bits/symbol). points are unit average energy;
    labels[i] is the integer bit label of points[i]."""
    mod = mod.upper()
    if mod in _CONST:
        return _CONST[mod]
    if mod == "QPSK":
        pts = np.array([1+1j, -1+1j, 1-1j, -1-1j])/np.sqrt(2); m = 2
        lab = np.array([0b00, 0b10, 0b01, 0b11])          # b0: I sign, b1: Q sign
    elif mod == "8-PSK":
        m = 3; k = np.arange(8)
        pts = np.exp(1j*2*np.pi*k/8); lab = _gray(8)
    elif mod == "8-APSK":
        m = 3; pts = _apsk_points(); lab = _best_labels(pts, 3)
    elif mod in ("16-QAM", "64-QAM"):
        M = 16 if mod == "16-QAM" else 64; m = int(np.log2(M)); s = int(np.sqrt(M))
        lv = np.arange(-(s - 1), s, 2); g = _gray(s); h = m//2
        pts, lab = [], []
        for iy in range(s):
            for ix in range(s):
                pts.append(lv[ix] + 1j*lv[iy]); lab.append((g[ix] << h) | g[iy])
        pts = np.array(pts); pts = pts/np.sqrt(np.mean(np.abs(pts)**2)); lab = np.array(lab)
    else:
        raise ValueError(mod)
    order = np.argsort(lab)                     # index by label
    out = (pts[order], np.arange(len(pts)), m)
    _CONST[mod] = out
    return out


def min_distance(mod):
    pts, _, _ = constellation(mod)
    d = np.abs(pts[:, None] - pts[None, :]); np.fill_diagonal(d, np.inf)
    return float(d.min())


def bits_to_symbols(bits, mod):
    pts, _, m = constellation(mod)
    b = np.asarray(bits, np.uint8).reshape(-1, m)
    idx = b.dot(1 << np.arange(m - 1, -1, -1))
    return pts[idx], idx


def detect(z, mod, chunk=65536):
    """Minimum-distance decisions -> (label index, bits)."""
    pts, _, m = constellation(mod)
    out = np.empty(len(z), int)
    for s in range(0, len(z), chunk):
        out[s:s+chunk] = np.argmin(np.abs(z[s:s+chunk, None] - pts[None, :]), axis=1)
    return out, _int_to_bits(out, m)


def llr_maxlog(z, mod, sigma2, chunk=32768):
    """Max-log bit LLRs, log P(b=0)/P(b=1), for complex noise variance sigma2."""
    pts, _, m = constellation(mod)
    bm = _int_to_bits(np.arange(len(pts)), m).astype(bool)
    out = np.empty((len(z), m))
    for s in range(0, len(z), chunk):
        d = np.abs(z[s:s+chunk, None] - pts[None, :])**2/sigma2
        for k in range(m):
            out[s:s+chunk, k] = d[:, bm[:, k]].min(1) - d[:, ~bm[:, k]].min(1)
    return out.ravel()


# --- pulse shaping -----------------------------------------------------------
def rrc_taps(beta=RRC_BETA, sps=SPS, span=RRC_SPAN):
    t = np.arange(-span*sps//2, span*sps//2 + 1)/sps
    h = np.zeros_like(t)
    for i, ti in enumerate(t):
        if abs(ti) < 1e-12:
            h[i] = 1 - beta + 4*beta/np.pi
        elif abs(abs(4*beta*ti) - 1) < 1e-9:
            h[i] = beta/np.sqrt(2)*((1 + 2/np.pi)*np.sin(np.pi/(4*beta))
                                    + (1 - 2/np.pi)*np.cos(np.pi/(4*beta)))
        else:
            h[i] = (np.sin(np.pi*ti*(1 - beta)) + 4*beta*ti*np.cos(np.pi*ti*(1 + beta))) \
                / (np.pi*ti*(1 - (4*beta*ti)**2))
    return h/np.sqrt(np.sum(h**2))


_RRC = rrc_taps()


def shape(symbols):
    """Symbols -> oversampled waveform (unit symbol energy -> mean power 1/SPS... rescaled to 1)."""
    from scipy.signal import oaconvolve
    up = np.zeros(len(symbols)*SPS, complex); up[::SPS] = symbols
    return oaconvolve(up, _RRC)*np.sqrt(SPS)


def matched(y, n_sym):
    from scipy.signal import oaconvolve
    r = oaconvolve(y, _RRC)/np.sqrt(SPS)
    d = len(_RRC) - 1                          # total delay of Tx+Rx filters
    return r[d:d + n_sym*SPS:SPS]


# --- impairment blocks -------------------------------------------------------
def iq_coefficients(amp_db, phase_deg):
    g = 10**(amp_db/20.0); ph = np.deg2rad(phase_deg)
    return 0.5*(1 + g*np.exp(-1j*ph)), 0.5*(1 - g*np.exp(1j*ph))


def image_rejection_db(amp_db=1.0, phase_deg=4.0):
    mu, nu = iq_coefficients(amp_db, phase_deg)
    return 20*np.log10(abs(mu)/abs(nu))


def ripple_response(f_hz, ripple_db, period_hz, phase):
    return 10**((ripple_db/2.0)*np.sin(2*np.pi*f_hz/period_hz + phase)/20.0)


def saleh(x, ibo_db, ref_power=None):
    """Saleh AM-AM/AM-PM; input normalised so that mean power sits ibo_db below
    the saturation input (r = 1). Output in units of the saturated output
    amplitude (max |out| = 1)."""
    p = np.mean(np.abs(x)**2) if ref_power is None else ref_power
    r = np.abs(x)*10**(-ibo_db/20.0)/np.sqrt(p)
    return (2*r/(1 + r**2))*np.exp(1j*(np.angle(x) + (np.pi/3)*r**2/(1 + r**2)))


def phase_noise_psd(f_hz, pn_dbc_hz=-85.0, pll_bw_hz=1e6, floor_dbc_hz=-140.0):
    """Two-sided phase PSD [rad^2/Hz] = L(f) (small-angle SSB convention)."""
    L0 = 10**(pn_dbc_hz/10.0); Lf = 10**(floor_dbc_hz/10.0)
    f = np.abs(f_hz)
    return np.maximum(np.where(f <= pll_bw_hz, L0, L0*(pll_bw_hz/np.maximum(f, 1.0))**2), Lf)


def phase_noise_rms_deg(bw_hz, pn_dbc_hz=None, pll_bw_hz=None, floor_dbc_hz=None):
    """RMS phase integrated over +/- bw_hz/2."""
    p = IMP
    f = np.linspace(-bw_hz/2, bw_hz/2, 400001)
    s = phase_noise_psd(f, pn_dbc_hz or p['pn_dbc_hz'], pll_bw_hz or p['pn_pll_bw_hz'],
                        floor_dbc_hz or p['pn_floor_dbc_hz'])
    return float(np.degrees(np.sqrt(np.sum(s)*(f[1] - f[0]))))


def gen_phase_noise(n, fs_hz, rng, pn_dbc_hz, pll_bw_hz, floor_dbc_hz):
    nfft = int(2**np.ceil(np.log2(n)))
    f = np.fft.fftfreq(nfft, d=1.0/fs_hz)
    S = phase_noise_psd(f, pn_dbc_hz, pll_bw_hz, floor_dbc_hz)
    W = np.fft.fft(rng.normal(size=nfft))
    return np.real(np.fft.ifft(W*np.sqrt(S*fs_hz)))[:n]


def measure_evm_db(rx, ref):
    return 10.0*np.log10(np.mean(np.abs(rx - ref)**2)/np.mean(np.abs(ref)**2) + 1e-15)


# --- PA output power on the actual waveform ----------------------------------
_POUT_CACHE = {}
PA_CAL_FRAMES, PA_CAL_BLOCKS = 8, 48


def pa_calibration(mod, ibo_db, symrate_hz):
    """PA output statistics measured on the TRANSMITTED FRAMES (training
    blocks, embedded pilots, CP, I/Q imbalance, phase noise and PA gain
    ripple before the PA), averaged over PA_CAL_FRAMES frames with the
    stratified ripple placements.  Returns (mean output power, mean output
    envelope) in units of the saturated output (Saleh: max |out| = 1)."""
    key = (mod, float(ibo_db), float(symrate_hz), PA_CAL_FRAMES, PA_CAL_BLOCKS,
           tuple(sorted(IMP.items())))
    if key not in _POUT_CACHE:
        p = dict(IMP); p['ibo_db'] = float(ibo_db)
        P = []; A = []
        for k in range(PA_CAL_FRAMES):
            rng = np.random.default_rng([7, k])
            fr = build_frame(mod, PA_CAL_BLOCKS, rng)
            _, _, _, pa = transmit(fr, symrate_hz, "all", rng, p, ripple_phases_for(k))
            P.append(pa['p_out']); A.append(pa['a_out'])
        _POUT_CACHE[key] = (float(np.mean(P)), float(np.mean(A)))
    return _POUT_CACHE[key]


def pa_output_power_db(mod, ibo_db, symrate_hz=2e9):
    """Mean PA output power [dB relative to saturated output] of the framed
    waveform (output back-off OBO = -pa_output_power_db)."""
    return 10*np.log10(pa_calibration(mod, ibo_db, symrate_hz)[0])


def tx_power_offset_db(mod, ibo_db, symrate_hz=2e9, ref_mod="QPSK", ref_ibo_db=6.0):
    """Radiated power relative to the calibration point. The PA saturation is
    fixed so that the framed QPSK waveform at 6 dB IBO radiates the link-budget
    Pt at the same symbol rate; every other mode radiates Pt + this offset."""
    return pa_output_power_db(mod, ibo_db, symrate_hz) - pa_output_power_db(ref_mod, ref_ibo_db, symrate_hz)


def pa_dc_ratio(mod, ibo_db, symrate_hz=2e9, ref_mod="QPSK", ref_ibo_db=6.0):
    """PA DC power relative to the calibration point under a class-B-like
    supply model: DC current proportional to the RF output envelope, so
    P_DC is proportional to the mean output envelope E|a_out|."""
    return pa_calibration(mod, ibo_db, symrate_hz)[1]/pa_calibration(ref_mod, ref_ibo_db, symrate_hz)[1]


# --- the link ----------------------------------------------------------------
IMPAIRMENT_SETS = ("none", "awgn", "pa_freq", "pa_comp", "mixer", "iq", "phase", "all")


def build_frame(mod, n_data_blocks, rng, data_bits=None):
    """Symbol frame (without CP) and bookkeeping. Pilot blocks and embedded
    pilots are QPSK. Returns dict with tx symbols, pilot mask, data bits."""
    pts, _, m = constellation(mod)
    qp, _, _ = constellation("QPSK")
    L = BLOCK_LEN; nb = N_PILOT_BLOCKS + n_data_blocks
    emb = np.zeros(L, bool); emb[::PILOT_SPACING] = True
    pil = np.zeros((nb, L), bool); pil[:N_PILOT_BLOCKS] = True; pil[N_PILOT_BLOCKS:, emb] = True
    pil = pil.ravel()
    n_data = int((~pil).sum())
    if data_bits is None:
        data_bits = rng.integers(0, 2, n_data*m, dtype=np.uint8)
    assert len(data_bits) == n_data*m
    tx = np.empty(nb*L, complex)
    tx[pil] = qp[rng.integers(0, 4, int(pil.sum()))]
    tx[~pil], _ = bits_to_symbols(data_bits, mod)
    return dict(tx=tx, pil=pil, bits=np.asarray(data_bits, np.uint8), nb=nb, m=m)


def data_bits_per_frame(mod, n_data_blocks):
    m = constellation(mod)[2]
    return n_data_blocks*(BLOCK_LEN - BLOCK_LEN//PILOT_SPACING)*m


def transmit(fr, symrate_hz, impairments, rng, p, ripple_phases=None):
    """Frame -> impaired waveform at the receiver input (before noise)."""
    L, nb = BLOCK_LEN, fr['nb']
    blk = fr['tx'].reshape(nb, L)
    s = np.concatenate([blk[:, -CP_LEN:], blk], axis=1).ravel()      # add CP
    g = RRC_SPAN                                                     # guard symbols
    s = np.concatenate([np.zeros(g, complex), s, np.zeros(g, complex)])
    x = shape(s)
    use = lambda k: impairments == k or impairments == "all"
    fs = symrate_hz*SPS
    dly = (len(_RRC) - 1)//2
    act = slice(g*SPS + dly, (len(s) - g)*SPS + dly)                # active part
    if use("iq"):
        mu, nu = iq_coefficients(p['iq_amp_db'], p['iq_ph_deg'])
        x = mu*x + nu*np.conj(x)
    if use("phase"):
        x = x*np.exp(1j*gen_phase_noise(len(x), fs, rng, p['pn_dbc_hz'],
                                        p['pn_pll_bw_hz'], p['pn_floor_dbc_hz']))
    nx = len(x); nf = sp_fft.next_fast_len(nx)
    f = np.fft.fftfreq(nf, d=1.0/fs)
    ph_pa, ph_mx = rng.uniform(0, 2*np.pi, 2)
    if ripple_phases is not None:
        ph_pa, ph_mx = ripple_phases
    filt = lambda v, H: sp_fft.ifft(sp_fft.fft(v, nf)*H)[:nx]
    if use("pa_freq"):
        x = filt(x, ripple_response(f, p['pa_ripple_db'], p['pa_ripple_period_hz'], ph_pa))
    if use("pa_comp"):
        x = saleh(x, p['ibo_db'], ref_power=np.mean(np.abs(x[act])**2))
    pa = dict(p_out=float(np.mean(np.abs(x[act])**2)), a_out=float(np.mean(np.abs(x[act]))))
    if use("mixer"):
        x = filt(x, ripple_response(f, p['mix_ripple_db'], p['mix_ripple_period_hz'], ph_mx))
    return x, act, len(s), pa


def _phase_track(z, tx, pil, symrate_hz, p, n0):
    """Pilot-aided phase estimate for every symbol. Pilot observations
    c_k = z_k conj(t_k) are taken on the 1-in-PILOT_SPACING grid (the dense
    training blocks are averaged over PILOT_SPACING symbols onto the same
    grid) and smoothed with the Wiener filter S/(S + N) designed from the
    specified PLL phase-noise mask S(f) and the pilot-estimated noise N0.
    Returns the phase in radians at every symbol position."""
    L = BLOCK_LEN; n = len(z); nb = n//L
    c = (z*np.conj(tx)).reshape(nb, L)
    c[N_PILOT_BLOCKS:, :] = np.where(pil.reshape(nb, L)[N_PILOT_BLOCKS:], c[N_PILOT_BLOCKS:], 0)
    obs = c.reshape(nb, L//PILOT_SPACING, PILOT_SPACING)
    cnt = np.where(np.arange(nb)[:, None] < N_PILOT_BLOCKS, PILOT_SPACING, 1)
    obs = obs.sum(axis=2)/cnt                                   # (nb, L/16)
    pos = (np.arange(nb)[:, None]*L + np.arange(0, L, PILOT_SPACING)[None, :]
           + np.where(np.arange(nb)[:, None] < N_PILOT_BLOCKS, (PILOT_SPACING - 1)/2, 0))
    obs, pos = obs.ravel(), pos.ravel()
    tpos = pos + (pos//L)*CP_LEN                                # true time, symbols
    g2 = np.mean(np.abs(obs))**2
    K = len(obs); Tp = PILOT_SPACING/symrate_hz
    f = np.fft.fftfreq(K, d=Tp)
    S = phase_noise_psd(f, p['pn_dbc_hz'], p['pn_pll_bw_hz'], p['pn_floor_dbc_hz'])
    W = S/(S + (n0/(2*g2))*Tp); W[0] = 1.0
    sm = np.fft.ifft(np.fft.fft(obs)*W)
    t_all = np.arange(n) + (np.arange(n)//L)*CP_LEN
    return np.interp(t_all, tpos, np.unwrap(np.angle(sm)))


def receive(y, n_sym, fr, mod, compensate=True, symrate_hz=1.66e9, p=IMP):
    """Matched filter, sampling, CP removal and the pilot-based receiver.
    Returns equalised data symbols z (scaled to the constellation) and the
    pilot-estimated noise variance sigma2."""
    L, nb, pil, tx = BLOCK_LEN, fr['nb'], fr['pil'], fr['tx']
    r = matched(y, n_sym)[RRC_SPAN:-RRC_SPAN]
    r = r.reshape(nb, L + CP_LEN)[:, CP_LEN:]                       # drop CP
    if compensate:
        Y = np.fft.fft(r, axis=1)
        Xp = np.fft.fft(tx.reshape(nb, L)[:N_PILOT_BLOCKS], axis=1)
        Yp = Y[:N_PILOT_BLOCKS].copy()
        for i in range(1, N_PILOT_BLOCKS):                          # common phase
            c = np.sum(Yp[i]*np.conj(Xp[i])*np.conj(Yp[0]*np.conj(Xp[0])))
            Yp[i] *= np.exp(-1j*np.angle(c))
        H = np.sum(Yp*np.conj(Xp), axis=0)/np.sum(np.abs(Xp)**2, axis=0)
        w = CHEST_BINS//2                                           # circular smoothing
        Hp = np.concatenate([H[-w:], H, H[:w]])
        cs = np.concatenate([[0], np.cumsum(Hp)])
        H = (cs[CHEST_BINS:] - cs[:-CHEST_BINS])/CHEST_BINS
        # N0 (per symbol, same scale as E|x|^2 = 1) from the pilot residual
        n0 = np.mean(np.abs(Yp - H*Xp)**2)/L
        n0 = n0/(1 - 1/(N_PILOT_BLOCKS*CHEST_BINS))
        G = np.conj(H)/(np.abs(H)**2 + n0)                         # MMSE, N0/Es
        z = np.fft.ifft(Y*G, axis=1).ravel()
        n0z = n0*np.mean(np.abs(G)**2)                              # noise after FDE
        pidx = np.flatnonzero(pil)
        A = np.column_stack([tx[pidx], np.conj(tx[pidx])])
        zc = z
        for _ in range(2):                                          # phase + WL-I/Q
            ph = _phase_track(zc, tx, pil, symrate_hz, p, n0z)
            zr = z*np.exp(-1j*ph)
            mu, nu = np.linalg.lstsq(A, zr[pidx], rcond=None)[0]
            zc = (np.conj(mu)*zr - nu*np.conj(zr))/(abs(mu)**2 - abs(nu)**2)
            zc = zc*np.exp(1j*ph)
        z = zc*np.exp(-1j*ph)
    else:
        z = r.ravel()
    # final complex gain and noise variance from the embedded pilots only
    ep = pil.copy(); ep[:N_PILOT_BLOCKS*L] = False
    g = np.sum(z[ep]*np.conj(tx[ep]))/np.sum(np.abs(tx[ep])**2)
    z = z/g
    sigma2 = float(np.mean(np.abs(z[ep] - tx[ep])**2))
    return z[~pil], sigma2


def run_link(mod, snr_db, symrate_hz=1.66e9, impairments="all", compensate=True,
             n_data_blocks=48, rng=None, data_bits=None, want_llr=False, ripple_phases=None,
             **over):
    """One frame through the full chain. snr_db = Es/N0 at the receiver
    (None = noiseless). Returns a dict of counts and measurements."""
    p = dict(IMP); p.update(over)
    rng = np.random.default_rng() if rng is None else rng
    fr = build_frame(mod, n_data_blocks, rng, data_bits)
    x, act, n_sym, pa = transmit(fr, symrate_hz, impairments, rng, p, ripple_phases)
    if impairments != "none" and snr_db is not None:
        ps = np.mean(np.abs(x[act])**2)
        s2 = ps*SPS/10**(snr_db/10.0)
        x = x + np.sqrt(s2/2)*(rng.normal(size=len(x)) + 1j*rng.normal(size=len(x)))
    z, sigma2 = receive(x, n_sym, fr, mod, compensate, symrate_hz, p)
    td = fr['tx'][~fr['pil']]
    det, hb = detect(z, mod)
    nerr = int(np.count_nonzero(hb.ravel() != fr['bits']))
    out = dict(nbits=len(fr['bits']), nerr=nerr, evm_db=measure_evm_db(z, td), pa=pa,
               nsym=len(td), nserr=int(np.count_nonzero(det != bits_to_symbols(fr['bits'], mod)[1])),
               sigma2=sigma2, hard=hb.ravel())
    if want_llr:
        out['llr'] = llr_maxlog(z, mod, sigma2)
    return out


# --- Table 7 link: SNR from the stated parameters ----------------------------
TABLE7 = dict(pt_dbm=12.0, channel_gain_db=-58.4, nf_db=10.0, T_K=290.0,
              ref_symrate_hz=1.66e9)   # 2.16 GHz channel / (1 + 0.3)


def table7_snr_db(symrate_hz, **kw):
    """Es/N0 [dB] of the Table 7 link at symbol rate R_s (noise in R_s)."""
    p = dict(TABLE7); p.update(kw)
    prx = p['pt_dbm'] + p['channel_gain_db']
    return prx - (10*np.log10(KB*p['T_K']*symrate_hz/1e-3) + p['nf_db'])


# ============================================================================
# 7. FORWARD ERROR CORRECTION  (v9)
# ============================================================================
# RS(255,239) over GF(256), t = 8: author-selected outer code for the
#   deployment analyses (not the IEEE 802.15.3d THz-SC code). Two tools:
#   * rs_post_ber_iid(p): closed form for independent bit errors after a
#     bit interleaver; failed words are passed through, miscorrection
#     neglected:  BER_out = p * P[Bin(254, q) >= 8],  q = 1 - (1-p)^8;
#   * rs_decode_frame(): real encoding/decoding (reedsolo) of systematic
#     codewords through the waveform link, with a seeded bit interleaver
#     over the frame; counts information-bit errors and flagged words.
# QC-LDPC (1440,1056), rate 11/15: same length and rate as the IEEE
#   802.15.3d THz-SC rate-11/15 mode, but an author-constructed
#   quasi-cyclic matrix (circulant 96, base 4 x 15, column weight 3,
#   no 4-cycles); it is NOT the matrix of the standard. Normalised min-sum.
from math import comb
from scipy.stats import binom, beta as _beta

RS_N, RS_K, RS_T = 255, 239, 8


def rs_post_ber_iid(p):
    p = np.clip(np.asarray(p, float), 0.0, 0.5)
    q = 1.0 - (1.0 - p)**8
    return p*binom.sf(RS_T - 1, RS_N - 1, q)          # P[Bin(254,q) >= 8]


def rs_fer_iid(p):
    q = 1.0 - (1.0 - np.clip(np.asarray(p, float), 0, 0.5))**8
    return binom.sf(RS_T, RS_N, q)                     # P[Bin(255,q) >= 9]


def rs_raw_ber_for_target(target=1e-6):
    """Raw (pre-decoding) BER p* at which rs_post_ber_iid(p*) = target."""
    from scipy.optimize import brentq
    return 10**brentq(lambda lp: np.log10(rs_post_ber_iid(10**lp)) - np.log10(target), -6, -1.0)


def clopper_pearson(k, n, conf=0.95):
    """Exact two-sided binomial interval for k successes in n trials."""
    a = 1 - conf
    lo = 0.0 if k == 0 else float(_beta.ppf(a/2, k, n - k + 1))
    hi = 1.0 if k == n else float(_beta.ppf(1 - a/2, k + 1, n - k))
    return lo, hi


# --- real RS(255,239) through the link --------------------------------------
_RSC = None


def _rs():
    global _RSC
    if _RSC is None:
        import reedsolo
        _RSC = reedsolo.RSCodec(RS_N - RS_K, nsize=RS_N)
    return _RSC


def rs_frame_model(raw_err, raw_bits):
    """Frame-conditional iid model: the interleaver makes errors independent
    WITHIN a frame, but the raw BER varies from frame to frame (ripple
    placement, phase-noise record), and RS failures are dominated by the
    worse frames.  Post-decoding BER and word-error rate are therefore the
    averages over frames of the iid expressions at each frame's own BER."""
    p = np.asarray(raw_err, float)/np.asarray(raw_bits, float)
    return float(np.mean(rs_post_ber_iid(p))), float(np.mean(rs_fer_iid(p)))


def rs_decode_frame(mod, snr_db, symrate_hz, n_data_blocks=ND_OPERATIONAL, seed=0, frame_index=None,
                    **over):
    """One frame of real RS(255,239) codewords through run_link().
    Returns counts: info bits, info-bit errors (failed words passed through,
    systematic part), codewords, flagged (decoder failure) words, undetected
    wrong words, raw channel-bit errors."""
    import reedsolo
    rng = np.random.default_rng(seed)
    nbits = data_bits_per_frame(mod, n_data_blocks)
    ncw = nbits//(8*RS_N)
    info = rng.integers(0, 256, (ncw, RS_K), dtype=np.uint8)
    rs = _rs()
    cw = np.array([np.frombuffer(bytes(rs.encode(bytearray(r))), np.uint8) for r in info])
    coded = np.unpackbits(cw.ravel())
    pad = rng.integers(0, 2, nbits - len(coded), dtype=np.uint8)
    seq = np.concatenate([coded, pad])
    perm = rng.permutation(nbits)
    chan = np.empty_like(seq); chan[perm] = seq                     # interleave
    o = run_link(mod, snr_db, symrate_hz, "all", True, n_data_blocks,
                 np.random.default_rng(seed + 7919), chan,
                 ripple_phases=None if frame_index is None else ripple_phases_for(frame_index), **over)
    rx = o['hard'][perm][:len(coded)]                               # de-interleave
    rxb = np.packbits(rx).reshape(ncw, RS_N)
    ierr = flagged = wrong = bad = 0
    for i in range(ncw):
        if np.array_equal(rxb[i], cw[i]):
            continue
        failed = False
        try:
            dec = np.frombuffer(bytes(rs.decode(bytearray(rxb[i]))[0]), np.uint8)
        except reedsolo.ReedSolomonError:
            flagged += 1; failed = True
            dec = rxb[i][:RS_K]
        e = int(np.unpackbits(dec ^ info[i]).sum())
        if e and not failed:
            wrong += 1                                  # miscorrection
        bad += int(e > 0)
        ierr += e
    return dict(info_bits=ncw*RS_K*8, info_err=ierr, words=ncw, flagged=flagged, miscorrected=wrong,
                err_frames=int(ierr > 0), err_words=bad,
                raw_bits=len(coded), raw_err=int(np.count_nonzero(rx != coded)))


# --- QC-LDPC (1440,1056) ------------------------------------------------------
LDPC_Z, LDPC_MB, LDPC_NB = 96, 4, 15


def _qc_base(seed=2027):
    """Base matrix (-1 = zero block) with column weight 3 and shifts chosen
    so that no 4-cycle exists."""
    rng = np.random.default_rng(seed)
    Z, mb, nbk = LDPC_Z, LDPC_MB, LDPC_NB
    for _ in range(20000):
        B = -np.ones((mb, nbk), int)
        for j in range(nbk):
            rows = np.delete(np.arange(mb), j % mb)           # balanced weights
            B[rows, j] = rng.integers(0, Z, 3)
        ok = True
        for j1 in range(nbk):
            for j2 in range(j1 + 1, nbk):
                r = np.flatnonzero((B[:, j1] >= 0) & (B[:, j2] >= 0))
                for a in range(len(r)):
                    for b in range(a + 1, len(r)):
                        i1, i2 = r[a], r[b]
                        if (B[i1, j1] - B[i1, j2] + B[i2, j2] - B[i2, j1]) % Z == 0:
                            ok = False; break
                    if not ok: break
                if not ok: break
            if not ok: break
        if ok:
            return B
    raise RuntimeError("no 4-cycle-free base found")


def _expand(B):
    Z = LDPC_Z
    H = np.zeros((B.shape[0]*Z, B.shape[1]*Z), np.uint8)
    I = np.eye(Z, dtype=np.uint8)
    for i in range(B.shape[0]):
        for j in range(B.shape[1]):
            if B[i, j] >= 0:
                H[i*Z:(i+1)*Z, j*Z:(j+1)*Z] = np.roll(I, B[i, j], axis=1)
    return H


def _gf2_systematic(H):
    """Column permutation and parity map so that codeword = [info, P info]."""
    H = H.copy().astype(bool); m, n = H.shape
    cols = list(range(n)); piv = []
    r = 0
    for c in range(n - 1, -1, -1):                      # pivot from the right
        rows = np.flatnonzero(H[r:, c]) + r if r < m else []
        if len(rows) == 0:
            continue
        p_ = rows[0]
        if p_ != r:
            H[[r, p_]] = H[[p_, r]]
        mask = H[:, c].copy(); mask[r] = False
        H[mask] ^= H[r]
        piv.append(c); r += 1
        if r == m:
            break
    rank = r
    info_cols = [c for c in range(n) if c not in piv]
    # rows 0..rank-1: H[i, piv[i]] = 1 and zero elsewhere in pivot columns
    P = H[:rank][:, info_cols].astype(np.uint8)        # parity_i = sum P[i] info
    return np.array(info_cols), np.array(piv), P, rank


class QCLDPC:
    def __init__(self, seed=2027):
        self.B = _qc_base(seed)
        self.H = _expand(self.B)
        self.m, self.n = self.H.shape
        self.info_cols, self.par_cols, self.P, self.rank = _gf2_systematic(self.H)
        self.k = self.n - self.rank
        # edge structures for the decoder
        rows, cols = np.nonzero(self.H)
        dc = np.bincount(rows, minlength=self.m); self.dcmax = int(dc.max())
        self.chk = -np.ones((self.m, self.dcmax), int)
        slot = np.zeros(self.m, int)
        edge_of = {}
        for e, (r, c) in enumerate(zip(rows, cols)):
            self.chk[r, slot[r]] = c; edge_of[(r, c)] = r*self.dcmax + slot[r]; slot[r] += 1
        self.var_edges = np.zeros((self.n, 3), int)
        vs = np.zeros(self.n, int)
        for (r, c), e in edge_of.items():
            self.var_edges[c, vs[c]] = e; vs[c] += 1
        self.pad = self.chk < 0

    def encode(self, info):
        info = np.atleast_2d(info).astype(np.uint8)
        cw = np.zeros((info.shape[0], self.n), np.uint8)
        cw[:, self.info_cols] = info
        cw[:, self.par_cols] = (info.astype(np.int32) @ self.P.T.astype(np.int32)) & 1
        return cw

    def decode(self, llr, iters=50, alpha=0.75):
        """Normalised min-sum, flooding schedule. llr: (B, n), LLR = log P0/P1."""
        llr = np.atleast_2d(llr).astype(float)
        Bn = llr.shape[0]
        R = np.zeros((Bn, self.m*self.dcmax))
        idx = np.where(self.pad, 0, self.chk)
        hard = (llr < 0).astype(np.uint8)
        for it in range(iters):
            tot = llr + R[:, self.var_edges].sum(-1)
            hard = (tot < 0).astype(np.uint8)
            syn = (hard[:, idx] & ~self.pad).sum(-1) & 1
            if not syn.any():
                break
            Q = tot[:, idx] - R.reshape(Bn, self.m, self.dcmax)
            Q = np.where(self.pad, 1e9, Q)
            s = np.where(Q < 0, -1.0, 1.0); a = np.abs(Q)
            sp = np.prod(s, axis=-1, keepdims=True)
            i1 = np.argmin(a, axis=-1)
            m1 = np.take_along_axis(a, i1[..., None], -1)
            a2 = a.copy(); np.put_along_axis(a2, i1[..., None], np.inf, -1)
            m2 = a2.min(-1, keepdims=True)
            mag = np.where(np.arange(self.dcmax) == i1[..., None], m2, m1)
            Rn = alpha*sp*s*mag
            R = np.where(self.pad, 0.0, Rn).reshape(Bn, -1)
        return hard, it + 1


_LDPC = None


def ldpc():
    global _LDPC
    if _LDPC is None:
        _LDPC = QCLDPC()
    return _LDPC


def ldpc_frame(mod, snr_db, symrate_hz, n_data_blocks=48, seed=0, frame_index=None, **over):
    """One frame of QC-LDPC codewords through run_link(), soft max-log LLRs,
    bit interleaver over the frame. Returns info-bit and word error counts."""
    code = ldpc()
    rng = np.random.default_rng(seed)
    nbits = data_bits_per_frame(mod, n_data_blocks)
    ncw = nbits//code.n
    info = rng.integers(0, 2, (ncw, code.k), dtype=np.uint8)
    cw = code.encode(info)
    seq = np.concatenate([cw.ravel(), rng.integers(0, 2, nbits - cw.size, dtype=np.uint8)])
    perm = rng.permutation(nbits)
    chan = np.empty_like(seq); chan[perm] = seq
    o = run_link(mod, snr_db, symrate_hz, "all", True, n_data_blocks,
                 np.random.default_rng(seed + 7919), chan, want_llr=True,
                 ripple_phases=None if frame_index is None else ripple_phases_for(frame_index), **over)
    llr = o['llr'][perm][:cw.size].reshape(ncw, code.n)
    hard, _ = code.decode(llr)
    dec = hard[:, code.info_cols]
    e = dec != info
    return dict(info_bits=info.size, info_err=int(e.sum()), words=ncw,
                word_err=int(e.any(1).sum()), err_frames=int(e.any()),
                raw_bits=cw.size, raw_err=int(np.count_nonzero(o['hard'][perm][:cw.size] != cw.ravel())))


# ============================================================================
# 8. MEASURED LINK PERFORMANCE TABLES  (v9)
# ============================================================================
# The deployment engines no longer compose an "effective SNR" from a high-SNR
# EVM floor and an AWGN formula (v8 eq. 10 under-predicted the decoded BER by
# up to 10x).  For every candidate configuration
#      (modulation, symbol rate, PA input back-off)
# the full waveform link is run with the operational 192-block frame over a
# fixed set of N_FRAMES frames whose PA/mixer ripple placements are
# stratified (ripple_phases_for).  Raw bit errors are counted per frame and
# the post-RS(255,239) BER is predicted with the FRAME-CONDITIONAL iid model
# (rs_frame_model): the average over frames of the iid expression at each
# frame's own raw BER.  This captures the frame-to-frame variation of the
# raw BER, which dominates RS failures; the plain iid model at the mean raw
# BER under-predicts decoded BER by 5-20x near the threshold (see the
# decoder validation).
#
# The Es/N0 threshold is where the predicted post-RS BER equals 1e-6:
#   snr_th_db : central estimate;
#   snr_op_db : operational threshold, where the 95th percentile of a
#               bootstrap over frames reaches 1e-6 (used by the engines).
# Located by a 1 dB scan and bisection to 0.0625 dB.  A configuration is
# infeasible when the prediction stays above 1e-6 up to 50 dB.
#
# Cache: results are stored in PERF_CACHE keyed by the exact configuration
# (every impairment parameter, receiver constant, frame length and count).
import json, hashlib, os

PERF_VERSION = "v10.0"
PERF_CACHE = os.environ.get("SUBTHZ_PERF_CACHE", "data/perf_tables_v10.json")
if not os.path.exists(PERF_CACHE) and "__file__" in globals():      # library use
    _alt = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "perf_tables_v10.json")
    if os.path.exists(_alt):
        PERF_CACHE = _alt
FRAME_BLOCKS = ND_OPERATIONAL      # 192 data blocks per measured frame
N_FRAMES = 16                      # stratified ripple placements per point
BER_TARGET = 1e-6
MODS = ["QPSK", "8-PSK", "8-APSK", "16-QAM", "64-QAM"]
BITS = {"QPSK": 2, "8-PSK": 3, "8-APSK": 3, "16-QAM": 4, "64-QAM": 6}
SYMRATES = [float(r)*1e9 for r in range(1, 13)]
IBOS = [3.0, 6.0, 9.0, 12.0]


def _cfg_key(kind, mod, symrate_hz, ibo_db, over=None, extra=None):
    p = dict(IMP); p.update(over or {}); p['ibo_db'] = float(ibo_db)
    cfg = dict(kind=kind, ver=PERF_VERSION, mod=mod, Rs=float(symrate_hz), imp=p,
               rx=dict(SPS=SPS, beta=RRC_BETA, span=RRC_SPAN, L=BLOCK_LEN, CP=CP_LEN,
                       NP=N_PILOT_BLOCKS, PS=PILOT_SPACING, CB=CHEST_BINS),
               frame=FRAME_BLOCKS, nframes=N_FRAMES, target=BER_TARGET, extra=extra or {})
    s = json.dumps(cfg, sort_keys=True)
    return hashlib.sha1(s.encode()).hexdigest()[:16], cfg


_PERF = None


def _perf_db():
    global _PERF
    if _PERF is None:
        _PERF = json.load(open(PERF_CACHE)) if os.path.exists(PERF_CACHE) else {}
    return _PERF


def _perf_save():
    d = os.path.dirname(PERF_CACHE)
    if d:
        os.makedirs(d, exist_ok=True)
    tmp = f"{PERF_CACHE}.{os.getpid()}.tmp"                # atomic replace
    with open(tmp, "w") as fh:
        json.dump(_perf_db(), fh, indent=0, sort_keys=True)
    os.replace(tmp, PERF_CACHE)


def _seed_of(key):
    return int(key[:8], 16)


def _crn_seed(mod, symrate_hz, ibo_db):
    """Seed shared by every variant of one (modulation, rate, IBO): sensitivity
    cases (e.g. phase-noise masks) reuse the same payload, noise and phase-noise
    innovations (common random numbers)."""
    import zlib
    return zlib.crc32(repr((mod, float(symrate_hz), float(ibo_db))).encode()) & 0x7fffffff


def measure_frames(mod, symrate_hz, ibo_db, snr_db, key_seed, n_frames=N_FRAMES,
                   n_blocks=FRAME_BLOCKS, over=None):
    """Per-frame raw bit-error counts over the stratified frame set.
    Common random numbers: the same frames (data, noise shape, phase noise,
    ripple placement) are reused at every Es/N0 of a configuration."""
    over = dict(over or {}); over['ibo_db'] = ibo_db
    e = []; nb = 0
    for k in range(n_frames):
        o = run_link(mod, snr_db, symrate_hz, "all", True, n_blocks,
                     np.random.default_rng(key_seed + k), ripple_phases=ripple_phases_for(k), **over)
        e.append(o['nerr']); nb = o['nbits']
    return np.array(e), nb


def rs_metrics(errs, nbits, n_boot=400, seed=0):
    """Frame-conditional prediction of post-RS BER and FER, and the 95th
    percentile of the BER prediction from a bootstrap over frames."""
    p = np.asarray(errs, float)/nbits
    b = rs_post_ber_iid(p); f = rs_fer_iid(p)
    rng = np.random.default_rng(seed)
    bs = b[rng.integers(0, len(b), (n_boot, len(b)))].mean(1)
    return float(b.mean()), float(np.quantile(bs, 0.95)), float(f.mean())


def _snr_awgn_guess(mod, ber):
    from scipy.optimize import brentq
    from scipy.special import erfc
    Q = lambda v: 0.5*erfc(v/np.sqrt(2))
    m = BITS[mod]
    def b(s):
        es = 10**(s/10)
        if mod == "QPSK": return Q(np.sqrt(es))
        if mod in ("8-PSK", "8-APSK"): return (2/3)*Q(np.sqrt(2*es)*np.sin(np.pi/8))
        M = 2**m; return (4/m)*(1 - 1/np.sqrt(M))*Q(np.sqrt(3*es/(M - 1)))
    with np.errstate(divide='ignore'):
        return brentq(lambda s: np.log10(max(b(s), 1e-300)) - np.log10(ber), -5, 60) + \
            (1.0 if mod == "8-APSK" else 0.0)


def _cross(pts, idx, target):
    """Log-linear interpolation of the Es/N0 where pts[x][idx] crosses target,
    between the highest point above and the next point below."""
    s = sorted(pts)
    above = [x for x in s if pts[x][idx] >= target]
    if not above:
        return None
    x1 = max(above); cand = [x for x in s if x > x1]
    if not cand:
        return None
    x2 = min(cand)
    y1 = np.log10(pts[x1][idx]); y2 = np.log10(max(pts[x2][idx], 1e-300)); yt = np.log10(target)
    return x1 + (yt - y1)*(x2 - x1)/(y2 - y1)


def threshold_snr(mod, symrate_hz, ibo_db, over=None, recompute=False, save=True, snr_max=50.0):
    """Measured Es/N0 [dB] at which the predicted post-RS(255,239) BER of the
    full link equals BER_TARGET. Returns a dict with snr_th_db (central),
    snr_op_db (operational, bootstrap 95th percentile), the noiseless floor
    and every measured point [Es/N0, raw errors, raw bits, BER_RS, BER_RS_95,
    FER_RS]."""
    key, cfg = _cfg_key("threshold", mod, symrate_hz, ibo_db, over, dict(snr_max=snr_max))
    db = _perf_db()
    if key in db and not recompute:
        return db[key]
    seed = _crn_seed(mod, symrate_hz, ibo_db)
    pts = {}; frames = {}

    def m(s):
        s = round(float(s), 4)
        if s not in pts:
            e, nb = measure_frames(mod, symrate_hz, ibo_db, s, seed, over=over)
            b, bh, f = rs_metrics(e, nb)
            pts[s] = (int(e.sum()), int(nb*len(e)), b, bh, f)
            frames[s] = [int(v) for v in e]
        return pts[s]

    ef, nf = measure_frames(mod, symrate_hz, ibo_db, None, seed, over=over)
    fb, fbh, ff = rs_metrics(ef, nf)
    res = dict(key=key, mod=mod, symrate_hz=symrate_hz, ibo_db=ibo_db, target=BER_TARGET,
               floor_err=int(ef.sum()), floor_bits=int(nf*len(ef)), floor_ber=float(ef.sum()/(nf*len(ef))),
               floor_ber_rs=fb, floor_frame_err=[int(v) for v in ef], frame_bits=int(nf), seed=seed,
               over=over)
    inf = float('inf')
    feas = False
    if fbh < BER_TARGET:
        s = round(_snr_awgn_guess(mod, rs_raw_ber_for_target(BER_TARGET)), 1)
        if m(s)[3] < BER_TARGET:                      # already below: walk down
            while s > -10 and m(s)[3] < BER_TARGET:
                s -= 1.0
        while m(s)[3] >= BER_TARGET and s < snr_max:  # walk up until 95th pct below
            s += 1.0
        feas = m(s)[3] < BER_TARGET
        if feas:
            lo = max(x for x in pts if pts[x][3] >= BER_TARGET)
            hi = min(x for x in pts if pts[x][3] < BER_TARGET and x > lo)
            while hi - lo > 0.0625:                   # bisection on the operational metric
                mid = (lo + hi)/2
                if m(mid)[3] >= BER_TARGET: lo = mid
                else: hi = mid
            op = _cross(pts, 3, BER_TARGET)
            th = _cross(pts, 2, BER_TARGET)
            if th is None:
                th = op
    res.update(snr_th_db=float(th) if feas else inf, snr_op_db=float(op) if feas else inf,
               points=[[x, *v] for x, v in sorted(pts.items())], feasible=bool(feas),
               frame_err={str(x): frames[x] for x in sorted(frames)})
    db[key] = res
    if save:
        _perf_save()
    return res


def rs_at(res, snr_db, idx=4, measure=True):
    """Predicted post-RS FER (idx 4) or BER (idx 2) at snr_db.  Inside the
    measured range: log-linear interpolation between measured points.
    Beyond the highest measured Es/N0 the frame model is MEASURED at snr_db
    (16 frames, same seeds) and stored in the record, instead of holding the
    end-point value (v9 bug: 245/252 candidates were evaluated that way)."""
    P = sorted((r[0], r[1 + idx]) for r in res['points'])
    if not P:
        return 0.0
    xmax = P[-1][0]
    if snr_db > xmax + 1e-9 and measure:
        ex = res.setdefault('extra', {})
        k = f"{round(float(snr_db), 2):.2f}"
        if k not in ex:
            e, nb = measure_frames(res['mod'], res['symrate_hz'], res['ibo_db'], float(k), res['seed'],
                                   over=res.get('over'))      # same physical model as the record
            b, bh, f = rs_metrics(e, nb)
            ex[k] = [float(k), int(e.sum()), int(nb*len(e)), b, bh, f]
        return float(ex[k][1 + idx])
    P = [(x, v) for x, v in P if v > 0]
    if not P:
        return 0.0
    x = np.array([p[0] for p in P]); y = np.log10([p[1] for p in P])
    return float(10**np.interp(snr_db, x, y))


def build_threshold_table(mods=MODS, symrates=SYMRATES, ibos=IBOS, over=None,
                          processes=1, verbose=True):
    """Fill the cache for every configuration (parallel if processes > 1)."""
    todo = [(m, r, i) for m in mods for r in symrates for i in ibos
            if _cfg_key("threshold", m, r, i, over, dict(snr_max=50.0))[0] not in _perf_db()]
    if verbose:
        print(f"threshold table: {len(todo)} configurations to measure")
    if processes > 1 and todo:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(processes) as pool:
            for k, res in enumerate(pool.imap_unordered(_th_worker, [(t, over) for t in todo])):
                _perf_db()[res['key']] = res
                if k % 10 == 0:
                    _perf_save()
                    if verbose:
                        print(f"  {k+1}/{len(todo)}", flush=True)
        _perf_save()
    else:
        for t in todo:
            threshold_snr(*t, over=over)
    return threshold_table(mods, symrates, ibos, over)


def _th_worker(arg):
    (m, r, i), over = arg
    return threshold_snr(m, r, i, over=over, save=False)


def threshold_table(mods=MODS, symrates=SYMRATES, ibos=IBOS, over=None):
    import pandas as pd
    rows = []
    for m in mods:
        for r in symrates:
            for i in ibos:
                t = threshold_snr(m, r, i, over=over)
                rows.append(dict(modulation=m, symrate_GBd=r/1e9, IBO_dB=i,
                                 feasible=t['feasible'], snr_th_dB=t['snr_th_db'],
                                 snr_op_dB=t['snr_op_db'], floor_raw_BER=t['floor_ber'],
                                 floor_BER_RS=t['floor_ber_rs'], floor_err=t['floor_err'],
                                 floor_bits=t['floor_bits'], n_points=len(t['points'])))
    return pd.DataFrame(rows)


# ============================================================================
# 9. DEPLOYMENT-ANALYSIS ENGINES  (v10)
# ============================================================================
# All engines decide feasibility the same way:
#     Es/N0 at the receiver  >=  measured operational threshold
#     (threshold_snr(): Es/N0 at which the bootstrap 95th percentile of the
#      frame-conditional post-RS(255,239) BER prediction reaches 1e-6),
#     raised to the decoder-qualified value (Section 8b) where one exists.
# Es/N0 = Pt + dP_tx(mod, IBO) + Gt + Gr - FSPL - gamma d - 10log10(k T0 F R_s)
# where dP_tx is the PA output power of the actual waveform relative to the
# calibration point (QPSK, 6 dB IBO).  No effective-SNR composition, no
# constant estimation penalty and no AWGN formula are used.
import zlib
import pandas as pd

OP_RULE = "upper95"       # "upper95" (snr_op_db, default) or "central" (snr_th_db)
RS_RATE = RS_K/RS_N
TIE_TOL = 0.005           # goodputs within 0.5% are treated as tied
FINALIST_TOL = 0.02       # FER is measured at the actual Es/N0 for candidates within 2%


def qualification_state(mod, symrate_hz, ibo_db):
    """('missing' | 'passed' | 'exhausted', qualified Es/N0 or None), looked up
    with the EXACT qualification key of the active configuration (every
    impairment and receiver setting, frame count, step and rule)."""
    key, _ = _cfg_key("qual", mod, symrate_hz, ibo_db, None,
                      dict(n=QUAL_FRAMES, step=QUAL_STEP_DB, rule=QUAL_RULE))
    r = _perf_db().get(key)
    if r is None:
        return "missing", None
    if r.get('qualified_snr_db') is None:
        return "exhausted", None
    return "passed", r['qualified_snr_db']


def qualified_threshold(mod, symrate_hz, ibo_db):
    """Decoder-qualified Es/N0 if this exact configuration passed
    qualification, else None."""
    st, q = qualification_state(mod, symrate_hz, ibo_db)
    return q if st == "passed" else None


def _thr(mod, symrate_hz, ibo_db, over=None):
    """Admission threshold and its provenance. Passed qualification: the
    decoder-qualified value. Exhausted qualification: not admitted (inf).
    Not qualified, or a non-nominal override/central rule: the screening
    threshold (frame model, bootstrap 95th percentile)."""
    t = threshold_snr(mod, symrate_hz, ibo_db, over=over)
    th = t['snr_op_db'] if OP_RULE == "upper95" else t['snr_th_db']
    t = dict(t, threshold_type="screening" if t['feasible'] else "infeasible")
    if over is None and OP_RULE == "upper95" and t['feasible']:
        st, q = qualification_state(mod, symrate_hz, ibo_db)
        if st == "passed" and q >= th:
            th = q; t['threshold_type'] = "decoder-qualified"
        elif st == "exhausted":
            th = float('inf'); t['threshold_type'] = "qualification exhausted"
    return t, th


def noise_dbm(symrate_hz, nf_db):
    return 10*np.log10(KB*T0*symrate_hz/1e-3) + nf_db


def delivered_rate_bps(mod, symrate_hz, fer=0.0, n_data_blocks=ND_OPERATIONAL):
    """Information bits per elapsed second: complete RS words per frame x 1912
    information bits / frame duration (training blocks, embedded pilots, CP
    included) x (1 - FER). Words are packed within a frame; the leftover
    channel bits of a frame carry no information."""
    return rs_words_per_frame(mod, n_data_blocks)*RS_K*8*(1 - fer)/frame_duration_s(symrate_hz, n_data_blocks)


def evaluate_mode(lb, f_hz, d_m, RH_percent, mod, symrate_hz, ibo_db, over=None, measure_fer=False):
    t, th = _thr(mod, symrate_hz, ibo_db, over)
    dp = tx_power_offset_db(mod, ibo_db, symrate_hz)
    prx = lb.rx_power_dbm(f_hz, d_m, RH_percent) + dp
    snr = prx - noise_dbm(symrate_hz, lb.NF)
    ok = bool(t['feasible'] and snr >= th)
    fer = (min(1.0, rs_at(t, snr, 4)) if measure_fer else float('nan')) if ok else 1.0
    nominal = delivered_rate_bps(mod, symrate_hz, 0.0) if ok else 0.0
    rate = nominal*(1 - fer) if (ok and measure_fer) else nominal
    return dict(mod=mod, symrate=symrate_hz, ibo=ibo_db, snr=float(snr), snr_th=th,
                margin=float(snr - th), feasible=ok, fer=fer, rate_nominal=nominal, rate=rate,
                tx_offset_db=dp, se_occupied=rate/(symrate_hz*(1 + RRC_BETA)),
                qualified=t['threshold_type'] == "decoder-qualified", threshold_type=t['threshold_type'])


def optimal_operating_point(lb, f_hz, d_m, RH_percent=60.0, mods=None, symrates_hz=None,
                            ibo_list_db=None, over=None, return_all=False):
    """Joint {modulation, symbol rate, PA back-off} maximising delivered
    throughput subject to post-RS BER <= 1e-6.
    1) every candidate is screened against its admission threshold;
    2) for the finalists (nominal rate within FINALIST_TOL of the best) the
       RS word-error rate is evaluated AT THEIR ACTUAL Es/N0 (measured when
       beyond the calibration points) and goodput = nominal x (1 - FER);
    3) goodputs within TIE_TOL of the best are a tie, broken by the larger
       link margin, then by the larger IBO (lower PA DC power).
    Returns the winner (and, with return_all, every candidate)."""
    mods = mods or MODS; symrates_hz = symrates_hz or SYMRATES; ibo_list_db = ibo_list_db or IBOS
    cand = [evaluate_mode(lb, f_hz, d_m, RH_percent, m, r, i, over)
            for m in mods for r in symrates_hz for i in ibo_list_db]
    feas = [c for c in cand if c['feasible']]
    none = dict(mod=None, symrate=None, ibo=None, rate=0.0, rate_nominal=0.0, snr=float('nan'),
                snr_th=float('nan'), margin=float('nan'), feasible=False, fer=1.0, se_occupied=0.0,
                tie_set=[], qualified=False, threshold_type=None)
    if not feas:
        return (none, cand) if return_all else none
    top = max(c['rate_nominal'] for c in feas)
    for c in feas:
        if c['rate_nominal'] >= (1 - FINALIST_TOL)*top:
            t, _ = _thr(c['mod'], c['symrate'], c['ibo'], over)
            c['fer'] = min(1.0, rs_at(t, c['snr'], 4))
            c['rate'] = c['rate_nominal']*(1 - c['fer'])
            c['se_occupied'] = c['rate']/(c['symrate']*(1 + RRC_BETA))
            c['finalist'] = True
    fin = [c for c in feas if c.get('finalist')]
    g = max(c['rate'] for c in fin)
    ties = [c for c in fin if c['rate'] >= (1 - TIE_TOL)*g]
    best = dict(max(ties, key=lambda c: (round(c['margin'], 3), c['ibo'])))
    best['tie_set'] = [f"{c['mod']} {c['symrate']/1e9:.0f} GBd IBO {c['ibo']:.0f}" for c in ties]
    return (best, cand) if return_all else best


def operating_point_vs_range(lb, f_hz, distances_m, RH_percent=60.0, **kw):
    return [(d, optimal_operating_point(lb, f_hz, d, RH_percent, **kw)) for d in distances_m]


# ---- climate: ITU-R P.836 water-vapour density + P.1510 temperature --------
CLIMATE_SITES = {"Dubai": (25.25, 55.36), "London": (51.50, -0.12), "Singapore": (1.35, 103.82)}
_P836_P = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99])
_CLIM_CACHE = {}


def climate_model(name):
    """Annual exceedance curve of surface water-vapour density (P.836) and
    annual mean surface temperature (P.1510) at the site."""
    if name not in _CLIM_CACHE:
        from itur.models import itu836, itu1510
        lat, lon = CLIMATE_SITES[name]
        rho = np.array([float(itu836.surface_water_vapour_density(lat, lon, p).value)
                        for p in _P836_P])
        T = float(itu1510.surface_mean_temperature(lat, lon).value) - 273.15
        _CLIM_CACHE[name] = dict(p=_P836_P, rho=rho, T=T)
    return _CLIM_CACHE[name]


def rho_at_exceedance(name, p_percent):
    """Density exceeded p% of the year: interpolation in log(p) between the
    P.836 levels (as P.836 prescribes); outside 0.1-99% the end values are
    held (flagged by draw_rho)."""
    c = climate_model(name)
    lp = np.log(np.clip(p_percent, c['p'][0], c['p'][-1]))
    return np.interp(lp, np.log(c['p']), c['rho'])


def draw_rho(name, n, rng):
    """Inverse-CDF sampling over the full year: exceedance probability
    uniform on (0, 100]%. Returns (rho, tail) where tail = +1 for draws in
    the wettest 0.1% (held at the 0.1% value) and -1 for the driest 1%."""
    p = 100*(1 - rng.random(n))
    tail = np.where(p < _P836_P[0], 1, np.where(p > _P836_P[-1], -1, 0))
    return rho_at_exceedance(name, p), tail


def dew_point_c(rho):
    """Dew point [C] at which vapour density rho [g/m3] saturates (Magnus)."""
    rho = np.atleast_1d(rho).astype(float)
    grid = np.linspace(-40, 60, 4001)
    sg = 216.7*6.1121*np.exp(17.502*grid/(grid + 240.97))/(grid + 273.15)
    return np.interp(rho, sg, grid)


def implied_rh_percent(rho, T_C):
    e = rho*(T_C + 273.15)/216.7
    es = 6.1121*np.exp(17.502*T_C/(T_C + 240.97))
    return 100*e/es


# ---- dynamic blockage (first-order two-state model, eq. 12) -----------------
BLOCKER_PRESETS = {
    "Indoor pedestrian":   (0.20, 0.40, 20.0, 5.0),
    "Indoor dense crowd":  (0.60, 0.50, 25.0, 6.0),
    "Industrial vehicle":  (0.10, 1.50, 30.0, 6.0),
}


def blockage_probability(lambda_bl, tau_bl):
    u = lambda_bl*tau_bl
    return u/(1.0 + u)


INDOOR = dict(T_C=23.0, RH_lo=40.0, RH_hi=60.0)
RH_TOL = 1e-3     # percentage points: numerical tolerance at saturation (dew-point inversion)


def _point_seed(*args):
    return zlib.crc32(repr(args).encode())


def link_availability(lb, f_hz, d_m, mod, symrate_hz, ibo_db=6.0, climate="Singapore",
                      pointing_model="sway", sigma_theta_deg=0.10, tx_array=TX_ARRAY,
                      rx_array=RX_ARRAY, blocker=None, n_trials=10000, seed=2,
                      T_offset_C=0.0, indoor=None, T_mode="annual_mean"):
    """Monte-Carlo availability, eq. (11). Each trial draws water-vapour
    density (P.836, outdoor) or RH (indoor), pointing error at both terminals
    and, optionally, a blockage state; the trial succeeds when Es/N0 meets
    the measured threshold of (mod, R_s, IBO). Returns counts, the point
    estimate, the exact (Clopper-Pearson) 95% interval, and a conservative
    value that counts every draw in the unresolved wettest P.836 tail as an
    outage."""
    tx = UPA(tx_array['N'], f_hz, tx_array['Ge_dbi'])
    rx = UPA(rx_array['N'], f_hz, rx_array['Ge_dbi'])
    for g_lb, g_arr, nm in ((lb.Gt, tx.gain_dbi, "Gt"), (lb.Gr, rx.gain_dbi, "Gr")):
        if abs(g_lb - g_arr) > 0.1:
            raise ValueError(f"LinkBudget.{nm} = {g_lb} dBi conflicts with the array gain "
                             f"{g_arr:.2f} dBi used for the pointing loss")
    rng = np.random.default_rng(_point_seed(seed, climate, indoor is not None, d_m, mod,
                                            symrate_hz, ibo_db, pointing_model,
                                            sigma_theta_deg, blocker, T_offset_C))
    if indoor is None:
        c = climate_model(climate)
        T = c['T'] + T_offset_C
        rho, tail = draw_rho(climate, n_trials, rng)
        if T_mode == "dewpoint_floor":           # no supersaturated draw: T >= dew point
            T = np.maximum(T, dew_point_c(rho))
    else:
        T = indoor['T_C']
        rh = rng.uniform(indoor['RH_lo'], indoor['RH_hi'], n_trials)
        rho, _ = _water_vapor_density(T, rh)
        tail = np.zeros(n_trials, int)
    gam = gaseous_attenuation_rho(f_hz/1e9, T, rho)
    prx = (lb.Pt + tx_power_offset_db(mod, ibo_db, symrate_hz) + tx.gain_dbi + rx.gain_dbi
           - fspl_scalar(f_hz, d_m) - gam*d_m/1000.0)
    prx = prx + pointing_loss_db(tx, pointing_model, sigma_theta_deg, n_trials, rng) \
              + pointing_loss_db(rx, pointing_model, sigma_theta_deg, n_trials, rng)
    if blocker is not None:
        lam, tau, am, asd = BLOCKER_PRESETS[blocker]
        blk = rng.random(n_trials) < blockage_probability(lam, tau)
        prx = prx - np.where(blk, np.maximum(0.0, rng.normal(am, asd, n_trials)), 0.0)
    _, th = _thr(mod, symrate_hz, ibo_db)
    ok = (prx - noise_dbm(symrate_hz, lb.NF)) >= th
    k = int(ok.sum()); lo, hi = clopper_pearson(k, n_trials)
    k_cons = int((ok & (tail != 1)).sum())
    return dict(successes=k, trials=n_trials, avail=k/n_trials, ci_lo=lo, ci_hi=hi,
                successes_conservative=k_cons,
                avail_conservative=k_cons/n_trials, wet_tail_draws=int((tail == 1).sum()),
                dry_tail_draws=int((tail == -1).sum()), T_C=float(np.mean(T)),
                rh_over_100_frac=float(np.mean(implied_rh_percent(rho, T) > 100.0 + RH_TOL)),
                snr_threshold_db=th)


def availability_vs_distance(lb, f_hz, distances_m, mod, symrate_hz, **kw):
    return [link_availability(lb, f_hz, d, mod, symrate_hz, **kw) for d in distances_m]


# ============================================================================
# 10. DIRECT MEASUREMENTS: Table 8, Fig. 11, decoder qualification (v10)
# ============================================================================
# Every number here is a count from the waveform link: bit errors by Hamming
# distance, RS(255,239) words actually decoded (reedsolo), QC-LDPC words
# actually decoded (min-sum).  Zero decoded bit errors are reported as
# observations; exact binomial limits concern the probability of an
# error-bearing frame.

def table8_evm(n_frames=4, n_data_blocks=96, seed=7):
    """EVM [dB] per impairment at the Table 7 SNR (1.66 GBd), uncompensated and
    compensated.  Paired realisations: the compensated and uncompensated
    receivers see the SAME frames, noise and impairment draws; n_frames
    independent frames are averaged (power domain)."""
    mods = MODS
    snr = table7_snr_db(TABLE7['ref_symrate_hz'])
    rows = [("Without impairments (noiseless)", "none"), ("AWGN only", "awgn")] + [(l, k) for l, k in
            [("PA freq. response", "pa_freq"), ("PA compression", "pa_comp"),
             ("Mixer", "mixer"), ("I/Q imbalance", "iq"), ("Phase noise", "phase"),
             ("All combined", "all")]]
    out = []
    for ri, (lbl, imp) in enumerate(rows):
        for comp in ((True,) if imp in ("awgn", "none") else (False, True)):
            name = lbl if imp in ("awgn", "none") else f"{lbl} ({'compensated' if comp else 'uncompensated'})"
            rec = dict(Configuration=name)
            for mi, mod in enumerate(mods):
                ev = []
                for f in range(n_frames):
                    o = run_link(mod, snr, TABLE7['ref_symrate_hz'], imp, comp, n_data_blocks,
                                 np.random.default_rng([seed, ri, mi, f]))
                    ev.append(10**(o['evm_db']/10))
                rec[mod] = 10*np.log10(np.mean(ev))
            out.append(rec)
    return snr, pd.DataFrame(out)


# --- frame-clustered statistics ----------------------------------------------
# Decoded errors are clustered: one failed RS word carries several wrong bits
# and all words of a frame share one RF realisation. Bits are therefore NOT
# independent trials. The frame is the independent unit: decoded results are
# reported as bit errors, failed words and error-bearing frames; BER intervals
# come from resampling whole frames; an exact binomial bound is given only for
# the probability that a frame contains any decoded error (valid when frames
# are independently randomised). Zero errors are reported as an observation,
# with no BER bound.

def frame_cluster_stats(frames, n_boot=4000, seed=0):
    """frames: list of per-frame dicts from rs_decode_frame / ldpc_frame."""
    e = np.array([f['info_err'] for f in frames], float)
    b = np.array([f['info_bits'] for f in frames], float)
    ef = int((e > 0).sum()); F = len(frames)
    out = dict(frames=F, error_frames=ef, info_bit_errors=int(e.sum()), info_bits=int(b.sum()),
               BER=float(e.sum()/b.sum()),
               words=int(sum(f['words'] for f in frames)),
               error_words=int(sum(f.get('err_words', f.get('word_err', 0)) for f in frames)),
               flagged_words=int(sum(f.get('flagged', 0) for f in frames)),
               raw_bit_errors=int(sum(f['raw_err'] for f in frames)),
               raw_bits=int(sum(f['raw_bits'] for f in frames)),
               error_frame_prob_hi95=clopper_pearson(ef, F)[1])
    if ef > 0:
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, F, (n_boot, F))
        r = e[idx].sum(1)/b[idx].sum(1)
        out.update(BER_frame_boot_lo=float(np.quantile(r, 0.025)),
                   BER_frame_boot_hi=float(np.quantile(r, 0.975)))
    else:
        out.update(BER_frame_boot_lo=0.0, BER_frame_boot_hi=float('nan'))
    return out


def _rs_frame_worker(a):
    mod, snr, R, ibo, seed, k = a
    r = rs_decode_frame(mod, snr, R, ND_OPERATIONAL, seed, k, ibo_db=ibo)
    r['seed'] = seed; r['ripple_index'] = k
    return r


def _ldpc_frame_worker(a):
    mod, snr, R, ibo, seed, k = a
    r = ldpc_frame(mod, snr, R, ND_OPERATIONAL, seed, k, ibo_db=ibo)
    r['seed'] = seed; r['ripple_index'] = k
    return r


def _run_frames(worker, args, processes=1):
    if processes > 1 and len(args) > 4:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(processes) as pool:
            return list(pool.imap(worker, args, chunksize=4))
    return [worker(a) for a in args]


def _base_seed(*tag):
    import zlib
    return zlib.crc32(repr(tag).encode()) & 0x3fffffff


# --- Fig. 11: fixed sample per point ------------------------------------------
FIG11_RAW_FRAMES, FIG11_RS_FRAMES, FIG11_LDPC_FRAMES = 16, 24, 12
LDPC_DECODER = dict(Z=LDPC_Z, MB=LDPC_MB, NB=LDPC_NB, seed=2027, iters=50, alpha=0.75)


def fig11_point(mod, symrate_hz, ibo_db=6.0, processes=1):
    """All counts for one Fig. 11 point (Table 7 link, IBO 6 dB). Fixed sample
    sizes (no stopping on an error count): 16 frames for raw errors, 24 RS
    frames and 12 QC-LDPC frames, all 192 data blocks, stratified ripple
    placements k = 0, 1, ..."""
    extra = dict(table7=TABLE7, raw=FIG11_RAW_FRAMES, rs=FIG11_RS_FRAMES, ldpc=FIG11_LDPC_FRAMES,
                 ldpc_dec=LDPC_DECODER)
    key, cfg = _cfg_key("fig11", mod, symrate_hz, ibo_db, None, extra)
    db = _perf_db()
    if key in db:
        return db[key]
    snr = float(table7_snr_db(symrate_hz))
    e, nb = measure_frames(mod, symrate_hz, ibo_db, snr, _base_seed("f11raw", mod, symrate_hz),
                           n_frames=FIG11_RAW_FRAMES)
    b, bh, f = rs_metrics(e, nb)
    s0 = _base_seed("f11rs", mod, symrate_hz)
    rs = _run_frames(_rs_frame_worker, [(mod, snr, symrate_hz, ibo_db, s0 + k, k)
                                        for k in range(FIG11_RS_FRAMES)], processes)
    s1 = _base_seed("f11ldpc", mod, symrate_hz)
    ld = _run_frames(_ldpc_frame_worker, [(mod, snr, symrate_hz, ibo_db, s1 + k, k)
                                          for k in range(FIG11_LDPC_FRAMES)], processes)
    res = dict(key=key, kind="fig11", mod=mod, symrate_hz=symrate_hz, ibo_db=ibo_db, snr_db=snr,
               raw_frame_err=[int(v) for v in e], raw_frame_bits=int(nb),
               rs_model_ber=b, rs_model_ber95=bh, rs_model_fer=f,
               rs=frame_cluster_stats(rs), ldpc=frame_cluster_stats(ld))
    db[key] = res
    return res


def fig11_dataset(mods=MODS, symrates=SYMRATES, processes=1):
    rows = []
    for m in mods:
        for r in symrates:
            x = fig11_point(m, r, processes=processes)
            e = np.array(x['raw_frame_err']); nb = x['raw_frame_bits']*len(e)
            rs, ld = x['rs'], x['ldpc']
            rows.append(dict(modulation=m, symrate_GBd=r/1e9, EsN0_dB=x['snr_db'],
                             raw_frames=len(e), raw_error_frames=int((e > 0).sum()),
                             raw_bit_errors=int(e.sum()), raw_bits=int(nb), BER_raw=e.sum()/nb,
                             BER_RS_model=x['rs_model_ber'], BER_RS_model_95=x['rs_model_ber95'],
                             RS_frames=rs['frames'], RS_error_frames=rs['error_frames'],
                             RS_words=rs['words'], RS_error_words=rs['error_words'],
                             RS_flagged_words=rs['flagged_words'],
                             RS_info_bit_errors=rs['info_bit_errors'], RS_info_bits=rs['info_bits'],
                             BER_RS_decoded=rs['BER'], BER_RS_frame_lo=rs['BER_frame_boot_lo'],
                             BER_RS_frame_hi=rs['BER_frame_boot_hi'],
                             LDPC_frames=ld['frames'], LDPC_error_frames=ld['error_frames'],
                             LDPC_words=ld['words'], LDPC_word_errors=ld['error_words'],
                             LDPC_info_bit_errors=ld['info_bit_errors'], LDPC_info_bits=ld['info_bits'],
                             BER_LDPC_decoded=ld['BER'], BER_LDPC_frame_lo=ld['BER_frame_boot_lo'],
                             BER_LDPC_frame_hi=ld['BER_frame_boot_hi']))
    _perf_save()
    return pd.DataFrame(rows)


# --- decoder qualification on reserved, independently randomised frames -------
QUAL_FRAMES = 512          # independent frames per Es/N0 step
QUAL_STEP_DB = 0.25
QUAL_MAX_STEPS = 8
QUAL_RULE = "decoded BER <= 0.5e-6 and whole-frame bootstrap 97.5th percentile <= 1e-6"
# Separate empirical acceptance criterion: a step with ZERO decoded errors in
# QUAL_FRAMES independent frames passes, although its BER upper endpoint is
# undefined (zero errors in 512 frames bound only the probability of an
# error-bearing frame: one-sided 95% <= 0.583%, not the information BER).
# The accepted threshold is the first grid step with a passing realisation.


def _qual_pass(st):
    if st['info_bit_errors'] == 0:
        return True
    return st['BER'] <= 0.5e-6 and st['BER_frame_boot_hi'] <= 1e-6


def decode_check(mod, symrate_hz, ibo_db, snr_db, n_frames=QUAL_FRAMES, tag="check", processes=1):
    """Real RS(255,239) decoding of n_frames INDEPENDENT frames (fresh payload,
    noise, phase noise, interleaver, and uniform random ripple placement;
    none of them used to set any threshold) at a given Es/N0. Cached."""
    key, cfg = _cfg_key("decode", mod, symrate_hz, ibo_db, None,
                        dict(snr=round(float(snr_db), 4), n=n_frames, tag=tag))
    db = _perf_db()
    if key not in db:
        s0 = _base_seed("decode", tag, mod, symrate_hz, ibo_db, round(float(snr_db), 4))
        fr = _run_frames(_rs_frame_worker, [(mod, float(snr_db), symrate_hz, ibo_db, s0 + k, None)
                                            for k in range(n_frames)], processes)
        keep = ["info_err", "info_bits", "words", "err_words", "flagged", "miscorrected",
                "raw_err", "raw_bits", "seed"]
        db[key] = dict(key=key, kind="decode", mod=mod, symrate_hz=symrate_hz, ibo_db=ibo_db,
                       snr_db=float(snr_db), tag=tag, frames=[{k: f[k] for k in keep} for f in fr])
        _perf_save()
    st = frame_cluster_stats(db[key]['frames'])
    raw = np.array([[f['raw_err'], f['raw_bits']] for f in db[key]['frames']], float)
    st['predicted_BER_frame_model'] = rs_frame_model(raw[:, 0], raw[:, 1])[0]
    return st


def qualify_threshold(mod, symrate_hz, ibo_db, processes=1, verbose=True):
    """Start at the screening threshold (snr_op_db) and decode QUAL_FRAMES
    independent frames; if QUAL_RULE fails, raise Es/N0 by QUAL_STEP_DB and
    decode a NEW independent set. The first passing Es/N0 is the qualified
    threshold. Every step is stored."""
    key, _ = _cfg_key("qual", mod, symrate_hz, ibo_db, None,
                      dict(n=QUAL_FRAMES, step=QUAL_STEP_DB, rule=QUAL_RULE))
    db = _perf_db()
    if key in db:
        return db[key]
    t = threshold_snr(mod, symrate_hz, ibo_db)
    snr = t['snr_op_db']; steps = []; q = None
    for i in range(QUAL_MAX_STEPS):
        st = decode_check(mod, symrate_hz, ibo_db, snr, tag=f"qual{i}", processes=processes)
        ok = _qual_pass(st)
        steps.append(dict(EsN0_dB=snr, passed=ok, **st))
        if verbose:
            print(f"  qualify {mod} {symrate_hz/1e9:.0f} GBd IBO {ibo_db:.0f}: {snr:.3f} dB  "
                  f"{st['info_bit_errors']}/{st['info_bits']} errors in {st['error_frames']}/{st['frames']} "
                  f"frames -> {'PASS' if ok else 'fail'}", flush=True)
        if ok:
            q = snr; break
        snr += QUAL_STEP_DB
    db[key] = dict(key=key, kind="qual", mod=mod, symrate_hz=symrate_hz, ibo_db=ibo_db,
                   screening_snr_db=t['snr_op_db'], qualified_snr_db=q, rule=QUAL_RULE, steps=steps)
    _perf_save()
    return db[key]


def qualify_operating_points(lb, f_hz, distances_m, RH_percent=60.0, rival_tol=0.01,
                             max_rounds=4, processes=1, verbose=True):
    """Decoder-qualify every decision-critical configuration of the
    operating-point search: the winner at each distance and every finalist
    whose goodput is within rival_tol of it. Qualified thresholds feed back
    into admission (_thr), so the search is repeated until the winners no
    longer change."""
    prev = None
    for rnd in range(max_rounds):
        need, winners = set(), []
        for d in distances_m:
            best, cand = optimal_operating_point(lb, f_hz, d, RH_percent, return_all=True)
            winners.append((d, best['mod'], best['symrate'], best['ibo']))
            if best['mod'] is None:
                continue
            for c in cand:
                if c.get('finalist') and c['rate'] >= (1 - rival_tol)*best['rate']:
                    need.add((c['mod'], c['symrate'], c['ibo']))
        todo = [c for c in sorted(need) if qualified_threshold(*c) is None
                and not any(r.get('kind') == 'qual' and (r['mod'], r['symrate_hz'], r['ibo_db']) == c
                            for r in _perf_db().values())]
        if verbose:
            print(f"round {rnd}: winners {[(w[0], w[1], (w[2] or 0)/1e9, w[3]) for w in winners]}; "
                  f"{len(todo)} to qualify", flush=True)
        for c in todo:
            qualify_threshold(*c, processes=processes, verbose=verbose)
        if winners == prev and not todo:
            break
        prev = winners
    return winners



if __name__ == "__main__":
    print("FSPL 300 GHz @100 m   :", round(fspl_scalar(300e9, 100), 2), "dB")
    print("gamma 300 GHz 20C 90% :", round(gaseous_attenuation_db_per_km(300, 20, 90), 4), "dB/km")
    print("Table 7 Es/N0 1.66 GBd:", round(table7_snr_db(1.66e9), 3), "dB")
    print("p* for 1e-6 after RS  :", f"{rs_raw_ber_for_target():.4e}")
    t = threshold_snr("QPSK", 2e9, 6.0)
    print("QPSK 2 GBd IBO 6 dB   : Es/N0 threshold central %.2f dB, operational %.2f dB"
          % (t["snr_th_db"], t["snr_op_db"]))
    b = optimal_operating_point(LinkBudget(Pt_dbm=10, Gt_dbi=30, Gr_dbi=15), 140e9, 50, 60)
    print("140 GHz, 50 m winner  :", b["mod"], b["symrate"]/1e9, "GBd, IBO", b["ibo"],
          "dB ->", round(b["rate"]/1e9, 2), "Gb/s")
