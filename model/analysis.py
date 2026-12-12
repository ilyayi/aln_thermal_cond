"""Analysis code: IR frames -> temperature-rise profile -> decay length -> film k.

Use on real data:
    python model/analysis.py profile.csv            # CSV with columns x_mm, theta_K
    python model/analysis.py film.csv --bare bare.csv --t-film 1.0   # film thickness in um

Steps (see README, "How we get k"):
 1. theta map = mean(heater-on frames) - mean(heater-off frames)
 2. theta(x)  = average of the map across the strip width
 3. fit ln(theta) = ln(theta0) - x / L_d over the window where theta is well above noise
 4. k_film = h_tot (L_d^2 - L_d,sub^2) / t_film
"""
import argparse
import numpy as np

try:
    from . import params as P
except ImportError:          # run as a script
    import params as P


def rise_map(frames_on, frames_off):
    """Temperature-rise map from stacks of heater-on and heater-off frames (N, rows, cols)."""
    return np.mean(frames_on, axis=0) - np.mean(frames_off, axis=0)


def strip_profile(theta_map, rows, x0_col, px):
    """Average the rise map across the strip width (rows = slice of rows on the strip).
    x0_col is the column of the heater-clamp edge; px is the pixel size in m."""
    prof = theta_map[rows].mean(axis=0)[x0_col:]
    x = np.arange(prof.size) * px
    return x, prof


def fit_decay_length(x, theta, x_min=None, theta_min=None, sigma=None):
    """Weighted straight-line fit of ln(theta) vs x.

    x_min: skip the first part near the clamp edge (blur), default 0.3 mm.
    theta_min: stop where the signal gets small, default 5 % of the first fitted point.
    sigma: noise of theta per point (K); sets the weights (error of ln theta = sigma/theta).
    Returns L_d (m), its 1-sigma error (m), theta0 (K) and the mask of fitted points.
    """
    x = np.asarray(x, float); theta = np.asarray(theta, float)
    x_min = 0.3e-3 if x_min is None else x_min
    m = x >= x_min
    if theta_min is None:
        theta_min = 0.05 * theta[m][0]
    m &= theta > theta_min
    xs, ys = x[m], np.log(theta[m])
    w = np.ones_like(xs) if sigma is None else (theta[m] / sigma) ** 2
    A = np.vstack([np.ones_like(xs), xs]).T
    W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    b = cov @ A.T @ W @ ys
    if sigma is None:                      # scale by the scatter of the residuals
        r = ys - A @ b
        cov = cov * (r @ r) / max(len(xs) - 2, 1)
    slope, dslope = b[1], np.sqrt(cov[1, 1])
    L = -1.0 / slope
    return L, dslope * L**2, np.exp(b[0]), m


def two_point_decay_length(x1, th1, x2, th2):
    """L_d = (x2 - x1) / ln(theta1 / theta2); theta0 cancels."""
    return (x2 - x1) / np.log(th1 / th2)


def sheet_conductance(L_d, htot=None):
    """G = h_tot L_d^2, W/K."""
    htot = P.h_tot() if htot is None else htot
    return htot * L_d**2


def k_film(L_d, L_sub, t_film, htot=None):
    """k_film = h_tot (L_d^2 - L_sub^2) / t_film, W/mK."""
    htot = P.h_tot() if htot is None else htot
    return htot * (L_d**2 - L_sub**2) / t_film


def k_ratio(L_a, t_a, L_b, t_b, L_sub):
    """k_a / k_b; h_tot cancels."""
    return ((L_a**2 - L_sub**2) / t_a) / ((L_b**2 - L_sub**2) / t_b)


def k_rel_error(L_d, L_sub, rel_L=P.REL_ERR_LD, rel_Lsub=P.REL_ERR_LD,
                rel_t=P.REL_ERR_T_FILM, rel_h=None):
    """Relative 1-sigma error of k_film (independent errors added in quadrature).
    rel_h=0 gives the error of a ratio between strips, where h_tot cancels."""
    if rel_h is None:
        rel_h = np.hypot(P.ERR_EPS, P.ERR_EPS) / (P.EPS_FRONT + P.EPS_BACK)
    d = L_d**2 - L_sub**2
    return np.sqrt((2 * L_d**2 * rel_L / d) ** 2 + (2 * L_sub**2 * rel_Lsub / d) ** 2
                   + rel_t**2 + rel_h**2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("profile", help="CSV with columns x_mm, theta_K (film strip)")
    ap.add_argument("--bare", help="CSV of the bare substrate strip in the same frame")
    ap.add_argument("--t-film", type=float, help="film thickness, um (from the witness piece)")
    ap.add_argument("--eps-back", type=float, default=P.EPS_BACK)
    ap.add_argument("--x-min", type=float, default=0.3, help="start of the fit window, mm")
    a = ap.parse_args()
    ht = P.h_tot(P.EPS_FRONT, a.eps_back)
    d = np.genfromtxt(a.profile, delimiter=",", names=True)
    L, dL, th0, m = fit_decay_length(d["x_mm"] * 1e-3, d["theta_K"], x_min=a.x_min * 1e-3)
    print(f"h_tot = {ht:.2f} W/m2K; L_d = {L*1e3:.3f} mm +/- {dL*1e6:.1f} um "
          f"({m.sum()} points); theta0 = {th0:.2f} K; G = {ht*L**2:.3e} W/K")
    if a.bare and a.t_film:
        b = np.genfromtxt(a.bare, delimiter=",", names=True)
        Ls, dLs, _, _ = fit_decay_length(b["x_mm"] * 1e-3, b["theta_K"], x_min=a.x_min * 1e-3)
        k = k_film(L, Ls, a.t_film * 1e-6, ht)
        print(f"L_d,sub = {Ls*1e3:.3f} mm +/- {dLs*1e6:.1f} um; k_film = {k:.2f} W/mK")


if __name__ == "__main__":
    main()
