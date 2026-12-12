"""Every number in the README "Calculations" section, in the same order.
Run: python model/calc.py
"""
import numpy as np
from scipy.integrate import quad

import params as P
import analysis as A

ht = P.h_tot()
L_sub = np.sqrt(P.G_SUB / ht)


def head(s):
    print(f"\n== {s}")


# ---------------------------------------------------------------- 1
head("1. Radiative loss (Stefan-Boltzmann, linearized)")
hf, hb = P.h_face(P.EPS_FRONT), P.h_face(P.EPS_BACK)
print(f"h_front = {hf:.2f}, h_back = {hb:.2f}, h_tot = {ht:.2f} W/m2K")
lo = P.h_tot(P.EPS_FRONT, 0.5)
print(f"if the bare back had eps = 0.5 instead of 0.95: h_tot = {lo:.2f} ({(lo/ht-1)*100:.0f} %)")

# ---------------------------------------------------------------- 2
head("2. Sheet conductance, film share and decay length of every strip (vacuum)")
rows = [("bare substrate", 0, 0)] + [("SiO2 1 um", P.T_SIO2, P.K_SIO2)] + \
       [(f"AlN {t*1e6:g} um", t, k) for t, k in zip(P.T_ALN, P.K_ALN_PLAN)]
print(f"{'strip':16s} {'k_film':>6s} {'G (W/K)':>9s} {'film %':>6s} {'L_d (mm)':>8s}")
LD = {}
for name, t, k in rows:
    G = P.G_SUB + k * t
    L = np.sqrt(G / ht); LD[name] = L
    print(f"{name:16s} {k:6.1f} {G:9.2e} {k*t/G*100:6.0f} {L*1e3:8.3f}")
for k in P.K_ALN_RANGE:
    for t in (0.5e-6, 4e-6):
        G = P.G_SUB + k * t
        print(f"  range check: AlN {t*1e6:g} um, k = {k:g}: L_d = {np.sqrt(G/ht)*1e3:.2f} mm, film {k*t/G*100:.0f} %")
P_coat = 0.3 * 1e-6
print(f"a 1 um black coat with k ~0.3 adds {P_coat:.1e} W/K: L_d,sub {L_sub*1e3:.2f} -> "
      f"{np.sqrt((P.G_SUB+P_coat)/ht)*1e3:.2f} mm (same coat on every strip, so it cancels in k_film)")

# ---------------------------------------------------------------- 3
head("3. Finite span: cold clamp at room temperature 10 mm away")
Lmax = LD["AlN 4 um"]
x = 3 * Lmax
corr = (1 - np.exp(-2 * (P.SPAN - x) / Lmax)) / (1 - np.exp(-2 * P.SPAN / Lmax))
print(f"longest L_d = {Lmax*1e3:.2f} mm, span/L_d = {P.SPAN/Lmax:.1f}; "
      f"at x = 3 L_d the profile is {abs(1-corr)*100:.2f} % below the pure exponential")

# ---------------------------------------------------------------- 4
head("4. Decay length from two points (worked example, 1 um AlN)")
x1, th1, x2, th2 = 0.5e-3, 5.22, 2.0e-3, 0.744
L = A.two_point_decay_length(x1, th1, x2, th2)
print(f"ln({th1}/{th2}) = {np.log(th1/th2):.3f};  L_d = {L*1e3:.3f} mm;  theta0 = {th1*np.exp(x1/L):.2f} K")

# ---------------------------------------------------------------- 5
head("5. Film conductivity from the decay lengths")
G = A.sheet_conductance(L, ht); Gs = A.sheet_conductance(0.28e-3, ht)
kA = A.k_film(L, 0.28e-3, 1e-6, ht)
print(f"G = h_tot L_d^2 = {G:.3e} W/K; G_sub = h_tot L_sub^2 (L_sub = 0.28 mm) = {Gs:.3e} W/K")
print(f"k_AlN = (G - G_sub)/t = {kA:.2f} W/mK")
LS = LD["SiO2 1 um"]
kS = A.k_film(LS, L_sub, P.T_SIO2, ht)
print(f"SiO2 strip: L_d = {LS*1e3:.3f} mm -> k_SiO2 = {kS:.2f} W/mK")
r = A.k_ratio(LD["AlN 1 um"], 1e-6, LS, P.T_SIO2, L_sub)
print(f"ratio k_AlN/k_SiO2 = {r:.2f} (h_tot cancels)")
for f in (0.75, 1.3):
    print(f"  if h_tot were x{f}: k_AlN x{f}, k_SiO2 x{f}, ratio still {r:.2f}")

# ---------------------------------------------------------------- 6
head("6. Uncertainty budget (1 sigma)")
rel_h = np.hypot(P.ERR_EPS, P.ERR_EPS) / (P.EPS_FRONT + P.EPS_BACK)
print(f"inputs: L_d +/-{P.REL_ERR_LD*100:.0f} %, t_film +/-{P.REL_ERR_T_FILM*100:.0f} %, "
      f"each eps +/-{P.ERR_EPS} -> h_tot +/-{rel_h*100:.1f} %")
for name, t, k in rows[1:]:
    e = A.k_rel_error(LD[name], L_sub)
    er = A.k_rel_error(LD[name], L_sub, rel_h=0)
    print(f"  {name:10s} k = {k:4.1f} +/- {k*e:.2f} W/mK ({e*100:.0f} %); without h_tot (for ratios) {er*100:.0f} %")
eA = A.k_rel_error(LD["AlN 1 um"], L_sub, rel_h=0); eS = A.k_rel_error(LS, L_sub, rel_h=0)
print(f"ratio AlN/SiO2 = {r:.1f} +/- {r*np.hypot(eA, eS):.1f}")

# ---------------------------------------------------------------- 7
head("7. Pixel size, optics and field of view")
dx = L_sub / P.PX_PER_LD
print(f"bare strip: L_d,sub = {L_sub*1e3:.3f} mm -> pixel <= L_d,sub/{P.PX_PER_LD} = {dx*1e6:.1f} um")
print(f"Wien peak at {P.T:.0f} K: {2898/P.T:.2f} um -> LWIR (8-14 um) camera")
for N in (1.0, 1.5):
    print(f"  Airy radius 1.22 lambda N (lambda 10 um, f/{N}) = {1.22*P.LAMBDA_IR*N*1e6:.0f} um")
fov = np.array(P.SENSOR) * P.PX_TARGET
print(f"field of view at {P.PX_TARGET*1e6:.0f} um/px, {P.SENSOR[0]}x{P.SENSOR[1]}: {fov[0]*1e3:.1f} x {fov[1]*1e3:.1f} mm "
      f"-> two 5 mm strips (film + bare reference) side by side, 3 L_d = {3*Lmax*1e3:.1f} mm along the longest strip")

# ---------------------------------------------------------------- 8
head("8. Air vs vacuum, and how good the vacuum must be")
ht_air = P.h_tot(h_extra_per_face=P.H_CONV_AIR)
L_air = np.sqrt(P.G_SUB / ht_air)
print(f"in air h_tot = {ht_air:.1f} W/m2K -> L_d,sub = {L_air*1e3:.2f} mm -> pixel <= {L_air/15*1e6:.0f} um")
# free-molecular gas conduction (Corruccini): h = a (g+1)/(g-1) sqrt(R/(8 pi M T)) p
a_acc, g, M, R = 0.8, 1.4, 0.029, 8.314
h_per_Pa = a_acc * (g + 1) / (g - 1) * np.sqrt(R / (8 * np.pi * M * P.T))
p5 = 0.05 * hf / h_per_Pa
print(f"residual gas, free-molecular: h_gas = {h_per_Pa:.2f} W/m2K per Pa per face; "
      f"under 5 % of h_face needs p < {p5:.2f} Pa ({p5/0.1333:.0f} mTorr)")
print("  rotary-vane rough pump (~0.1 Pa): fine; diaphragm pump (~100 Pa): not enough")

# ---------------------------------------------------------------- 9
head("9. The strip is one temperature through its thickness")
Bi = P.h_face(P.EPS_BACK) * P.T_SUB / P.K_SUB
a_sub = P.K_SUB / (P.RHO_SUB * P.CP_SUB)
d = P.T_SUB + 1e-6
print(f"Biot = h t/k = {Bi:.1e}; alpha_sub = {a_sub:.2e} m2/s; tau = d^2/4alpha = {d**2/(4*a_sub)*1e3:.2f} ms")
q = hb * P.THETA0_TARGET
print(f"top-bottom difference at a 10 K rise: q t/k = {q*P.T_SUB/P.K_SUB*1e3:.1f} mK")
print(f"edges: extra perimeter t/w = {P.T_SUB/P.STRIP_W*100:.2f} % of the face loss")

# ---------------------------------------------------------------- 10
head("10. Heater, power and timing")
Pmax = P.V_SUPPLY**2 / P.R_HEATER
Gpost = P.K_AL * P.POST[0] * P.POST[1] / P.POST[2]
duty = P.THETA0_TARGET * Gpost / Pmax
print(f"P = V^2/R = {Pmax:.2f} W at 100 % duty; Al post G = kA/L = {Gpost:.3f} W/K")
print(f"for a {P.THETA0_TARGET:.0f} K rise: P = {P.THETA0_TARGET*Gpost:.2f} W -> Arduino PWM duty {duty*100:.0f} %")
q_strip = P.STRIP_W * (P.G_SUB + 9.0 * 4e-6) * P.THETA0_TARGET / Lmax
print(f"heat into the most conductive strip: {q_strip*1e3:.1f} mW (vs {P.THETA0_TARGET*Gpost:.1f} W into the post)")
C_clamp = 8960 * 385 * (2 * 5e-3 * 10e-3 * 1.5e-3) + 2e-3 * 900
C_strip = P.RHO_SUB * P.CP_SUB * P.T_SUB + P.RHO_ALN * P.CP_ALN * 4e-6
print(f"clamp + resistor C = {C_clamp:.1f} J/K, tau = C/G = {C_clamp/Gpost:.0f} s; "
      f"strip tau = C''/h_tot = {C_strip/ht:.1f} s -> wait ~2 min after switching")

# ---------------------------------------------------------------- 11
head("11. Camera noise and averaging")
N, Mrows = 300, 200
s = P.NETD * np.sqrt(2) / np.sqrt(N * Mrows)
print(f"{N} on + {N} off frames ({N/P.FPS:.0f} s each), {Mrows} rows across the strip: "
      f"sigma_theta = {s*1e3:.2f} mK; signal at 3 L_d = {P.THETA0_TARGET*np.exp(-3)*1e3:.0f} mK")

# ---------------------------------------------------------------- 12
head("12. Why thin-film AlN is far below bulk (kinetic theory, grain-boundary scattering)")
vL, vT = 11000, 6300
v = (3 / (1 / vL**3 + 2 / vT**3)) ** (1 / 3)
C = P.RHO_ALN * P.CP_ALN
Lb = 3 * 285 / (C * v)
print(f"k = (1/3) C v Lambda; v = {v:.0f} m/s; bulk mean free path (gray) = {Lb*1e9:.0f} nm")
for dg in (1, 2, 5, 20):
    Le = 1 / (1 / Lb + 1 / (dg * 1e-9))
    print(f"  grain {dg:2d} nm: Lambda = {Le*1e9:.1f} nm, k ~ {C*v*Le/3:.0f} W/mK")

# ---------------------------------------------------------------- 13
head("13. Film stress and curl of one-sided strips (thermal mismatch, Timoshenko bilayer)")
de = (P.CTE_SUB - P.CTE_ALN) * (P.T_DEP - P.T)
sf = P.E_ALN / (1 - P.NU_ALN) * de
print(f"mismatch strain = {de:.2e}; fully constrained film stress = {sf/1e9:.2f} GPa (compressive)")
Ef, Es = P.E_ALN / (1 - P.NU_ALN), P.E_SUB / (1 - P.NU_SUB)
for tf in P.T_ALN:
    m, n = tf / P.T_SUB, Ef / Es
    kap = 6 * de * (1 + m)**2 / ((tf + P.T_SUB) * (3 * (1 + m)**2 + (1 + m * n) * (m**2 + 1 / (m * n))))
    print(f"  AlN {tf*1e6:g} um on one side: curl radius {1/kap*1e3:.1f} mm")

# ---------------------------------------------------------------- 14
head("14. Why not a silicon wafer or a glass slide")
for name, Gs_ in [("7.5 um polyimide", P.G_SUB), ("1 mm glass (k 1.4)", 1.4 * 1e-3),
                  ("525 um Si (k 150)", 150 * 525e-6)]:
    print(f"  1 um AlN (k 6) on {name:20s}: film carries {6e-6/(Gs_+6e-6)*100:.3g} % of the sideways heat")
