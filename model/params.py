"""Planning parameters for the AlN / SiO2 strip measurement.

Every number in the README comes from these values through calc.py and figures.py.
Values marked "planning" are estimates we will replace with measurements.
"""
import numpy as np

# ---- physical constants
SIGMA = 5.670e-8          # Stefan-Boltzmann constant, W/m^2K^4
T = 300.0                 # strip temperature, K (room temperature; rises are only ~10 K)

# ---- surfaces (one coated face)
EPS_FRONT = 0.95          # black coating over the film, camera side
EPS_BACK = 0.95           # back face = bare substrate; planning value, measured with the camera
H_CONV_AIR = 8.0          # natural convection per face in air, W/m^2K (estimate)

# ---- substrate (choice still open; numbers assume a 7.5 um polyimide film)
K_SUB = 0.12              # W/mK
T_SUB = 7.5e-6            # m
RHO_SUB, CP_SUB = 1420.0, 1090.0
E_SUB, NU_SUB, CTE_SUB = 2.5e9, 0.34, 20e-6

# ---- films
T_SIO2 = 1e-6             # m
K_SIO2 = 1.3              # W/mK, planning (thin PECVD SiO2 is ~1.0-1.4)
T_ALN = np.array([0.5, 1, 2, 4]) * 1e-6          # m, the thickness series
K_ALN_PLAN = np.array([4.5, 6.0, 7.5, 9.0])       # W/mK, planning hypothesis: k rises with grain size
K_ALN_RANGE = (3.0, 10.0)                         # W/mK, planning range for thin-film AlN
RHO_ALN, CP_ALN = 3260.0, 740.0
E_ALN, NU_ALN, CTE_ALN = 200e9, 0.24, 4.5e-6
T_DEP = 300 + 273.0       # deposition temperature, K (planning; confirm with Nano3)

# ---- strip and rig
STRIP_W = 5e-3            # m
STRIP_L = 20e-3           # m (5 mm in each clamp)
SPAN = 10e-3              # m, free span between heater clamp and cold clamp
R_HEATER, V_SUPPLY = 47.0, 12.0
K_AL = 200.0              # aluminum post, W/mK
POST = (3e-3, 3e-3, 12e-3)
THETA0_TARGET = 10.0      # K, temperature rise at the heater clamp

# ---- camera
NETD = 0.05               # K per frame, typical uncooled microbolometer
FPS = 9.0                 # frames/s (typical export limit)
SENSOR = (640, 480)       # pixels (camera model still to be confirmed)
PX_TARGET = 20e-6         # m per pixel with the close-up lens
PX_PER_LD = 15            # our own target: pixels per decay length
LAMBDA_IR = 10e-6         # m, middle of the 8-14 um band

# ---- uncertainty budget (planning)
REL_ERR_LD = 0.03         # decay-length fit + strip-to-strip scatter
REL_ERR_T_FILM = 0.03     # profilometer / ellipsometer on the witness piece
ERR_EPS = 0.03            # each emissivity after the camera-vs-thermocouple check


def h_face(eps, T=T):
    """Linearized radiative loss of one face, W/m^2K."""
    return 4 * eps * SIGMA * T**3


def h_tot(eps_front=EPS_FRONT, eps_back=EPS_BACK, T=T, h_extra_per_face=0.0):
    """Total loss of the strip, both faces: h_front + h_back."""
    return h_face(eps_front, T) + h_face(eps_back, T) + 2 * h_extra_per_face


G_SUB = K_SUB * T_SUB     # W/K, sheet conductance of the bare substrate
