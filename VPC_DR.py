import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Cursor

# =========================
# Unit conversion constants
# =========================
PA_TO_PSI = 0.000145038      # N/m² → lbf/in²
HP_PER_WATT = 1 / 745.7
LBF_PER_NEWTON = 1 / 4.44822

# --- Ranges for the axes (SI internally) ---
DL = np.linspace(1, 400, 400)
WL = np.linspace(1, 400, 400)

# =================
# Standard inputs
# =================
rho = 1.225
mass = 1.587
W = mass * 9.81
FOM = 0.8
ki = 1.11
Vy = 0.5

# =================
# Airfoil / wing
# =================
b = 1
name = input("Enter name of airfoil: ")
t = 0.1252
X = 0.198
Re = 200000

AR = ((b ** 2) * WL) / W
e = 1 / (1 + 0.142 + 0.0062 * AR * ((10 * t) ** 0.33) + 0.1 / ((4 + AR) ** 0.8))
V_stall = 10
k = 1 / (np.pi * e * AR)

V_inf = 1.5 * V_stall
M = V_inf / 343
q = 0.5 * rho * V_inf ** 2

kf = (1 + (0.6 * t) / X + 100 * (t ** 4)) * (1.34 * (M ** 0.18))
Cdo = 0.074 / (Re ** 0.2)
Cdmin = 2 * Cdo * (1 + kf)

CL_max = 1.639

# =================
# Rotor inputs
# =================
CD = Cdo + 4 * k * (WL ** 2) / (rho ** 2 * V_inf ** 4)
N = 3
c = 0.003
n = 20000 * (2 * np.pi) / 60

# =================
# Derived parameters
# =================
sol = (N * c * np.sqrt(DL)) / np.sqrt(np.pi * W)
V_tip = n * np.sqrt(W / (np.pi * DL))
mu = V_inf / V_tip

# =================
# Power loading (SI)
# =================
PL2 = (FOM * np.sqrt((2 * rho) / DL))

PL3 = 1 / (
    Vy - (ki * Vy / 2)
    + (ki / 2) * np.sqrt(Vy ** 2 + (2 * DL / rho))
    + (rho * (V_tip ** 3) / DL) * (sol * Cdo / 8)
)

PL1 = 1 / (
    (ki * np.sqrt((-V_inf ** 2 / 2) + np.sqrt((V_inf ** 4) / 4 + (DL / (2 * rho)))))
    + ((rho * (V_tip ** 3) / DL) * ((sol * Cdo) / 8) * (1 + 4.6 * (mu ** 2)))
    + ((0.5 * rho * (V_inf ** 2) * Cdo) / WL)
    + ((2 * k * WL) / (rho * V_inf))
)

# =========================
# Convert for plotting
# =========================
WL_imp = WL * PA_TO_PSI
DL_imp = DL * PA_TO_PSI

PL1_imp = PL1 * (HP_PER_WATT / LBF_PER_NEWTON)
PL2_imp = PL2 * (HP_PER_WATT / LBF_PER_NEWTON)
PL3_imp = PL3 * (HP_PER_WATT / LBF_PER_NEWTON)

# =================
# Plot
# =================
fig, ax1 = plt.subplots(figsize=(10, 6))

ax1.plot(PL1_imp, WL_imp, color='#423D91', linewidth=2, label="PL1: Cruise / Transition")
ax1.set_xlabel("Power Loading (hp/lbf)")
ax1.set_ylabel("Wing Loading W/S (lbf/in²)", color='#423D91')
ax1.tick_params(axis='y', labelcolor='#423D91')
ax1.grid(True)

ax2 = ax1.twinx()
ax2.plot(PL2_imp, DL_imp, color='#8574FF', linewidth=2, label="PL2: Hover")
ax2.plot(PL3_imp, DL_imp, linestyle='--', color='#635CDC', linewidth=2, label="PL3: Vertical Climb")
ax2.set_ylabel("Disc Loading DL (lbf/in²)", color='#8574FF')
ax2.tick_params(axis='y', labelcolor='#8574FF')

# =================
# Stall limit
# =================
WS_stall = 104
WS_stall_imp = WS_stall * PA_TO_PSI

ax1.axhline(
    WS_stall_imp,
    color='#2D2962',
    linestyle='--',
    linewidth=2,
    label=f"Stall Limit @ {WS_stall_imp:.4f} lbf/in²"
)

# =================
# BIG legend
# =================
lines_1, labels_1 = ax1.get_legend_handles_labels()
lines_2, labels_2 = ax2.get_legend_handles_labels()

ax1.legend(
    lines_1 + lines_2,
    labels_1 + labels_2,
    loc='upper right',
    fontsize=13,
    frameon=True,
    framealpha=0.97,
    borderpad=1.2,
    labelspacing=0.9,
    handlelength=3.0
)

plt.title("Power Loading Constraint Diagram (Imperial Units) " + name)
plt.show()
