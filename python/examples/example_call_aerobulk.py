"""Example: AeroBulk from Python (pip install . in AeroBulk's root, then python example_call_aerobulk.py)

1. Turbulent fluxes with aerobulk.model, for the cases of src/tests/example_call_aerobulk.f90
   (same results as bin/example_call_aerobulk.x): an unstable and a stable surface layer.
2. Transfer coefficients with aerobulk.turb, as a function of the wind speed, for all algorithms;
   plotted to transfer_coefficients.png if matplotlib is installed.
"""

import numpy as np

import aerobulk

rt0 = 273.15  # 0 deg C in K

print(f"AeroBulk {aerobulk.__version__}")

# 1. Fluxes: two points, both SST 22 deg C, air 20 deg C (unstable) and 25 deg C (stable)
zt, zu = 2.0, 10.0  # heights of temperature/humidity and of wind [m]
sst = np.full(2, rt0 + 22.0)  # [K]
t_air = rt0 + np.array([20.0, 25.0])  # absolute air temperature at zt [K]
q_air = np.full(2, 0.012)  # specific humidity at zt [kg/kg]
u, v = np.full(2, 5.0), np.zeros(2)  # wind at zu [m/s]
slp = np.full(2, 101000.0)  # sea level pressure [Pa]
rad_sw, rad_lw = np.zeros(2), np.full(2, 350.0)  # night, downwelling radiation [W/m2]

results = {}
for algo in aerobulk.ALGORITHMS:
    skin = algo in ("coare3p0", "coare3p6", "ecmwf")  # cool skin only with these
    results[algo] = aerobulk.model(algo, zt, zu, sst, t_air, q_air, u, v, slp, niter=10,
                                   skin=skin, rad_sw=rad_sw, rad_lw=rad_lw)

print()
print(f"{'':10s} {'QH':>8s} {'QL':>8s} {'Evap':>8s} {'Tau':>8s} {'T_skin':>8s}")
print(f"{'':10s} {'W/m2':>8s} {'W/m2':>8s} {'mm/day':>8s} {'N/m2':>8s} {'deg C':>8s}")
for case, i in (("unstable", 0), ("stable", 1)):
    print(f"--- {case}: SST {sst[i] - rt0:.0f} deg C, air {t_air[i] - rt0:.0f} deg C, wind {np.hypot(u[i], v[i]):.0f} m/s")
    for algo, r in results.items():
        tau = np.hypot(r["Tau_x"][i], r["Tau_y"][i])
        t_skin = f"{r['T_s'][i] - rt0:8.3f}" if "T_s" in r else f"{'':8s}"
        print(f"{algo:10s} {r['QH'][i]:8.2f} {r['QL'][i]:8.2f} {r['Evap'][i] * 86400:8.3f} {tau:8.4f} {t_skin}")

# 2. Transfer coefficients against the wind speed (all heights 10 m, slightly unstable)
wind = np.linspace(0.5, 30.0, 60)
T_s, t_zt = rt0 + 20.0, rt0 + 19.0  # SST and potential air temperature [K]
q_s, q_zt = 0.0144, 0.010  # specific humidity at the surface (~0.98 q_sat(SST)) and in the air [kg/kg]
coef = {algo: aerobulk.turb(algo, 10.0, 10.0, T_s, t_zt, q_s, q_zt, wind) for algo in aerobulk.ALGORITHMS}

print()
print("Drag coefficient Cd x 1000 at 10 m")
print(f"{'wind m/s':10s}" + "".join(f"{algo:>10s}" for algo in coef))
for w in (2.0, 5.0, 10.0, 20.0, 30.0):
    i = np.argmin(np.abs(wind - w))
    print(f"{wind[i]:10.1f}" + "".join(f"{c['Cd'][i] * 1e3:10.3f}" for c in coef.values()))

try:
    import matplotlib.pyplot as plt
except ImportError:
    print("\n(matplotlib is not installed: no plot)")
else:
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharex=True)
    for ax, k in zip(axes, ("Cd", "Ch", "Ce")):
        for algo, c in coef.items():
            ax.plot(wind, c[k] * 1e3, label=algo)
        ax.set_xlabel("wind speed at 10 m [m/s]")
        ax.set_ylabel(f"{k} x 1000")
        ax.grid(alpha=0.3)
    axes[0].legend()
    fig.tight_layout()
    fig.savefig("transfer_coefficients.png", dpi=100)
    print("\nPlot: transfer_coefficients.png")
