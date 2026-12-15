
"""
Electrical method of Ra-Nu analysis for natural convection around an Ohmic
resistor, modelled as a horizontal cylinder (Imperial Year 1 summer project).
Uncalibrated are assumed instrument resolution (thermocouples not calibrated); original lab records lost.
"""


import numpy as np
from scipy.stats import linregress
import matplotlib.pyplot as plt
import pandas as pd

# Constants
D = 7.74e-3   # m, Vernier caliper (resistor diameter)
L = 24.1e-3   # m, Vernier caliper (submerged resistor length)
g = 9.81
surface_area = np.pi*D*L

df = pd.read_csv('data/temp_steady_state.csv')
P = df["P (W)"].to_numpy()

t_surface = df["T_surface"].to_numpy()
t_ambient = df["T_ambient"].to_numpy()
delta_t = t_surface - t_ambient
t_film = (t_surface + t_ambient) / 2 + 273.15


# Reading the relevant columns of the frame
table_prop = pd.read_csv("data/properties_water.csv")

t_table = table_prop["T"].to_numpy()
beta_table = table_prop["beta (K^-1)"].to_numpy()
visc_table = table_prop["nu (m^2/s)"].to_numpy()
alpha_table = table_prop["alpha (m^2/s)"].to_numpy()
k_table = table_prop["k (W/(mK))"].to_numpy()

def interp_coeffs(temp):
    beta = np.interp(temp, t_table, beta_table)
    visc = np.interp(temp, t_table, visc_table)
    alpha = np.interp(temp, t_table, alpha_table)
    k = np.interp(temp, t_table, k_table)
    return beta, visc, alpha, k


def get_ra(delta_t, beta, visc, alpha):
    ra = (g*beta*delta_t*D**3) / (visc*alpha)
    return ra


def get_nusselt(P, A, delta_t, k):
    h = P / (A*delta_t)
    nusselt = h*D/k
    return nusselt


def churchill_chu(rayleigh, Pr):  # getting expected Nu from Churchill-Chu
    nu_churchill = (0.6 + (0.387*rayleigh**(1/6)) / (1 + (0.559/Pr)**(9/16))**(8/27) )**2
    return nu_churchill


# Obtaining arrays for Ra and Nu
beta, visc, alpha, k = interp_coeffs(t_film)
rayleigh = get_ra(delta_t, beta, visc, alpha)
nusselt = get_nusselt(P, surface_area, delta_t, k)

rayleigh_log = np.log10(rayleigh)
nusselt_log = np.log10(nusselt)


# Finding ratio between actual Nu and expected Nu from Churchill-Chu
Pr = visc / alpha
nusselt_cc_points = churchill_chu(rayleigh, Pr)
ratio = nusselt / nusselt_cc_points

# Displaying this ratio for each corresponding power level used
for p, r in zip(P, ratio):
    print(f"P = {p:.1f}W    Nu/Nu_CC = {r:.2f}")


# Making coefficients to form a smooth curve for the expected Ra-Nu Churchill-Chu plot
pr_mean = Pr.mean()   # Mean can be used here since Pr only ranges between 6.2-6.6, effect on curve is negligible
# Checks
# print(f"Min Pr = {Pr.min():.2f}")
# print(f"Max Pr = {Pr.max():.2f}")
# print(f"Pr spread = {Pr.std():.2f}")
rayleigh_line = np.logspace(np.log10(rayleigh.min()), np.log10(rayleigh.max()), 100)
nusselt_cc = churchill_chu(rayleigh_line, pr_mean)


# Propagating errors for Ra and Nu
dT_thermo = 1.0   # celsius, uncalibrated error of thermocouple
d_delta_t = np.sqrt(2) * dT_thermo   # two thermocouples used
dD = 0.02e-3   # m, Vernier caliper used
dL = 1.0e-3   # m, submerged length estimate
dP_relative = 0.02   # estimated bench percentage error
                     # on power supply

sigma_ra = rayleigh*np.sqrt((d_delta_t/delta_t)**2 + (3*dD/D)**2)
sigma_nu = nusselt*np.sqrt(dP_relative**2 + (dL/L)**2 + (d_delta_t/delta_t)**2)


# Obtaining fit values for slope n
# This is unweighted fit, which ignores error bars; stderr reflects statistical scatter only
fit = linregress(rayleigh_log, nusselt_log)


n = fit.slope
C = 10**fit.intercept
print(f"n = {n:.3f} ± {fit.stderr:.3f}")
print(f"C = {C:.3f}")
print(f"R² = {fit.rvalue**2:.3f}")


# Plot log-log graph of Ra-Nu
fig, ax = plt.subplots()
ax.errorbar(rayleigh, nusselt, xerr=sigma_ra, 
            yerr=sigma_nu, fmt='o', capsize=3, 
            alpha=0.8, elinewidth=1, 
            markersize=5, label="Measured")
ax.plot(rayleigh_line, C*rayleigh_line**n, label=f"Fit: n = {n:.2f}")
ax.plot(rayleigh_line, nusselt_cc, label="Churchill-Chu, n ≈ 0.25")
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel("Ra")
ax.set_ylabel("Nu")
ax.set_title("Ra-Nu: electrical method vs Churchill Chu")
ax.grid(True, which='both', alpha=0.2)
ax.legend()

fig.tight_layout()
fig.savefig("figures/nu_ra.png", dpi=150)
plt.show()