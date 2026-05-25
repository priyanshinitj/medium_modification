#!/usr/bin/env python3
"""
OHM Model: Pilot Statistics Validation
=======================================
Compares the 50-event run at α_V=1.0 to the new 500-event pilot
run at α_V=1.0 to demonstrate statistical stabilization.
"""
import numpy as np
import matplotlib.pyplot as plt
import os

# Load new 500-event data
pilot_file = 'ana/ohm_time_evolution_merged.dat'
pilot_data = np.loadtxt(pilot_file)

# Load old 50-event data (if available)
old_file = 'ana/scan_v1.00/ohm_time_evolution.dat'
has_old = os.path.exists(old_file)
if has_old:
    old_data = np.loadtxt(old_file)

plt.rcParams.update({'font.family': 'serif', 'font.size': 13})
fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
fig.suptitle(r'OHM Validation: 50-Event vs 500-Event Statistics ($\alpha_V=1.0$)', 
             fontsize=16, fontweight='bold', y=1.02)

# Panel 1: Density Evolution
ax = axes[0]
if has_old:
    ax.plot(old_data[:, 1], old_data[:, 2], '-', color='#e63946', alpha=0.4, lw=2, label='50 Events (Old)')
ax.plot(pilot_data[:, 1], pilot_data[:, 2], '-', color='#1d3557', lw=2.5, label='500 Events (KEKCC Pilot)')

ax.set_xlabel(r'$t$ [fm/$c$]')
ax.set_ylabel(r'$\rho_{B,\mathrm{max}}(t)$ [fm$^{-3}$]')
ax.set_title('(a) Peak Density Evolution')
ax.axhline(0.16, color='gray', ls='--', lw=1, zorder=0)
ax.legend()
ax.grid(alpha=0.3)
ax.set_xlim(0, 30)

# Panel 2: v1 Splitting Evolution
ax2 = axes[1]
if has_old:
    # dv1 = v1_q - v1_qbar
    old_dv1 = old_data[:, 5] - old_data[:, 7]
    ax2.plot(old_data[:, 1], old_dv1, '-', color='#e63946', alpha=0.4, lw=2, label='50 Events (Old)')

pilot_dv1 = pilot_data[:, 5] - pilot_data[:, 7]
ax2.plot(pilot_data[:, 1], pilot_dv1, '-', color='#1d3557', lw=2.5, label='500 Events (KEKCC Pilot)')

ax2.set_xlabel(r'$t$ [fm/$c$]')
ax2.set_ylabel(r'$\Delta v_1(t)$ (mid-rapidity)')
ax2.set_title(r'(b) Directed Flow Splitting $\Delta v_1$')
ax2.axhline(0, color='gray', ls='-', lw=1, zorder=0)
ax2.legend()
ax2.grid(alpha=0.3)
ax2.set_xlim(0, 30)

plt.tight_layout()
outpath = 'ana/ohm_pilot_validation.png'
plt.savefig(outpath, dpi=200, bbox_inches='tight')
print(f"Saved validation plot to {outpath}")

# Print summary
print("\n" + "="*50)
print("  Statistics Summary: α_V = 1.0")
print("="*50)
print(f"{'Observable':<20s} | {'50 Evts':<10s} | {'500 Evts':<10s}")
print("-"*50)

def late_mean(data, col, t_col=1, t_min=15.0):
    mask = data[:, t_col] > t_min
    return np.mean(data[mask, col])

if has_old:
    old_rho = np.max(old_data[:, 2])
    old_dv1_val = late_mean(old_data, 5) - late_mean(old_data, 7)
else:
    old_rho = old_dv1_val = float('nan')

new_rho = np.max(pilot_data[:, 2])
new_dv1_val = late_mean(pilot_data, 5) - late_mean(pilot_data, 7)

print(f"{'Peak Density':<20s} | {old_rho:10.4f} | {new_rho:10.4f}")
print(f"{'Late-Time Δv1':<20s} | {old_dv1_val:10.4f} | {new_dv1_val:10.4f}")
print("="*50)
