import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import glob
import os

# --- Style Settings ---
plt.style.use('seaborn-v0_8-whitegrid')
plt.rcParams.update({
    'font.size': 14,
    'axes.labelsize': 16,
    'axes.titlesize': 18,
    'xtick.labelsize': 14,
    'ytick.labelsize': 14,
    'legend.fontsize': 12,
    'figure.titlesize': 20,
    'font.family': 'serif'
})

# --- Data Loading ---
data_dir = 'ana'
scales = ["0.00", "0.25", "0.50", "0.65", "0.75", "1.00", "1.25", "1.50"]
colors = plt.cm.viridis(np.linspace(0, 1, len(scales)))

datasets = {}
for scale in scales:
    filepath = os.path.join(data_dir, f'ohm_production_v{scale}.dat')
    if os.path.exists(filepath):
        datasets[scale] = np.loadtxt(filepath)
    else:
        print(f"Warning: Missing data for scale {scale}")

if not datasets:
    print("No data found!")
    exit()

# --- Plotting Setup ---
fig = plt.figure(figsize=(16, 12))
gs = GridSpec(2, 2, figure=fig)
ax1 = fig.add_subplot(gs[0, 0])  # Density
ax2 = fig.add_subplot(gs[0, 1])  # Vector Potential
ax3 = fig.add_subplot(gs[1, :])  # Flow Splitting

# --- Plot 1: Maximum Baryon Density ---
for i, scale in enumerate(scales):
    if scale not in datasets: continue
    data = datasets[scale]
    t = data[:, 0]
    rho = data[:, 1]
    ax1.plot(t, rho, label=rf'$\alpha_V = {scale}$', color=colors[i], linewidth=2.5)

ax1.set_xlabel('Time [fm/c]')
ax1.set_ylabel(r'$\rho_B^{\max}$ [fm$^{-3}$]')
ax1.set_title('Baryon Density Saturation (Backreaction)')
ax1.set_xlim(0, 20)
ax1.legend(loc='upper right', frameon=True, fancybox=True, shadow=True)

# --- Plot 2: Mean Vector Potential ---
for i, scale in enumerate(scales):
    if scale not in datasets: continue
    data = datasets[scale]
    t = data[:, 0]
    uv = data[:, 2] * 1000  # Convert GeV to MeV
    ax2.plot(t, uv, color=colors[i], linewidth=2.5)

ax2.set_xlabel('Time [fm/c]')
ax2.set_ylabel(r'$\langle U_V \rangle$ [MeV]')
ax2.set_title('Mean Vector Potential Strength')
ax2.set_xlim(0, 20)

# --- Plot 3: Forward Flow Splitting (Dv1) ---
for i, scale in enumerate(scales):
    if scale not in datasets: continue
    data = datasets[scale]
    t = data[:, 0]
    
    # Columns: 8=v1_q_fwd, 10=v1_qbar_fwd
    v1_q = data[:, 8]
    v1_qbar = data[:, 10]
    dv1 = v1_q - v1_qbar
    
    # Apply a slight smoothing for visual clarity on Dv1 (5-point moving average)
    if len(dv1) > 5:
        dv1_smooth = np.convolve(dv1, np.ones(5)/5, mode='valid')
        t_smooth = t[2:-2]
        ax3.plot(t_smooth, dv1_smooth, color=colors[i], linewidth=2.5)
    else:
        ax3.plot(t, dv1, color=colors[i], linewidth=2.5)

ax3.set_xlabel('Time [fm/c]')
ax3.set_ylabel(r'$\Delta v_1 (q - \bar{q})$')
ax3.set_title('Causal Development of Directed Flow Splitting ($0.5 < |y| < 1.0$)')
ax3.set_xlim(0, 20)
ax3.axhline(0, color='black', linestyle='--', alpha=0.5)

plt.suptitle('OHM Diagnostic Production Campaign: 7.7 GeV Au+Au (50k Events / Config)', y=0.98)
plt.tight_layout()
plt.savefig('ana/ohm_production_results.png', dpi=300, bbox_inches='tight')
print("Saved publication plot to ana/ohm_production_results.png")
