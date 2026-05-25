import numpy as np
import matplotlib.pyplot as plt
import os

# =====================================================================
# OHM Model: Memory Survival Analysis (Phase 2)
# Evaluates T_v1(t) vs N_rescatter(t) for highest coupling
# =====================================================================

SCALE = "1.50" # Use the maximum coupling for the clearest signal

zpc_file = f"prod_v{SCALE}/output/ohm_time_evolution_v{SCALE}.dat"
art_file = f"prod_v{SCALE}/output/ohm_art_time_evolution_v{SCALE}.dat"

if not os.path.exists(zpc_file) or not os.path.exists(art_file):
    print(f"Error: Missing data for scale {SCALE}")
    exit(1)

zpc_data = np.loadtxt(zpc_file)
art_data = np.loadtxt(art_file)

# Extract final partonic state as the reference "memory" (t = 15.0)
t_zpc = zpc_data[:, 0]
idx_zpc = np.abs(t_zpc - 15.0).argmin()
dv1_q_final = zpc_data[idx_zpc, 8] - zpc_data[idx_zpc, 10]

# Extract ART time evolution
t_art = art_data[:, 0]
rcoll = art_data[:, 1]
dv1_p = art_data[:, 4] - art_data[:, 5]
dv1_k = art_data[:, 8] - art_data[:, 9]

# Calculate dynamic memory survival
if abs(dv1_q_final) > 1e-6:
    T_proton_t = dv1_p / dv1_q_final
    T_kaon_t   = dv1_k / dv1_q_final
else:
    T_proton_t = np.zeros_like(t_art)
    T_kaon_t   = np.zeros_like(t_art)

# Smooth the curves for clean plotting since differential tracking can have noise
def smooth(y, box_pts):
    box = np.ones(box_pts)/box_pts
    y_smooth = np.convolve(y, box, mode='same')
    return y_smooth

# We use a modest smoothing window to preserve physical features
T_proton_smooth = smooth(T_proton_t, 3)
T_kaon_smooth   = smooth(T_kaon_t, 3)

# =====================================================================
# Plot: Memory Survival vs Cumulative Rescattering
# =====================================================================
plt.figure(figsize=(10, 7))

# Plot against R_coll (proxy for collision depth)
plt.plot(rcoll, T_proton_smooth, 'r-', linewidth=3, label=r'Proton Memory $T_{v1}(p)$')
plt.plot(rcoll, T_kaon_smooth, 'b-', linewidth=3, label=r'Kaon Memory $T_{v1}(K)$')

# Fill areas to highlight the survival gap
plt.fill_between(rcoll, T_proton_smooth, T_kaon_smooth, color='purple', alpha=0.1, label='Meson-Baryon Memory Gap')

plt.axhline(1.0, color='black', linestyle='--', alpha=0.8)
plt.text(rcoll[-1]*0.8, 1.02, '100% Memory Preservation', fontsize=12)

plt.axhline(0.0, color='gray', linestyle='--', alpha=0.6)

plt.xlabel(r'Cumulative Hadronic Rescattering $R_{coll}$', fontsize=16)
plt.ylabel(r'Flow Memory Survival $T_{v1}$', fontsize=16)
plt.title(f'Dynamical Memory Attenuation ($\\alpha_V = {SCALE}$)', fontsize=18)
plt.legend(fontsize=14)
plt.grid(True, alpha=0.3)

# Limit x to where collisions actually happen (R_coll saturates at late times)
max_rcoll = np.max(rcoll)
plt.xlim(0, max_rcoll * 1.05)
plt.ylim(-0.1, 1.2)

plt.tight_layout()
plt.savefig('ana/memory_survival.png', dpi=300)

print("Saved Memory Survival plot to ana/memory_survival.png")
