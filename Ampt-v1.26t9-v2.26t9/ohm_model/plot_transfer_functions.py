import numpy as np
import matplotlib.pyplot as plt
import os
import glob

# =====================================================================
# OHM Model: Transfer Function Analysis (Phase 2)
# Evaluates T_v1 = Delta v1_hadron / Delta v1_parton
# =====================================================================

SCALES = ["0.00", "0.25", "0.50", "0.65", "0.75", "1.00", "1.25", "1.50"]
alpha_vals = [float(s) for s in SCALES]

dv1_parton_final = []
dv1_proton_final = []
dv1_kaon_final   = []

T_proton = []
T_kaon = []

for scale in SCALES:
    zpc_file = f"prod_v{scale}/output/ohm_time_evolution_v{scale}.dat"
    art_file = f"prod_v{scale}/output/ohm_art_time_evolution_v{scale}.dat"
    
    if not os.path.exists(zpc_file) or not os.path.exists(art_file):
        print(f"Missing data for scale {scale}")
        dv1_parton_final.append(np.nan)
        dv1_proton_final.append(np.nan)
        dv1_kaon_final.append(np.nan)
        T_proton.append(np.nan)
        T_kaon.append(np.nan)
        continue
        
    zpc_data = np.loadtxt(zpc_file)
    art_data = np.loadtxt(art_file)
    
    # Extract final partonic state (t = 15.0)
    # ZPC cols: 0:t, 1:rho, 2:U, 3:gradU, 4:v1q_mid, 5:v2q_mid, 6:v1qbar_mid, 7:v2qbar_mid, 8:v1q_fwd, 9:v2q_fwd, 10:v1qbar_fwd, 11:v2qbar_fwd
    t_zpc = zpc_data[:, 0]
    idx_zpc = np.abs(t_zpc - 15.0).argmin()
    dv1_q = zpc_data[idx_zpc, 8] - zpc_data[idx_zpc, 10]
    
    # Extract final hadronic state (t = 100.0)
    # ART cols: 0:t, 1:rcoll, 2:v1p_mid, 3:v1pbar_mid, 4:v1p_fwd, 5:v1pbar_fwd, 6:v1kp_mid, 7:v1km_mid, 8:v1kp_fwd, 9:v1km_fwd
    t_art = art_data[:, 0]
    idx_art = np.abs(t_art - 100.0).argmin()
    dv1_p = art_data[idx_art, 4] - art_data[idx_art, 5]
    dv1_k = art_data[idx_art, 8] - art_data[idx_art, 9]
    
    dv1_parton_final.append(dv1_q)
    dv1_proton_final.append(dv1_p)
    dv1_kaon_final.append(dv1_k)
    
    # Compute Transfer Functions
    if abs(dv1_q) > 1e-6:
        T_proton.append(dv1_p / dv1_q)
        T_kaon.append(dv1_k / dv1_q)
    else:
        T_proton.append(np.nan)
        T_kaon.append(np.nan)

# =====================================================================
# Plot 1: Absolute Flow Splittings vs Coupling
# =====================================================================
plt.figure(figsize=(9, 7))
plt.plot(alpha_vals, dv1_parton_final, 'ko-', markersize=8, linewidth=2, label=r'Parton $\Delta v_1 (q - \bar{q})$')
plt.plot(alpha_vals, dv1_proton_final, 'ro-', markersize=8, linewidth=2, label=r'Proton $\Delta v_1 (p - \bar{p})$')
plt.plot(alpha_vals, dv1_kaon_final, 'bo-', markersize=8, linewidth=2, label=r'Kaon $\Delta v_1 (K^+ - K^-)$')

plt.axhline(0, color='gray', linestyle='--', alpha=0.6)
plt.xlabel(r'Vector Coupling $\alpha_V$', fontsize=16)
plt.ylabel(r'Directed Flow Splitting $\Delta v_1$ (Forward)', fontsize=16)
plt.title('Absolute Flow Splitting Generation and Survival', fontsize=18)
plt.legend(fontsize=14)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('ana/absolute_flow_splittings.png', dpi=300)

# =====================================================================
# Plot 2: Transfer Functions vs Coupling
# =====================================================================
plt.figure(figsize=(9, 7))
plt.plot(alpha_vals, T_proton, 'rs-', markersize=10, linewidth=2, label=r'$T_{v1}(p) = \Delta v_1(p)/\Delta v_1(q)$')
plt.plot(alpha_vals, T_kaon, 'bs-', markersize=10, linewidth=2, label=r'$T_{v1}(K) = \Delta v_1(K)/\Delta v_1(q)$')

plt.axhline(1.0, color='black', linestyle='--', alpha=0.8, label='Perfect Memory ($T=1$)')
plt.axhline(0.0, color='gray', linestyle='--', alpha=0.6, label='Total Loss ($T=0$)')

plt.xlabel(r'Vector Coupling $\alpha_V$', fontsize=16)
plt.ylabel(r'Flow Memory Transfer Function $T_{v1}$', fontsize=16)
plt.title('Cross-Phase Flow Memory Survival', fontsize=18)
plt.legend(fontsize=14)
plt.grid(True, alpha=0.3)
plt.ylim(-0.1, 1.2)
plt.tight_layout()
plt.savefig('ana/transfer_functions.png', dpi=300)

print("Saved Transfer Function plots to ana/absolute_flow_splittings.png and ana/transfer_functions.png")
