import numpy as np
import matplotlib.pyplot as plt

# Load ZPC data (Quarks)
zpc_data = np.loadtxt('ana/ohm_time_evolution.dat')
zpc_t = zpc_data[:, 1]
zpc_v1_q_fwd = zpc_data[:, 9] # Forward
zpc_v1_qbar_fwd = zpc_data[:, 11]

# Load ART data (Hadrons)
art_data = np.loadtxt('ana/ohm_art_time_evolution.dat')
art_t = art_data[:, 1]
art_v1_p_fwd = art_data[:, 5]
art_v1_pbar_fwd = art_data[:, 6]
art_v1_kp_fwd = art_data[:, 9] # v1_kp_fwd is column index 9
art_v1_km_fwd = art_data[:, 10] # v1_km_fwd is column index 10

# Plot
plt.figure(figsize=(12, 8))

# ZPC Phase
plt.plot(zpc_t, zpc_v1_q_fwd, 'b--', alpha=0.6, label='ZPC: Quark $v_1$ (fwd)')
plt.plot(zpc_t, zpc_v1_qbar_fwd, 'r--', alpha=0.6, label='ZPC: Antiquark $v_1$ (fwd)')

t_shift = np.max(zpc_t)
shifted_art_t = art_t + t_shift

# ART Phase (Protons)
plt.plot(shifted_art_t, art_v1_p_fwd, 'b-', linewidth=2, label='ART: Proton $v_1$')
plt.plot(shifted_art_t, art_v1_pbar_fwd, 'r-', linewidth=2, label='ART: Antiproton $v_1$')

# ART Phase (Kaons)
plt.plot(shifted_art_t, art_v1_kp_fwd, 'g-', linewidth=2, label='ART: $K^+$ $v_1$')
plt.plot(shifted_art_t, art_v1_km_fwd, 'm-', linewidth=2, label='ART: $K^-$ $v_1$')

plt.axvline(x=t_shift, color='k', linestyle=':', label='Hadronization Boundary')

plt.xlabel('Time [fm/c]')
plt.ylabel('Directed Flow $v_1$')
plt.title('Cross-Phase Continuity Validation: Protons & Kaons (50 Events)')
plt.legend(loc='best')
plt.grid(True)
plt.savefig('ana/ohm_continuity_validation_kaons.png')
print("Saved continuity validation plot with Kaons.")
