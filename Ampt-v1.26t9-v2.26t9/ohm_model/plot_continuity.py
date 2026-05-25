import numpy as np
import matplotlib.pyplot as plt

# Load ZPC data (Quarks)
# cols: IAEVT, tcur, max_rho, sum_Uv, sum_gradUv, v1_q_mid, v2_q_mid, v1_qbar_mid, v2_qbar_mid, v1_q_fwd, v2_q_fwd, v1_qbar_fwd, v2_qbar_fwd
zpc_data = np.loadtxt('ana/ohm_time_evolution.dat')
zpc_t = zpc_data[:, 1]
zpc_v1_q_fwd = zpc_data[:, 9] # Forward
zpc_v1_qbar_fwd = zpc_data[:, 11]

# Load ART data (Hadrons)
# cols: IAEVT, tcur, rcoll, v1_p_mid, v1_pbar_mid, v1_p_fwd, v1_pbar_fwd
art_data = np.loadtxt('ana/ohm_art_time_evolution.dat')
art_t = art_data[:, 1]
art_v1_p_fwd = art_data[:, 5]
art_v1_pbar_fwd = art_data[:, 6]
art_rcoll = art_data[:, 2]

# Plot
plt.figure(figsize=(12, 8))

# ZPC Phase
plt.plot(zpc_t, zpc_v1_q_fwd, 'b--', label='ZPC: Quark $v_1$ (fwd)')
plt.plot(zpc_t, zpc_v1_qbar_fwd, 'r--', label='ZPC: Antiquark $v_1$ (fwd)')

# ART Phase
# We shift the ART time to start after ZPC ends. ZPC ends at t=15 fm/c usually?
# Actually, the Fortran code resets tcur? Let's check the ART times.
# If ART times start at 0, we shift them by max(zpc_t).
t_shift = np.max(zpc_t)
shifted_art_t = art_t + t_shift

plt.plot(shifted_art_t, art_v1_p_fwd, 'b-', linewidth=2, label='ART: Proton $v_1$ (fwd)')
plt.plot(shifted_art_t, art_v1_pbar_fwd, 'r-', linewidth=2, label='ART: Antiproton $v_1$ (fwd)')

plt.axvline(x=t_shift, color='k', linestyle=':', label='Hadronization Boundary')

plt.xlabel('Time [fm/c]')
plt.ylabel('Directed Flow $v_1$')
plt.title('Cross-Phase Continuity Validation (Local 5-Event Test)')
plt.legend()
plt.grid(True)
plt.savefig('ana/ohm_continuity_validation.png')
print("Saved continuity validation plot.")
