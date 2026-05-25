#!/usr/bin/env python3
"""
OHM Model: Phase B Time-Evolution Diagnostic Plots
===================================================
Reads ana/ohm_time_evolution.dat and produces the core causality plots:
  1. rho_B(t) — peak baryon density vs time
  2. v2(t) — elliptic flow buildup (quark vs antiquark, mid vs fwd)
  3. dv2/dt — instantaneous flow growth rate
  4. <|grad U_V|>(t) — vector force gradient evolution
  5. Combined causality panel: Delta_v2(t) overlaid with grad_U_V(t)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import os

# ── Load data ──────────────────────────────────────────────────────────
datafile = 'ana/ohm_time_evolution.dat'
if not os.path.exists(datafile):
    raise FileNotFoundError(f"Missing {datafile}. Run the OHM model first.")

raw = np.loadtxt(datafile)
# Columns: ievt, t, rho_max, <Uv>, <|grad Uv|>,
#           v1_q_mid, v2_q_mid, v1_qbar_mid, v2_qbar_mid,
#           v1_q_fwd, v2_q_fwd, v1_qbar_fwd, v2_qbar_fwd
ievt     = raw[:, 0].astype(int)
t        = raw[:, 1]
rho_max  = raw[:, 2]
Uv_avg   = raw[:, 3]
gradUv   = raw[:, 4]
v1_q_mid = raw[:, 5]
v2_q_mid = raw[:, 6]
v1_qb_mid= raw[:, 7]
v2_qb_mid= raw[:, 8]
v1_q_fwd = raw[:, 9]
v2_q_fwd = raw[:, 10]
v1_qb_fwd= raw[:, 11]
v2_qb_fwd= raw[:, 12]

# ── Focus on the physically relevant time window ───────────────────────
t_max_plot = 30.0  # fm/c — beyond this is dilute free-streaming
mask = t <= t_max_plot

t_p       = t[mask]
rho_p     = rho_max[mask]
Uv_p      = Uv_avg[mask]
gradUv_p  = gradUv[mask]
v2_q_m    = v2_q_mid[mask]
v2_qb_m   = v2_qb_mid[mask]
v1_q_m    = v1_q_mid[mask]
v1_qb_m   = v1_qb_mid[mask]
v2_q_f    = v2_q_fwd[mask]
v2_qb_f   = v2_qb_fwd[mask]
v1_q_f    = v1_q_fwd[mask]
v1_qb_f   = v1_qb_fwd[mask]

# Delta v2 = v2_quark - v2_antiquark
dv2_mid   = v2_q_m - v2_qb_m
dv2_fwd   = v2_q_f - v2_qb_f

# ── Compute dv2/dt (discrete derivative) ──────────────────────────────
dt_arr    = np.diff(t_p)
dv2dt_mid = np.diff(v2_q_m) / np.where(dt_arr > 1e-10, dt_arr, 1e-10)
dv2dt_qb  = np.diff(v2_qb_m) / np.where(dt_arr > 1e-10, dt_arr, 1e-10)
t_deriv   = 0.5 * (t_p[:-1] + t_p[1:])

# ── Style ──────────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.labelsize': 13,
    'axes.titlesize': 13,
    'legend.fontsize': 9,
    'figure.dpi': 150,
})

colors = {
    'rho':     '#e63946',
    'gradUv':  '#457b9d',
    'Uv':      '#2a9d8f',
    'q_mid':   '#264653',
    'qbar_mid':'#e76f51',
    'q_fwd':   '#1d3557',
    'qbar_fwd':'#f4a261',
    'dv2':     '#6a0572',
}

# ══════════════════════════════════════════════════════════════════════
# FIGURE 1: 4-Panel Diagnostic Overview
# ══════════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(14, 10))
fig.suptitle('OHM Model — Dynamic Time Evolution (7.7 GeV Au+Au)',
             fontsize=15, fontweight='bold', y=0.98)
gs = GridSpec(2, 2, hspace=0.32, wspace=0.30,
              left=0.08, right=0.95, top=0.93, bottom=0.07)

# ── Panel (a): Peak Baryon Density ────────────────────────────────────
ax1 = fig.add_subplot(gs[0, 0])
ax1.plot(t_p, rho_p, '-', color=colors['rho'], lw=2, label=r'$\rho_{B,\mathrm{max}}(t)$')
ax1.set_xlabel(r'$t$ [fm/$c$]')
ax1.set_ylabel(r'$\rho_{B,\mathrm{max}}$ [fm$^{-3}$]')
ax1.set_title(r'(a) Peak Baryon Density')
ax1.axhline(0.16, color='gray', ls='--', lw=0.8, label=r'$\rho_0 = 0.16$ fm$^{-3}$')
ax1.legend(loc='upper right')
ax1.set_xlim(0, t_max_plot)
ax1.grid(alpha=0.3)

# ── Panel (b): v2(t) — Midrapidity ───────────────────────────────────
ax2 = fig.add_subplot(gs[0, 1])
ax2.plot(t_p, v2_q_m,  '-',  color=colors['q_mid'],  lw=1.8, label=r'$v_2^q$ (mid)')
ax2.plot(t_p, v2_qb_m, '--', color=colors['qbar_mid'], lw=1.8, label=r'$v_2^{\bar{q}}$ (mid)')
ax2.plot(t_p, v2_q_f,  '-',  color=colors['q_fwd'],  lw=1.2, alpha=0.7, label=r'$v_2^q$ (fwd)')
ax2.plot(t_p, v2_qb_f, '--', color=colors['qbar_fwd'], lw=1.2, alpha=0.7, label=r'$v_2^{\bar{q}}$ (fwd)')
ax2.set_xlabel(r'$t$ [fm/$c$]')
ax2.set_ylabel(r'$v_2(t)$')
ax2.set_title(r'(b) Elliptic Flow Buildup')
ax2.legend(loc='lower right', ncol=2, fontsize=8)
ax2.set_xlim(0, t_max_plot)
ax2.grid(alpha=0.3)

# ── Panel (c): dv2/dt — Growth Rate ──────────────────────────────────
ax3 = fig.add_subplot(gs[1, 0])
ax3.plot(t_deriv, dv2dt_mid, '-',  color=colors['q_mid'],  lw=1.5, label=r'$dv_2^q/dt$ (mid)')
ax3.plot(t_deriv, dv2dt_qb,  '--', color=colors['qbar_mid'], lw=1.5, label=r'$dv_2^{\bar{q}}/dt$ (mid)')
ax3.axhline(0, color='gray', ls='-', lw=0.5)
ax3.set_xlabel(r'$t$ [fm/$c$]')
ax3.set_ylabel(r'$dv_2/dt$ [1/(fm/$c$)]')
ax3.set_title(r'(c) Flow Growth Rate')
ax3.legend(loc='upper right')
ax3.set_xlim(0, t_max_plot)
ax3.grid(alpha=0.3)

# ── Panel (d): <|∇U_V|>(t) — Vector Force Gradient ───────────────────
ax4 = fig.add_subplot(gs[1, 1])
ax4.plot(t_p, gradUv_p*1000, '-', color=colors['gradUv'], lw=2,
         label=r'$\langle|\nabla U_V|\rangle(t)$')
ax4_twin = ax4.twinx()
ax4_twin.plot(t_p, dv2_mid, '-', color=colors['dv2'], lw=1.8, alpha=0.8,
              label=r'$\Delta v_2(t) = v_2^q - v_2^{\bar{q}}$')
ax4.set_xlabel(r'$t$ [fm/$c$]')
ax4.set_ylabel(r'$\langle|\nabla U_V|\rangle$ [MeV/fm]', color=colors['gradUv'])
ax4_twin.set_ylabel(r'$\Delta v_2(t)$', color=colors['dv2'])
ax4.set_title(r'(d) Causality: Force Gradient vs Splitting')
ax4.set_xlim(0, t_max_plot)
ax4.tick_params(axis='y', labelcolor=colors['gradUv'])
ax4_twin.tick_params(axis='y', labelcolor=colors['dv2'])

# Combined legend
lines1, labels1 = ax4.get_legend_handles_labels()
lines2, labels2 = ax4_twin.get_legend_handles_labels()
ax4.legend(lines1 + lines2, labels1 + labels2, loc='upper right', fontsize=8)
ax4.grid(alpha=0.3)

outpath = 'ana/ohm_diagnostic_panel.png'
plt.savefig(outpath, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 2: v1(t) — Directed Flow Evolution
# ══════════════════════════════════════════════════════════════════════
fig2, (ax5, ax6) = plt.subplots(1, 2, figsize=(13, 5))
fig2.suptitle(r'OHM Model — Directed Flow $v_1(t)$ Evolution',
              fontsize=14, fontweight='bold')

ax5.plot(t_p, v1_q_m,  '-',  color=colors['q_mid'],  lw=1.8, label=r'$v_1^q$ (mid)')
ax5.plot(t_p, v1_qb_m, '--', color=colors['qbar_mid'], lw=1.8, label=r'$v_1^{\bar{q}}$ (mid)')
ax5.set_xlabel(r'$t$ [fm/$c$]')
ax5.set_ylabel(r'$v_1(t)$')
ax5.set_title(r'(a) Mid-rapidity $|y|<0.5$')
ax5.legend(loc='best')
ax5.set_xlim(0, t_max_plot)
ax5.grid(alpha=0.3)

ax6.plot(t_p, v1_q_f,  '-',  color=colors['q_fwd'],  lw=1.8, label=r'$v_1^q$ (fwd)')
ax6.plot(t_p, v1_qb_f, '--', color=colors['qbar_fwd'], lw=1.8, label=r'$v_1^{\bar{q}}$ (fwd)')
ax6.set_xlabel(r'$t$ [fm/$c$]')
ax6.set_ylabel(r'$v_1(t)$')
ax6.set_title(r'(a) Fwd/Bwd rapidity $0.5<|y|<1.0$')
ax6.legend(loc='best')
ax6.set_xlim(0, t_max_plot)
ax6.grid(alpha=0.3)

outpath2 = 'ana/ohm_v1_evolution.png'
fig2.tight_layout()
plt.savefig(outpath2, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath2}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 3: Correlation Plot — dv2/dt vs rho_B(t)
# ══════════════════════════════════════════════════════════════════════
# Interpolate rho to derivative midpoints
rho_deriv = 0.5 * (rho_p[:-1].values if hasattr(rho_p, 'values') else rho_p[:-1]) + \
            0.5 * (rho_p[1:].values if hasattr(rho_p, 'values') else rho_p[1:])

fig3, ax7 = plt.subplots(figsize=(7, 6))
sc = ax7.scatter(rho_deriv, dv2dt_mid, c=t_deriv, cmap='plasma', s=20, alpha=0.8, edgecolors='none')
cbar = plt.colorbar(sc, ax=ax7)
cbar.set_label(r'$t$ [fm/$c$]', fontsize=11)
ax7.set_xlabel(r'$\rho_{B,\mathrm{max}}(t)$ [fm$^{-3}$]')
ax7.set_ylabel(r'$dv_2^q/dt$ (mid) [1/(fm/$c$)]')
ax7.set_title(r'OHM: Flow Growth Rate vs Peak Density', fontweight='bold')
ax7.axhline(0, color='gray', ls='-', lw=0.5)
ax7.grid(alpha=0.3)

outpath3 = 'ana/ohm_correlation_dv2dt_rho.png'
fig3.tight_layout()
plt.savefig(outpath3, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath3}")

print("\n=== OHM Phase B Diagnostic Plots Complete ===")
print(f"Total timesteps plotted: {len(t_p)}")
print(f"Time window: {t_p[0]:.2f} - {t_p[-1]:.2f} fm/c")
print(f"Peak density: {np.max(rho_p):.4f} fm^-3 at t = {t_p[np.argmax(rho_p)]:.2f} fm/c")
print(f"Peak |grad U_V|: {np.max(gradUv_p)*1000:.2f} MeV/fm at t = {t_p[np.argmax(gradUv_p)]:.2f} fm/c")

