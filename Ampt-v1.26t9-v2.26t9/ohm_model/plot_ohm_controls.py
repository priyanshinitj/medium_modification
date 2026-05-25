#!/usr/bin/env python3
"""
OHM Model: Control Run Comparison
==================================
Overlays time-evolution from signal (v_scale=1.0), U_V=0 (v_scale=0.0),
and half-coupling (v_scale=0.5) to test causal origin of flow splitting.

KEY TEST:
  If Δv₁ → 0 when U_V = 0, the vector mean-field is the causal driver.
  If Δv₁ scales with v_scale, the relationship is quantitative.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import os
import sys

# ── Configuration ─────────────────────────────────────────────────────
configs = {
    'signal':  {'dir': 'ana/control_signal',  'label': r'Full $U_V$ ($\alpha_V=1.0$)',
                'color': '#264653', 'ls': '-',  'lw': 2.0},
    'uv_zero': {'dir': 'ana/control_uv_zero', 'label': r'$U_V = 0$ ($\alpha_V=0.0$)',
                'color': '#e63946', 'ls': '--', 'lw': 2.0},
    'half':    {'dir': 'ana/control_half',     'label': r'Half $U_V$ ($\alpha_V=0.5$)',
                'color': '#2a9d8f', 'ls': '-.', 'lw': 1.8},
}

t_max = 30.0  # fm/c

# ── Load data ─────────────────────────────────────────────────────────
data = {}
for key, cfg in configs.items():
    fpath = os.path.join(cfg['dir'], 'ohm_time_evolution.dat')
    if not os.path.exists(fpath):
        print(f"WARNING: Missing {fpath} — skipping {key}")
        continue
    raw = np.loadtxt(fpath)
    mask = raw[:, 1] <= t_max
    data[key] = {
        't':          raw[mask, 1],
        'rho_max':    raw[mask, 2],
        'Uv_avg':     raw[mask, 3],
        'gradUv':     raw[mask, 4],
        'v1_q_mid':   raw[mask, 5],
        'v2_q_mid':   raw[mask, 6],
        'v1_qb_mid':  raw[mask, 7],
        'v2_qb_mid':  raw[mask, 8],
        'v1_q_fwd':   raw[mask, 9],
        'v2_q_fwd':   raw[mask, 10],
        'v1_qb_fwd':  raw[mask, 11],
        'v2_qb_fwd':  raw[mask, 12],
    }
    # Derived quantities
    data[key]['dv1_mid'] = data[key]['v1_q_mid'] - data[key]['v1_qb_mid']
    data[key]['dv2_mid'] = data[key]['v2_q_mid'] - data[key]['v2_qb_mid']
    data[key]['dv1_fwd'] = data[key]['v1_q_fwd'] - data[key]['v1_qb_fwd']
    print(f"Loaded {key}: {len(data[key]['t'])} timesteps")

if len(data) < 2:
    print("ERROR: Need at least 2 datasets for comparison.")
    sys.exit(1)

# ── Style ─────────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 11,
    'axes.labelsize': 13,
    'axes.titlesize': 13,
    'legend.fontsize': 9,
    'figure.dpi': 150,
})

# ══════════════════════════════════════════════════════════════════════
# FIGURE 1: Causality Test — 4 panels
# ══════════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(14, 10))
fig.suptitle(r'OHM Control Runs: Causal Test of Vector Mean-Field '
             r'(7.7 GeV Au+Au, 50 events)',
             fontsize=14, fontweight='bold', y=0.98)
gs = GridSpec(2, 2, hspace=0.32, wspace=0.30,
              left=0.08, right=0.95, top=0.92, bottom=0.07)

# ── (a) v1 quark mid-rapidity ────────────────────────────────────────
ax1 = fig.add_subplot(gs[0, 0])
for key, d in data.items():
    cfg = configs[key]
    ax1.plot(d['t'], d['v1_q_mid'], ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'] + r' $v_1^q$')
ax1.set_xlabel(r'$t$ [fm/$c$]')
ax1.set_ylabel(r'$v_1^q(t)$ [mid]')
ax1.set_title(r'(a) Quark $v_1$ at Mid-rapidity')
ax1.legend(loc='best', fontsize=8)
ax1.set_xlim(0, t_max)
ax1.grid(alpha=0.3)

# ── (b) Δv1 = v1_q - v1_qbar ────────────────────────────────────────
ax2 = fig.add_subplot(gs[0, 1])
for key, d in data.items():
    cfg = configs[key]
    ax2.plot(d['t'], d['dv1_mid'], ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'])
ax2.axhline(0, color='gray', ls='-', lw=0.5)
ax2.set_xlabel(r'$t$ [fm/$c$]')
ax2.set_ylabel(r'$\Delta v_1(t) = v_1^q - v_1^{\bar{q}}$ [mid]')
ax2.set_title(r'(b) $v_1$ Splitting: Causal Test')
ax2.legend(loc='best', fontsize=8)
ax2.set_xlim(0, t_max)
ax2.grid(alpha=0.3)

# ── (c) v2 quark mid-rapidity ────────────────────────────────────────
ax3 = fig.add_subplot(gs[1, 0])
for key, d in data.items():
    cfg = configs[key]
    ax3.plot(d['t'], d['v2_q_mid'], ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'] + r' $v_2^q$')
ax3.set_xlabel(r'$t$ [fm/$c$]')
ax3.set_ylabel(r'$v_2^q(t)$ [mid]')
ax3.set_title(r'(c) Quark $v_2$ at Mid-rapidity')
ax3.legend(loc='best', fontsize=8)
ax3.set_xlim(0, t_max)
ax3.grid(alpha=0.3)

# ── (d) Δv1 forward rapidity ─────────────────────────────────────────
ax4 = fig.add_subplot(gs[1, 1])
for key, d in data.items():
    cfg = configs[key]
    ax4.plot(d['t'], d['dv1_fwd'], ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'])
ax4.axhline(0, color='gray', ls='-', lw=0.5)
ax4.set_xlabel(r'$t$ [fm/$c$]')
ax4.set_ylabel(r'$\Delta v_1(t)$ [fwd]')
ax4.set_title(r'(d) $v_1$ Splitting: Forward Rapidity')
ax4.legend(loc='best', fontsize=8)
ax4.set_xlim(0, t_max)
ax4.grid(alpha=0.3)

outpath = 'ana/ohm_control_comparison.png'
plt.savefig(outpath, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 2: Density comparison (verify they see the same compression)
# ══════════════════════════════════════════════════════════════════════
fig2, (ax5, ax6) = plt.subplots(1, 2, figsize=(13, 5))
fig2.suptitle(r'OHM Control Runs: Density \& Gradient Comparison',
              fontsize=14, fontweight='bold')

for key, d in data.items():
    cfg = configs[key]
    ax5.plot(d['t'], d['rho_max'], ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'])
    ax6.plot(d['t'], d['gradUv']*1000, ls=cfg['ls'], color=cfg['color'],
             lw=cfg['lw'], label=cfg['label'])

ax5.set_xlabel(r'$t$ [fm/$c$]')
ax5.set_ylabel(r'$\rho_{B,\mathrm{max}}$ [fm$^{-3}$]')
ax5.set_title(r'(a) Peak Baryon Density')
ax5.axhline(0.16, color='gray', ls='--', lw=0.8)
ax5.legend(loc='best', fontsize=8)
ax5.set_xlim(0, t_max)
ax5.grid(alpha=0.3)

ax6.set_xlabel(r'$t$ [fm/$c$]')
ax6.set_ylabel(r'$\langle|\nabla U_V|\rangle$ [MeV/fm]')
ax6.set_title(r'(b) Vector Force Gradient')
ax6.legend(loc='best', fontsize=8)
ax6.set_xlim(0, t_max)
ax6.grid(alpha=0.3)

outpath2 = 'ana/ohm_control_density.png'
fig2.tight_layout()
plt.savefig(outpath2, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath2}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 3: Scaling Test — Final Δv1 vs v_scale
# ══════════════════════════════════════════════════════════════════════
# Extract asymptotic (t > 15 fm/c) average Δv1
scales = []
dv1_final = []
dv1_err = []

scale_map = {'signal': 1.0, 'half': 0.5, 'uv_zero': 0.0}
for key, d in data.items():
    late = d['t'] > 15.0
    if np.sum(late) > 3:
        scales.append(scale_map.get(key, 1.0))
        vals = d['dv1_mid'][late]
        dv1_final.append(np.mean(vals))
        dv1_err.append(np.std(vals) / np.sqrt(len(vals)))

if len(scales) >= 2:
    fig3, ax7 = plt.subplots(figsize=(7, 5))
    ax7.errorbar(scales, dv1_final, yerr=dv1_err, fmt='o-',
                 color='#264653', markersize=10, lw=2, capsize=5)
    ax7.set_xlabel(r'Vector Coupling Scale $\alpha_V$', fontsize=13)
    ax7.set_ylabel(r'Asymptotic $\Delta v_1$ (mid, $t > 15$ fm/$c$)',
                   fontsize=12)
    ax7.set_title(r'OHM Scaling Test: $\Delta v_1 \propto \alpha_V$?',
                  fontweight='bold')
    ax7.axhline(0, color='gray', ls='-', lw=0.5)
    ax7.grid(alpha=0.3)
    
    # Linear fit
    if len(scales) >= 2:
        z = np.polyfit(scales, dv1_final, 1)
        x_fit = np.linspace(-0.1, 1.1, 50)
        ax7.plot(x_fit, np.polyval(z, x_fit), '--', color='#e63946',
                 lw=1.5, alpha=0.7, label=f'Linear fit: slope={z[0]:.4f}')
        ax7.legend(loc='best')
    
    outpath3 = 'ana/ohm_scaling_test.png'
    fig3.tight_layout()
    plt.savefig(outpath3, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved: {outpath3}")

print("\n=== OHM Control Run Comparison Complete ===")
