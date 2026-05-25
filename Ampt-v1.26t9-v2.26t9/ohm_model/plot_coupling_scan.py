#!/usr/bin/env python3
"""
OHM Model: Coupling Scan Analysis
===================================
Reads all scan_v* directories to construct Δv₁(α_V) and Δv₂(α_V) curves.
Extracts the zero-crossing α_V* and tests linearity.

KEY DELIVERABLE: Publication-quality Δv₁(α_V) figure demonstrating
  the competition between scalar attraction and vector repulsion.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import os, glob, re

# ── Discover scan directories ─────────────────────────────────────────
scan_dirs = sorted(glob.glob('ana/scan_v*'))
if not scan_dirs:
    # Fall back to control run directories
    scan_dirs = sorted(glob.glob('ana/control_*'))

print(f"Found {len(scan_dirs)} scan directories")

# ── Parse results ─────────────────────────────────────────────────────
results = []
t_cutoff = 15.0  # fm/c — use late-time averages for asymptotic values
t_max_plot = 30.0

for d in scan_dirs:
    # Extract v_scale from input.density
    density_file = os.path.join(d, 'input.density')
    data_file = os.path.join(d, 'ohm_time_evolution.dat')
    
    if not os.path.exists(data_file):
        continue
    
    vscale = None
    if os.path.exists(density_file):
        lines = open(density_file).readlines()
        if len(lines) >= 4:
            try:
                vscale = float(lines[3].strip())
            except:
                pass
    
    if vscale is None:
        # Try to parse from directory name
        m = re.search(r'v(\d+p\d+)', d)
        if m:
            vscale = float(m.group(1).replace('p', '.'))
        elif 'signal' in d:
            vscale = 1.0
        elif 'uv_zero' in d:
            vscale = 0.0
        elif 'half' in d:
            vscale = 0.5
        else:
            continue
    
    raw = np.loadtxt(data_file)
    mask_late = raw[:, 1] > t_cutoff
    mask_plot = raw[:, 1] <= t_max_plot
    
    if np.sum(mask_late) < 2:
        mask_late = raw[:, 1] > raw[:, 1].max() * 0.5
    
    # Late-time averages
    v1_q_mid_late   = np.mean(raw[mask_late, 5])
    v1_qb_mid_late  = np.mean(raw[mask_late, 7])
    v2_q_mid_late   = np.mean(raw[mask_late, 6])
    v2_qb_mid_late  = np.mean(raw[mask_late, 8])
    v1_q_fwd_late   = np.mean(raw[mask_late, 9])
    v1_qb_fwd_late  = np.mean(raw[mask_late, 11])
    
    # Standard errors
    n_late = np.sum(mask_late)
    dv1_mid  = v1_q_mid_late - v1_qb_mid_late
    dv1_fwd  = v1_q_fwd_late - v1_qb_fwd_late
    dv2_mid  = v2_q_mid_late - v2_qb_mid_late
    
    # Error from variance
    dv1_mid_vals = raw[mask_late, 5] - raw[mask_late, 7]
    dv1_mid_err  = np.std(dv1_mid_vals) / np.sqrt(n_late) if n_late > 1 else 0
    dv2_mid_vals = raw[mask_late, 6] - raw[mask_late, 8]
    dv2_mid_err  = np.std(dv2_mid_vals) / np.sqrt(n_late) if n_late > 1 else 0
    dv1_fwd_vals = raw[mask_late, 9] - raw[mask_late, 11]
    dv1_fwd_err  = np.std(dv1_fwd_vals) / np.sqrt(n_late) if n_late > 1 else 0
    
    # Time series for overlay
    t_series = raw[mask_plot, 1]
    dv1_series = raw[mask_plot, 5] - raw[mask_plot, 7]
    
    results.append({
        'vscale': vscale,
        'dv1_mid': dv1_mid, 'dv1_mid_err': dv1_mid_err,
        'dv2_mid': dv2_mid, 'dv2_mid_err': dv2_mid_err,
        'dv1_fwd': dv1_fwd, 'dv1_fwd_err': dv1_fwd_err,
        'v1_q': v1_q_mid_late, 'v1_qb': v1_qb_mid_late,
        't_series': t_series, 'dv1_series': dv1_series,
        'dir': d,
    })
    print(f"  α_V={vscale:.2f}: Δv₁(mid)={dv1_mid:+.4f}±{dv1_mid_err:.4f}, "
          f"Δv₂(mid)={dv2_mid:+.4f}")

results.sort(key=lambda r: r['vscale'])
scales   = np.array([r['vscale'] for r in results])
dv1_mid  = np.array([r['dv1_mid'] for r in results])
dv1_err  = np.array([r['dv1_mid_err'] for r in results])
dv2_mid  = np.array([r['dv2_mid'] for r in results])
dv2_err  = np.array([r['dv2_mid_err'] for r in results])
dv1_fwd  = np.array([r['dv1_fwd'] for r in results])
dv1_fwd_err = np.array([r['dv1_fwd_err'] for r in results])

# ── Style ─────────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 12,
    'axes.labelsize': 14,
    'axes.titlesize': 14,
    'legend.fontsize': 10,
    'figure.dpi': 150,
})

# ══════════════════════════════════════════════════════════════════════
# FIGURE 1: The Definitive Δv₁(α_V) Curve
# ══════════════════════════════════════════════════════════════════════
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
fig.suptitle(r'OHM: Decomposition of $v_1$ Splitting into '
             r'Scalar \& Vector Channels',
             fontsize=15, fontweight='bold', y=0.98)

# --- Panel (a): Δv₁ mid-rapidity ---
ax1.errorbar(scales, dv1_mid, yerr=dv1_err, fmt='o-',
             color='#264653', markersize=9, lw=2.2, capsize=5,
             label=r'$\Delta v_1$ (mid, $|y|<0.5$)')
ax1.axhline(0, color='gray', ls='-', lw=0.8)

# Linear fit
z = np.polyfit(scales, dv1_mid, 1)
x_fit = np.linspace(-0.1, max(scales)+0.2, 100)
y_fit = np.polyval(z, x_fit)
ax1.plot(x_fit, y_fit, '--', color='#e63946', lw=1.5, alpha=0.7,
         label=f'Linear fit: slope = {z[0]:.3f}')

# Zero-crossing
if z[0] != 0:
    alpha_star = -z[1] / z[0]
    ax1.axvline(alpha_star, color='#2a9d8f', ls=':', lw=1.5, alpha=0.8)
    ax1.annotate(rf'$\alpha_V^* \approx {alpha_star:.2f}$',
                xy=(alpha_star, 0), xytext=(alpha_star+0.15, 0.05),
                fontsize=12, color='#2a9d8f', fontweight='bold',
                arrowprops=dict(arrowstyle='->', color='#2a9d8f'))

# Shade the two regimes
ax1.fill_between(x_fit, 0, y_fit, where=y_fit>0,
                 alpha=0.08, color='blue',
                 label='Vector-dominated')
ax1.fill_between(x_fit, 0, y_fit, where=y_fit<0,
                 alpha=0.08, color='red',
                 label='Scalar-dominated')

ax1.set_xlabel(r'Vector Coupling Scale $\alpha_V$')
ax1.set_ylabel(r'Asymptotic $\Delta v_1 = v_1^q - v_1^{\bar{q}}$')
ax1.set_title(r'(a) Mid-rapidity $|y| < 0.5$')
ax1.legend(loc='lower right', fontsize=9)
ax1.grid(alpha=0.3)
ax1.set_xlim(-0.1, max(scales)+0.1)

# --- Panel (b): Forward rapidity ---
ax2.errorbar(scales, dv1_fwd, yerr=dv1_fwd_err, fmt='s-',
             color='#1d3557', markersize=9, lw=2.2, capsize=5,
             label=r'$\Delta v_1$ (fwd, $0.5<|y|<1.0$)')
ax2.axhline(0, color='gray', ls='-', lw=0.8)

z2 = np.polyfit(scales, dv1_fwd, 1)
y_fit2 = np.polyval(z2, x_fit)
ax2.plot(x_fit, y_fit2, '--', color='#e76f51', lw=1.5, alpha=0.7,
         label=f'Linear fit: slope = {z2[0]:.3f}')

if z2[0] != 0:
    alpha_star2 = -z2[1] / z2[0]
    ax2.axvline(alpha_star2, color='#2a9d8f', ls=':', lw=1.5, alpha=0.8)
    ax2.annotate(rf'$\alpha_V^* \approx {alpha_star2:.2f}$',
                xy=(alpha_star2, 0), xytext=(alpha_star2+0.15, -0.05),
                fontsize=12, color='#2a9d8f', fontweight='bold',
                arrowprops=dict(arrowstyle='->', color='#2a9d8f'))

ax2.set_xlabel(r'Vector Coupling Scale $\alpha_V$')
ax2.set_ylabel(r'Asymptotic $\Delta v_1$')
ax2.set_title(r'(b) Forward rapidity $0.5 < |y| < 1.0$')
ax2.legend(loc='best', fontsize=9)
ax2.grid(alpha=0.3)
ax2.set_xlim(-0.1, max(scales)+0.1)

outpath = 'ana/ohm_coupling_scan.png'
fig.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(outpath, dpi=200, bbox_inches='tight')
plt.close()
print(f"\nSaved: {outpath}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 2: Separate quark and antiquark v₁ vs α_V
# ══════════════════════════════════════════════════════════════════════
v1_q  = np.array([r['v1_q'] for r in results])
v1_qb = np.array([r['v1_qb'] for r in results])

fig2, ax3 = plt.subplots(figsize=(8, 6))
ax3.plot(scales, v1_q, 'o-', color='#264653', markersize=9, lw=2,
         label=r'$v_1^q$ (quark)')
ax3.plot(scales, v1_qb, 's-', color='#e76f51', markersize=9, lw=2,
         label=r'$v_1^{\bar{q}}$ (antiquark)')
ax3.axhline(0, color='gray', ls='-', lw=0.5)
ax3.set_xlabel(r'Vector Coupling Scale $\alpha_V$', fontsize=14)
ax3.set_ylabel(r'Asymptotic $v_1$ (mid-rapidity)', fontsize=13)
ax3.set_title(r'OHM: Individual Quark \& Antiquark $v_1$ '
              r'vs Vector Coupling', fontweight='bold')
ax3.legend(loc='best', fontsize=11)
ax3.grid(alpha=0.3)

outpath2 = 'ana/ohm_v1_decomposition.png'
fig2.tight_layout()
plt.savefig(outpath2, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath2}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 3: Time evolution overlay for all α_V values
# ══════════════════════════════════════════════════════════════════════
cmap = plt.cm.coolwarm
fig3, ax4 = plt.subplots(figsize=(10, 6))

for r in results:
    c = cmap(r['vscale'] / max(scales) if max(scales) > 0 else 0.5)
    ax4.plot(r['t_series'], r['dv1_series'], '-', color=c, lw=1.5,
             alpha=0.8, label=rf"$\alpha_V={r['vscale']:.2f}$")

ax4.axhline(0, color='gray', ls='-', lw=0.8)
ax4.set_xlabel(r'$t$ [fm/$c$]', fontsize=14)
ax4.set_ylabel(r'$\Delta v_1(t) = v_1^q - v_1^{\bar{q}}$', fontsize=13)
ax4.set_title(r'OHM: Time-Resolved $\Delta v_1(t)$ for '
              r'Different $\alpha_V$', fontweight='bold')
ax4.set_xlim(0, t_max_plot)
ax4.legend(loc='best', fontsize=9, ncol=2)
ax4.grid(alpha=0.3)

outpath3 = 'ana/ohm_dv1_time_all.png'
fig3.tight_layout()
plt.savefig(outpath3, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath3}")

# ══════════════════════════════════════════════════════════════════════
# Summary Table
# ══════════════════════════════════════════════════════════════════════
print("\n" + "="*70)
print("  OHM Coupling Scan: Summary Table")
print("="*70)
print(f"  {'α_V':>6s}  {'Δv₁(mid)':>12s}  {'±err':>8s}  {'Δv₁(fwd)':>12s}  {'Δv₂(mid)':>12s}")
print("-"*70)
for r in results:
    print(f"  {r['vscale']:6.2f}  {r['dv1_mid']:+12.5f}  {r['dv1_mid_err']:8.5f}  "
          f"{r['dv1_fwd']:+12.5f}  {r['dv2_mid']:+12.5f}")
print("-"*70)
print(f"  Linear fit (mid): slope = {z[0]:.4f}, intercept = {z[1]:.4f}")
if z[0] != 0:
    print(f"  Zero-crossing (mid): α_V* = {-z[1]/z[0]:.3f}")
print(f"  Linear fit (fwd): slope = {z2[0]:.4f}, intercept = {z2[1]:.4f}")
if z2[0] != 0:
    print(f"  Zero-crossing (fwd): α_V* = {-z2[1]/z2[0]:.3f}")
print("="*70)
