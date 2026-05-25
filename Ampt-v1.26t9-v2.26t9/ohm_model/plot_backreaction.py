#!/usr/bin/env python3
"""
OHM Model: Density Backreaction Test
======================================
Overlays ρ_B(t; α_V) for all coupling values to test whether
vector repulsion reduces compression (the backreaction hypothesis).

KEY TEST:
  If saturation comes from density backreaction:
    ρ_B,max(t) should DECREASE with increasing α_V
    Expansion should be FASTER at large α_V
    Peak compression time may SHIFT

  If saturation is purely kinematic:
    ρ_B(t) should be α_V-independent
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import os, glob

# ── Discover and load scan data ───────────────────────────────────────
scan_dirs = sorted(glob.glob('ana/scan_v*'))
t_max = 30.0

results = []
for d in scan_dirs:
    dfile = os.path.join(d, 'ohm_time_evolution.dat')
    ifile = os.path.join(d, 'input.density')
    if not os.path.exists(dfile):
        continue
    
    vscale = None
    if os.path.exists(ifile):
        lines = open(ifile).readlines()
        if len(lines) >= 4:
            try: vscale = float(lines[3].strip())
            except: pass
    if vscale is None:
        continue
    
    raw = np.loadtxt(dfile)
    mask = raw[:, 1] <= t_max
    results.append({
        'vscale': vscale,
        't': raw[mask, 1],
        'rho_max': raw[mask, 2],
        'Uv_avg': raw[mask, 3],
        'gradUv': raw[mask, 4],
        'v1_q_mid': raw[mask, 5],
        'v1_qb_mid': raw[mask, 7],
        'v2_q_mid': raw[mask, 6],
        'v2_qb_mid': raw[mask, 8],
    })
    # Derived
    results[-1]['dv1_mid'] = results[-1]['v1_q_mid'] - results[-1]['v1_qb_mid']

results.sort(key=lambda r: r['vscale'])
print(f"Loaded {len(results)} coupling configurations")

# ── Style ─────────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 12,
    'axes.labelsize': 14,
    'axes.titlesize': 14,
    'legend.fontsize': 9,
    'figure.dpi': 150,
})
cmap = plt.cm.coolwarm

# ══════════════════════════════════════════════════════════════════════
# FIGURE 1: Density Backreaction — 4-panel diagnostic
# ══════════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(15, 11))
fig.suptitle(r'OHM: Testing Density Backreaction Hypothesis '
             r'(7.7 GeV Au+Au, 50 events/point)',
             fontsize=15, fontweight='bold', y=0.98)
gs = GridSpec(2, 2, hspace=0.30, wspace=0.30,
              left=0.07, right=0.95, top=0.92, bottom=0.06)

# ── (a) ρ_B,max(t) for all α_V ───────────────────────────────────────
ax1 = fig.add_subplot(gs[0, 0])
for r in results:
    c = cmap(r['vscale'] / max(r2['vscale'] for r2 in results))
    ax1.plot(r['t'], r['rho_max'], '-', color=c, lw=1.8,
             label=rf"$\alpha_V={r['vscale']:.2f}$")

ax1.axhline(0.16, color='gray', ls='--', lw=0.8, label=r'$\rho_0$')
ax1.set_xlabel(r'$t$ [fm/$c$]')
ax1.set_ylabel(r'$\rho_{B,\mathrm{max}}(t)$ [fm$^{-3}$]')
ax1.set_title(r'(a) Peak Density Evolution')
ax1.legend(loc='upper right', fontsize=7, ncol=2)
ax1.set_xlim(0, t_max)
ax1.grid(alpha=0.3)

# ── (b) Peak density vs α_V ──────────────────────────────────────────
ax2 = fig.add_subplot(gs[0, 1])
scales = [r['vscale'] for r in results]
peak_rho = [np.max(r['rho_max']) for r in results]
t_at_peak = [r['t'][np.argmax(r['rho_max'])] for r in results]
# Late-time average density
late_rho = []
for r in results:
    late = r['t'] > 15.0
    if np.sum(late) > 0:
        late_rho.append(np.mean(r['rho_max'][late]))
    else:
        late_rho.append(r['rho_max'][-1])

ax2.plot(scales, peak_rho, 'o-', color='#e63946', markersize=10, lw=2,
         label=r'$\rho_{B,\mathrm{peak}}$')
ax2.plot(scales, late_rho, 's--', color='#457b9d', markersize=8, lw=1.5,
         label=r'$\langle\rho_{B,\mathrm{max}}\rangle_{t>15}$')
ax2.set_xlabel(r'$\alpha_V$')
ax2.set_ylabel(r'Density [fm$^{-3}$]')
ax2.set_title(r'(b) Peak \& Late Density vs Coupling')
ax2.legend(loc='best')
ax2.grid(alpha=0.3)

# ── (c) ⟨|∇U_V|⟩ for all α_V ────────────────────────────────────────
ax3 = fig.add_subplot(gs[1, 0])
for r in results:
    c = cmap(r['vscale'] / max(r2['vscale'] for r2 in results))
    # Convert GeV/fm to MeV/fm
    ax3.plot(r['t'], r['gradUv']*1000, '-', color=c, lw=1.8,
             label=rf"$\alpha_V={r['vscale']:.2f}$")

ax3.set_xlabel(r'$t$ [fm/$c$]')
ax3.set_ylabel(r'$\langle|\nabla U_V|\rangle$ [MeV/fm]')
ax3.set_title(r'(c) Vector Force Gradient')
ax3.legend(loc='upper right', fontsize=7, ncol=2)
ax3.set_xlim(0, t_max)
ax3.grid(alpha=0.3)

# ── (d) Peak gradient vs α_V ─────────────────────────────────────────
ax4 = fig.add_subplot(gs[1, 1])
peak_grad = [np.max(r['gradUv'])*1000 for r in results]
late_grad = []
for r in results:
    late = r['t'] > 15.0
    if np.sum(late) > 0:
        late_grad.append(np.mean(r['gradUv'][late])*1000)
    else:
        late_grad.append(r['gradUv'][-1]*1000)

ax4.plot(scales, peak_grad, 'o-', color='#e63946', markersize=10, lw=2,
         label=r'Peak $|\nabla U_V|$')
ax4.plot(scales, late_grad, 's--', color='#457b9d', markersize=8, lw=1.5,
         label=r'Late $\langle|\nabla U_V|\rangle$')
ax4.set_xlabel(r'$\alpha_V$')
ax4.set_ylabel(r'$|\nabla U_V|$ [MeV/fm]')
ax4.set_title(r'(d) Gradient Magnitude vs Coupling')
ax4.legend(loc='best')
ax4.grid(alpha=0.3)

outpath1 = 'ana/ohm_backreaction_test.png'
plt.savefig(outpath1, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath1}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 2: Compression Duration — time above ρ₀
# ══════════════════════════════════════════════════════════════════════
fig2, (ax5, ax6) = plt.subplots(1, 2, figsize=(14, 5.5))
fig2.suptitle(r'OHM: Compression Duration \& Expansion Dynamics',
              fontsize=14, fontweight='bold')

# Time above ρ₀
rho_thresh = 0.16
time_above = []
for r in results:
    above = r['rho_max'] > rho_thresh
    if np.any(above):
        t_above = r['t'][above]
        duration = t_above[-1] - t_above[0] if len(t_above) > 1 else 0
        time_above.append(duration)
    else:
        time_above.append(0)

ax5.bar(range(len(scales)), time_above, color=[cmap(s/max(scales)) for s in scales],
        edgecolor='black', lw=0.5)
ax5.set_xticks(range(len(scales)))
ax5.set_xticklabels([f'{s:.2f}' for s in scales], fontsize=9)
ax5.set_xlabel(r'$\alpha_V$')
ax5.set_ylabel(r'$\Delta t$ above $\rho_0$ [fm/$c$]')
ax5.set_title(r'(a) Time Spent Above $\rho_0 = 0.16$ fm$^{-3}$')
ax5.grid(alpha=0.3, axis='y')

# Expansion rate: how fast does ρ_B drop from peak to half-peak?
half_life = []
for r in results:
    peak_val = np.max(r['rho_max'])
    peak_idx = np.argmax(r['rho_max'])
    half_val = peak_val / 2
    
    # Find time when density drops below half peak (after peak)
    post_peak = r['rho_max'][peak_idx:]
    t_post = r['t'][peak_idx:]
    below_half = np.where(post_peak < half_val)[0]
    
    if len(below_half) > 0:
        t_half = t_post[below_half[0]] - r['t'][peak_idx]
    else:
        t_half = t_max - r['t'][peak_idx]
    half_life.append(t_half)

ax6.plot(scales, half_life, 'o-', color='#264653', markersize=10, lw=2)
ax6.set_xlabel(r'$\alpha_V$')
ax6.set_ylabel(r'$\tau_{1/2}$ [fm/$c$]')
ax6.set_title(r'(b) Density Half-Life (time to reach $\rho_{\mathrm{peak}}/2$)')
ax6.grid(alpha=0.3)

outpath2 = 'ana/ohm_compression_dynamics.png'
fig2.tight_layout(rect=[0, 0, 1, 0.93])
plt.savefig(outpath2, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath2}")

# ══════════════════════════════════════════════════════════════════════
# FIGURE 3: The Definitive Causal Chain
# ρ_B(α_V) → ∇U_V(α_V) → Δv₁(α_V) on a single multi-panel figure
# ══════════════════════════════════════════════════════════════════════
fig3, axes = plt.subplots(1, 3, figsize=(16, 5))
fig3.suptitle(r'OHM: Complete Causal Chain — '
              r'$\rho_B \to \nabla U_V \to \Delta v_1$',
              fontsize=15, fontweight='bold')

# Panel 1: peak ρ_B vs α_V
axes[0].plot(scales, peak_rho, 'o-', color='#264653', markersize=10, lw=2)
axes[0].set_xlabel(r'$\alpha_V$')
axes[0].set_ylabel(r'$\rho_{B,\mathrm{peak}}$ [fm$^{-3}$]')
axes[0].set_title(r'(a) Peak Compression')
axes[0].grid(alpha=0.3)

# Panel 2: peak gradient vs α_V
axes[1].plot(scales, peak_grad, 'o-', color='#e76f51', markersize=10, lw=2)
axes[1].set_xlabel(r'$\alpha_V$')
axes[1].set_ylabel(r'Peak $|\nabla U_V|$ [MeV/fm]')
axes[1].set_title(r'(b) Peak Force Gradient')
axes[1].grid(alpha=0.3)

# Panel 3: Δv₁ vs α_V
dv1_vals = []
for r in results:
    late = r['t'] > 15.0
    if np.sum(late) > 0:
        dv1_vals.append(np.mean(r['dv1_mid'][late]))
    else:
        dv1_vals.append(r['dv1_mid'][-1])

axes[2].plot(scales, dv1_vals, 'o-', color='#2a9d8f', markersize=10, lw=2)
axes[2].axhline(0, color='gray', ls='-', lw=0.5)
axes[2].set_xlabel(r'$\alpha_V$')
axes[2].set_ylabel(r'$\Delta v_1$ (mid)')
axes[2].set_title(r'(c) $v_1$ Splitting')
axes[2].grid(alpha=0.3)

# Add arrows between panels
for i in range(2):
    fig3.text(0.355 + i*0.305, 0.5, r'$\Rightarrow$',
              fontsize=24, ha='center', va='center',
              transform=fig3.transFigure, color='#555')

outpath3 = 'ana/ohm_causal_chain.png'
fig3.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(outpath3, dpi=200, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath3}")

# ══════════════════════════════════════════════════════════════════════
# Summary
# ══════════════════════════════════════════════════════════════════════
print("\n" + "="*70)
print("  Backreaction Test Summary")
print("="*70)
print(f"  {'α_V':>6s}  {'ρ_peak':>10s}  {'t_peak':>8s}  {'|∇U|_peak':>12s}  {'τ_1/2':>8s}  {'Δv₁':>10s}")
print("-"*70)
for i, r in enumerate(results):
    print(f"  {scales[i]:6.2f}  {peak_rho[i]:10.4f}  {t_at_peak[i]:8.2f}  "
          f"{peak_grad[i]:12.2f}  {half_life[i]:8.2f}  {dv1_vals[i]:+10.5f}")
print("="*70)

# Check backreaction: does peak density decrease with α_V?
corr = np.corrcoef(scales, peak_rho)[0,1]
print(f"\n  Correlation(α_V, ρ_peak) = {corr:.3f}")
if corr < -0.3:
    print("  → BACKREACTION CONFIRMED: Higher coupling reduces compression")
elif corr > 0.3:
    print("  → ANTI-BACKREACTION: Higher coupling INCREASES compression")
else:
    print("  → WEAK/NO backreaction in peak density")

corr2 = np.corrcoef(scales, half_life)[0,1]
print(f"  Correlation(α_V, τ_1/2)  = {corr2:.3f}")
