"""
Publication-quality plots: Best config (α_V=1.00, σ=6mb) vs STAR BES-I
  - v1(y) proton + antiproton with v1_odd and dv1/dy slope
  - v1(y) π+ and π-
  - v2(pT) 4-species with ratio panels
  - χ² uses STAR stat ⊕ sys (quadrature)
"""
import os, glob, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.stats import linregress

# =====================================================================
# Config
# =====================================================================
BASE = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/ohm_model"
HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
HEPDATA_V2 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1395151-v2-csv"

Y_BINS, Y_MIN, Y_MAX = 20, -2.0, 2.0
DY = (Y_MAX - Y_MIN) / Y_BINS
PT_EDGES = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0]
PT_BINS = len(PT_EDGES) - 1

target_pids = {2212:'p', -2212:'pbar', 211:'pip', -211:'pim', 321:'kp', -321:'km'}

plt.rcParams.update({
    'font.size': 14, 'axes.labelsize': 16, 'axes.titlesize': 16,
    'legend.fontsize': 11, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    'axes.linewidth': 1.2, 'xtick.major.width': 1.2, 'ytick.major.width': 1.2,
})

# =====================================================================
# HEPData parsers
# =====================================================================
def parse_v1_table(filepath, target_energy=7.7):
    """Parse v1(y) from ins1277069. Returns list of (y, v1, stat_err) per block."""
    results = []
    with open(filepath) as f: lines = f.readlines()
    cent = None; energy = None; in_block = False
    y_v, v1_v, err_v = [], [], []
    for line in lines:
        line = line.strip()
        if line.startswith('#: CENTRALITY'): cent = line.split(',')[1].strip()
        elif line.startswith('#: SQRT(sNN)'): energy = float(line.split(',')[1])
        elif line.startswith('rapidity'):
            in_block = True; y_v, v1_v, err_v = [], [], []; continue
        elif line == '':
            if in_block and y_v and '10-40' in str(cent) and energy and abs(energy - target_energy) < 0.5:
                results.append((np.array(y_v), np.array(v1_v), np.array(err_v)))
            in_block = False; continue
        if in_block:
            p = line.split(',')
            if len(p) >= 3:
                try: y_v.append(float(p[0])); v1_v.append(float(p[1])); err_v.append(abs(float(p[2])))
                except: pass
    if in_block and y_v and '10-40' in str(cent) and energy and abs(energy - target_energy) < 0.5:
        results.append((np.array(y_v), np.array(v1_v), np.array(err_v)))
    return results

def parse_v2_table(filepath):
    """Parse v2(pT) with stat+sys from ins1395151."""
    pt, v2, stat, sys_p, sys_m = [], [], [], [], []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('PT'): continue
            p = line.split(',')
            if len(p) >= 6:
                try:
                    pt.append(float(p[0])); v2.append(float(p[1]))
                    stat.append(abs(float(p[2])))
                    sys_p.append(abs(float(p[4]))); sys_m.append(abs(float(p[5])))
                except: pass
    pt, v2, stat = np.array(pt), np.array(v2), np.array(stat)
    sys_avg = 0.5 * (np.array(sys_p) + np.array(sys_m))
    total_err = np.sqrt(stat**2 + sys_avg**2)
    return pt, v2, stat, sys_avg, total_err

# =====================================================================
# Model aggregator
# =====================================================================
def aggregate_config(dirpath):
    """Aggregate v2-format CSVs from a single config directory."""
    files = glob.glob(os.path.join(dirpath, "output/*.csv"))
    if not files: return None

    agg_y = {pid: np.zeros((Y_BINS, 9)) for pid in target_pids}
    agg_pt = {pid: np.zeros((PT_BINS, 5)) for pid in target_pids}
    nevt = 0

    for fpath in files:
        section = None
        with open(fpath) as fin:
            for line in fin:
                if line.startswith('#'):
                    if 'events=' in line: nevt += int(line.strip().split('=')[1])
                    if 'SECTION: v1_rapidity' in line: section = 'v1'
                    elif 'SECTION: v2_pt' in line: section = 'v2'
                    continue
                if line.startswith('pid'): continue
                p = line.strip().split(',')
                if section == 'v1' and len(p) >= 12:
                    pid, yb = int(p[0]), int(p[1])
                    if pid in agg_y:
                        for k in range(9): agg_y[pid][yb][k] += float(p[3+k])
                elif section == 'v2' and len(p) >= 8:
                    pid, ptb = int(p[0]), int(p[1])
                    if pid in agg_pt:
                        for k in range(5): agg_pt[pid][ptb][k] += float(p[3+k])

    def reduce_y(pid):
        y, v1, v1e, v2, v2e = [], [], [], [], []
        for yb in range(Y_BINS):
            d = agg_y[pid][yb]; N = d[0]
            if N > 10:
                yc = Y_MIN + (yb + 0.5) * DY
                mc1, mc2 = d[1]/N, d[3]/N
                y.append(yc); v1.append(mc1); v2.append(mc2)
                v1e.append(np.sqrt(max(0, d[2]/N - mc1**2)/N))
                v2e.append(np.sqrt(max(0, d[4]/N - mc2**2)/N))
        return {k: np.array(v) for k,v in zip(['y','v1','v1e','v2','v2e'],[y,v1,v1e,v2,v2e])}

    def reduce_pt(pid):
        pt, v2, v2e = [], [], []
        for ib in range(PT_BINS):
            d = agg_pt[pid][ib]; N = d[0]
            if N > 10:
                ptc = 0.5*(PT_EDGES[ib]+PT_EDGES[ib+1])
                mc2 = d[1]/N
                pt.append(ptc); v2.append(mc2)
                v2e.append(np.sqrt(max(0, d[2]/N - mc2**2)/N))
        return {k: np.array(v) for k,v in zip(['pt','v2','v2e'],[pt,v2,v2e])}

    return {pid: reduce_y(pid) for pid in target_pids}, \
           {pid: reduce_pt(pid) for pid in target_pids}, nevt

# =====================================================================
# Chi² with stat ⊕ sys
# =====================================================================
def chi2_with_sys(star_x, star_y, star_err_total, model_x, model_y, model_err):
    chi2, ndf = 0.0, 0
    for i, xv in enumerate(star_x):
        idx = np.argmin(np.abs(model_x - xv))
        if abs(model_x[idx] - xv) < 0.15:
            sigma2 = star_err_total[i]**2 + model_err[idx]**2
            if sigma2 > 0:
                chi2 += (star_y[i] - model_y[idx])**2 / sigma2
                ndf += 1
    return chi2, ndf

# =====================================================================
# Main
# =====================================================================
if __name__ == '__main__':
    os.makedirs('ana', exist_ok=True)

    # Find best config
    best_dir = os.path.join(BASE, "pheno_a1.00_s6mb")
    if not os.path.isdir(best_dir):
        print(f"ERROR: {best_dir} not found")
        exit(1)

    v1_data, v2_data, nevt = aggregate_config(best_dir)
    print(f"Best config: α_V=1.00, σ=6mb — {nevt} events")

    # Load STAR
    star_v1_p = parse_v1_table(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
    star_v1_pbar = parse_v1_table(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
    star_v1_pip = parse_v1_table(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)
    star_v1_pim = parse_v1_table(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)

    star_v2 = {
        2212: parse_v2_table(os.path.join(HEPDATA_V2, "Table107.csv")),
        -2212: parse_v2_table(os.path.join(HEPDATA_V2, "Table108.csv")),
        -211: parse_v2_table(os.path.join(HEPDATA_V2, "Table109.csv")),
        211: parse_v2_table(os.path.join(HEPDATA_V2, "Table110.csv")),
    }

    # Colors
    STAR_COLOR = '#1a1a1a'
    MODEL_COLOR = '#d62728'
    MODEL_COLOR2 = '#2077b4'

    # ==================================================================
    # FIGURE 1: v1(y) — proton + antiproton + v1_odd + slope
    # ==================================================================
    fig, axes = plt.subplots(1, 3, figsize=(20, 6))

    # Panel (a): Proton v1(y)
    ax = axes[0]
    if len(star_v1_p) >= 2:  # Table3: first block p at 7.7, second block pbar at 7.7
        # Need to find the 7.7 GeV blocks — they come in order of energies
        # Let's just use first two blocks for 7.7
        pass
    # STAR proton (first block at 7.7)
    all_blocks = star_v1_p
    if all_blocks:
        sp = all_blocks[0]  # proton
        ax.errorbar(sp[0], sp[1], yerr=sp[2], fmt='ks', ms=9, capsize=4, lw=2,
                    label='STAR $p$ (10-40%)', zorder=10)
    if len(all_blocks) >= 2:
        # antiproton block
        sp = all_blocks[1]
        ax.errorbar(sp[0], sp[1], yerr=sp[2], fmt='ko', ms=8, capsize=4, lw=2,
                    mfc='white', label=r'STAR $\bar{p}$ (10-40%)', zorder=10)

    # Model proton
    d = v1_data[2212]
    m = np.abs(d['y']) <= 1.0
    ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1e'][m], fmt='o', color=MODEL_COLOR,
                ms=7, lw=1.5, label='OHM $p$')
    # Model antiproton
    d2 = v1_data[-2212]
    m2 = np.abs(d2['y']) <= 1.0
    if len(d2['y'][m2]) > 0:
        ax.errorbar(d2['y'][m2], d2['v1'][m2], yerr=d2['v1e'][m2], fmt='s',
                    color=MODEL_COLOR2, ms=6, lw=1.5, mfc='white',
                    label=r'OHM $\bar{p}$')

    ax.axhline(0, color='gray', ls='--', lw=0.8)
    ax.axvline(0, color='gray', ls='--', lw=0.8, alpha=0.5)
    ax.set_xlabel('Rapidity $y$'); ax.set_ylabel(r'$v_1$')
    ax.set_title(r'(a) $p$ and $\bar{p}$ — $v_1(y)$')
    ax.legend(fontsize=10); ax.set_xlim(-1.1, 1.1); ax.grid(alpha=0.2)

    # Panel (b): v1_odd and dv1/dy slope for proton
    ax = axes[1]
    d = v1_data[2212]
    y_arr = d['y']; v1_arr = d['v1']; v1e_arr = d['v1e']
    # Compute v1_odd = [v1(y) - v1(-y)] / 2
    y_odd, v1_odd, v1_odd_e = [], [], []
    for i, yi in enumerate(y_arr):
        if yi > 0 and yi <= 1.0:
            # Find matching -yi bin
            for j, yj in enumerate(y_arr):
                if abs(yj + yi) < 0.05:
                    v1o = (v1_arr[i] - v1_arr[j]) / 2.0
                    v1oe = np.sqrt(v1e_arr[i]**2 + v1e_arr[j]**2) / 2.0
                    y_odd.append(yi); v1_odd.append(v1o); v1_odd_e.append(v1oe)
                    break
    y_odd, v1_odd, v1_odd_e = np.array(y_odd), np.array(v1_odd), np.array(v1_odd_e)

    ax.errorbar(y_odd, v1_odd, yerr=v1_odd_e, fmt='o', color=MODEL_COLOR,
                ms=7, lw=1.5, label=r'OHM $v_1^{\rm odd}(p)$')

    # STAR v1_odd
    if all_blocks:
        sp = all_blocks[0]
        sy_odd, sv1_odd, sv1_odd_e = [], [], []
        for i, yi in enumerate(sp[0]):
            if yi > 0:
                for j, yj in enumerate(sp[0]):
                    if abs(yj + yi) < 0.15:
                        v1o = (sp[1][i] - sp[1][j]) / 2.0
                        v1oe = np.sqrt(sp[2][i]**2 + sp[2][j]**2) / 2.0
                        sy_odd.append(yi); sv1_odd.append(v1o); sv1_odd_e.append(v1oe)
                        break
        if sy_odd:
            ax.errorbar(sy_odd, sv1_odd, yerr=sv1_odd_e, fmt='ks', ms=9, capsize=4,
                        lw=2, label=r'STAR $v_1^{\rm odd}(p)$', zorder=10)

    # Linear fit for dv1/dy at midrapidity
    fit_mask = y_odd <= 0.5
    if np.sum(fit_mask) >= 2:
        slope, intercept, _, _, stderr = linregress(y_odd[fit_mask], v1_odd[fit_mask])
        yfit = np.linspace(0, 0.8, 50)
        ax.plot(yfit, slope * yfit + intercept, '--', color=MODEL_COLOR, lw=1.5, alpha=0.7)
        ax.text(0.05, 0.95, f'OHM: $dv_1/dy|_0$ = {slope:.4f}±{stderr:.4f}',
                transform=ax.transAxes, fontsize=10, va='top',
                bbox=dict(boxstyle='round', fc='wheat', alpha=0.5))

    # STAR slope
    if sy_odd and len(sy_odd) >= 2:
        sy_arr, sv_arr = np.array(sy_odd), np.array(sv1_odd)
        s_mask = sy_arr <= 0.5
        if np.sum(s_mask) >= 2:
            s_slope, s_int, _, _, s_err = linregress(sy_arr[s_mask], sv_arr[s_mask])
            ax.plot(yfit, s_slope * yfit + s_int, '--', color=STAR_COLOR, lw=1.5, alpha=0.7)
            ax.text(0.05, 0.82, f'STAR: $dv_1/dy|_0$ = {s_slope:.4f}±{s_err:.4f}',
                    transform=ax.transAxes, fontsize=10, va='top',
                    bbox=dict(boxstyle='round', fc='lightblue', alpha=0.5))

    ax.axhline(0, color='gray', ls='--', lw=0.8)
    ax.set_xlabel('$y$'); ax.set_ylabel(r'$v_1^{\rm odd}$')
    ax.set_title(r'(b) Proton $v_1^{\rm odd}(y)$ and $dv_1/dy$')
    ax.legend(fontsize=10); ax.set_xlim(0, 1.0); ax.grid(alpha=0.2)

    # Panel (c): Pion v1(y)
    ax = axes[2]
    if len(star_v1_pip) >= 2:
        sp = star_v1_pip[0]
        ax.errorbar(sp[0], sp[1], yerr=sp[2], fmt='ks', ms=9, capsize=4, lw=2,
                    label=r'STAR $\pi^+$', zorder=10)
    if len(star_v1_pim) >= 2:
        sp = star_v1_pim[1]
        ax.errorbar(sp[0], sp[1], yerr=sp[2], fmt='ko', ms=8, capsize=4, lw=2,
                    mfc='white', label=r'STAR $\pi^-$', zorder=10)

    d = v1_data[211]
    m = np.abs(d['y']) <= 1.0
    if len(d['y'][m]) > 0:
        ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1e'][m], fmt='o', color=MODEL_COLOR,
                    ms=7, lw=1.5, label=r'OHM $\pi^+$')
    d = v1_data[-211]
    m = np.abs(d['y']) <= 1.0
    if len(d['y'][m]) > 0:
        ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1e'][m], fmt='s', color=MODEL_COLOR2,
                    ms=6, lw=1.5, mfc='white', label=r'OHM $\pi^-$')

    ax.axhline(0, color='gray', ls='--', lw=0.8)
    ax.axvline(0, color='gray', ls='--', lw=0.8, alpha=0.5)
    ax.set_xlabel('Rapidity $y$'); ax.set_ylabel(r'$v_1$')
    ax.set_title(r'(c) $\pi^+$ and $\pi^-$ — $v_1(y)$')
    ax.legend(fontsize=10); ax.set_xlim(-1.1, 1.1); ax.grid(alpha=0.2)

    fig.suptitle(r'AMPT-CQMF (OHM, RP-truth): $\alpha_V=1.00$, $\sigma=6$ mb'
                 '\n' r'Au+Au $\sqrt{s_{NN}}=7.7$ GeV, $b\in[4.5,10.5]$ fm (proxy 10-40%)',
                 fontsize=14, y=1.04)
    plt.tight_layout()
    plt.savefig('ana/pub_v1_best.png', dpi=300, bbox_inches='tight')
    print("Saved ana/pub_v1_best.png")

    # ==================================================================
    # FIGURE 2: v2(pT) with ratio panels — 4 species
    # ==================================================================
    species = [(2212, 'Proton'), (-2212, r'$\bar{p}$'),
               (211, r'$\pi^+$'), (-211, r'$\pi^-$')]

    fig = plt.figure(figsize=(18, 14))

    for idx, (pid, name) in enumerate(species):
        gs_sub = GridSpec(2, 1, height_ratios=[3, 1], hspace=0.05,
                          left=0.08 + 0.48*(idx%2), right=0.48 + 0.48*(idx%2),
                          top=0.95 - 0.5*(idx//2), bottom=0.55 - 0.5*(idx//2))

        ax_main = fig.add_subplot(gs_sub[0])
        ax_ratio = fig.add_subplot(gs_sub[1], sharex=ax_main)

        # STAR
        sp, sv, st, ss, stot = star_v2[pid]
        ax_main.errorbar(sp, sv, yerr=stot, fmt='ks', ms=9, capsize=4, lw=2,
                         label='STAR (stat⊕sys)', zorder=10)

        # Model
        d = v2_data[pid]
        if len(d['pt']) > 0:
            ax_main.errorbar(d['pt'], d['v2'], yerr=d['v2e'], fmt='o',
                             color=MODEL_COLOR, ms=7, lw=1.5, label='OHM (RP-truth)')

            # Ratio panel
            ratio, ratio_err = [], []
            ratio_pt = []
            for i, xv in enumerate(sp):
                j = np.argmin(np.abs(d['pt'] - xv))
                if abs(d['pt'][j] - xv) < 0.15 and abs(sv[i]) > 1e-6:
                    ratio_pt.append(xv)
                    ratio.append(d['v2'][j] / sv[i])
                    r_err = abs(d['v2'][j] / sv[i]) * np.sqrt(
                        (d['v2e'][j]/(abs(d['v2'][j])+1e-10))**2 +
                        (stot[i]/(abs(sv[i])+1e-10))**2)
                    ratio_err.append(r_err)

            if ratio_pt:
                ax_ratio.errorbar(ratio_pt, ratio, yerr=ratio_err, fmt='o',
                                  color=MODEL_COLOR, ms=6, lw=1.5)

        ax_main.axhline(0, color='gray', ls='--', lw=0.8)
        ax_main.set_ylabel(r'$v_2$')
        ax_main.set_title(f'{name}', fontsize=14)
        ax_main.legend(fontsize=10)
        ax_main.grid(alpha=0.2)
        plt.setp(ax_main.get_xticklabels(), visible=False)

        ax_ratio.axhline(1, color='gray', ls='--', lw=0.8)
        ax_ratio.axhspan(0.8, 1.2, alpha=0.1, color='green')
        ax_ratio.set_ylabel('Model/Data')
        ax_ratio.set_xlabel(r'$p_T$ (GeV/$c$)')
        ax_ratio.set_ylim(0, 2.5)
        ax_ratio.grid(alpha=0.2)

        # Chi² with stat ⊕ sys
        if len(d['pt']) > 0:
            c2, ndf = chi2_with_sys(sp, sv, stot, d['pt'], d['v2'], d['v2e'])
            ax_main.text(0.05, 0.92, f'χ²/ndf = {c2:.1f}/{ndf}',
                         transform=ax_main.transAxes, fontsize=11,
                         bbox=dict(boxstyle='round', fc='wheat', alpha=0.5))

    fig.suptitle(r'AMPT-CQMF (OHM, RP-truth): $\alpha_V=1.00$, $\sigma=6$ mb'
                 '\n' r'Au+Au $\sqrt{s_{NN}}=7.7$ GeV, $b\in[4.5,10.5]$ fm (proxy 10-40%)',
                 fontsize=14, y=0.99)
    plt.savefig('ana/pub_v2_best.png', dpi=300, bbox_inches='tight')
    print("Saved ana/pub_v2_best.png")

    # ==================================================================
    # Chi² summary with stat ⊕ sys
    # ==================================================================
    print("\n" + "=" * 70)
    print("χ² SUMMARY — α_V=1.00, σ=6mb (stat ⊕ sys)")
    print("=" * 70)

    # v1 proton
    d = v1_data[2212]
    m = np.abs(d['y']) <= 1.0
    if all_blocks:
        sp = all_blocks[0]
        c2, ndf = chi2_with_sys(sp[0], sp[1], sp[2],  # v1 has stat only
                                d['y'][m], d['v1'][m], d['v1e'][m])
        print(f"v1(y) proton:    χ²/ndf = {c2:.1f}/{ndf}  (stat only — no sys published)")

    for pid, name, tab in [(2212,'proton','Table107'), (-2212,'pbar','Table108'),
                           (211,'pi+','Table110'), (-211,'pi-','Table109')]:
        sp, sv, st, ss, stot = star_v2[pid]
        d = v2_data[pid]
        if len(d['pt']) > 0:
            c2, ndf = chi2_with_sys(sp, sv, stot, d['pt'], d['v2'], d['v2e'])
            print(f"v2(pT) {name:8s}: χ²/ndf = {c2:.1f}/{ndf}  (stat⊕sys)")

    print("=" * 70)
    print("Note: v1 STAR data has statistical errors only (no sys published).")
    print("      v2 uses STAR stat ⊕ sys (avg of +/- sys) in quadrature.")
    print("      Model = RP-truth; STAR = η-sub EP method. Direct comparison")
    print("      requires EP resolution correction (not applied).")
    print("=" * 70)
