"""
Phase 3 Aggregator + Plotter
Reads the v2-extractor CSV format (two sections: v1_rapidity + v2_pt)
Compares v1(y) and v2(pT) against STAR BES HEPData
"""
import os, glob, sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# =====================================================================
# Configuration
# =====================================================================
BASE = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/ohm_model"
HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
HEPDATA_V2 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1395151-v2-csv"

Y_BINS, Y_MIN, Y_MAX = 20, -2.0, 2.0
DY = (Y_MAX - Y_MIN) / Y_BINS
PT_EDGES = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0]
PT_BINS = len(PT_EDGES) - 1

target_pids = {2212:'p', -2212:r'$\bar{p}$', 211:r'$\pi^+$', -211:r'$\pi^-$',
               321:r'$K^+$', -321:r'$K^-$'}

# =====================================================================
# Parsing functions
# =====================================================================
def parse_hepdata_v1_flow(filepath, target_energy=7.7):
    """Parse v1(y) from HEPData ins1277069."""
    results = []
    with open(filepath) as f: lines = f.readlines()
    in_block = False; cent = None; energy = None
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

def parse_hepdata_v2_pt(filepath):
    """Parse v2(pT) from HEPData ins1395151. Returns (pt, v2, stat_err, sys_err)."""
    pt, v2, stat, syst = [], [], [], []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('PT'):
                continue
            p = line.split(',')
            if len(p) >= 4:
                try:
                    pt.append(float(p[0]))
                    v2.append(float(p[1]))
                    stat.append(abs(float(p[2])))
                    syst.append(abs(float(p[4])) if len(p) >= 6 else 0)
                except: pass
    return np.array(pt), np.array(v2), np.array(stat), np.array(syst)


def aggregate_v2_format(dirpath):
    """Aggregate CSV files from extract_pheno_v2.py output."""
    files = glob.glob(os.path.join(dirpath, "output/*.csv"))
    if not files:
        return None

    agg_y = {pid: np.zeros((Y_BINS, 9)) for pid in target_pids}
    agg_pt = {pid: np.zeros((PT_BINS, 5)) for pid in target_pids}
    nevt = 0

    for fpath in files:
        section = None
        with open(fpath) as fin:
            for line in fin:
                if line.startswith('#'):
                    if 'events=' in line:
                        nevt += int(line.strip().split('=')[1])
                    if 'SECTION: v1_rapidity' in line:
                        section = 'v1'
                    elif 'SECTION: v2_pt' in line:
                        section = 'v2'
                    continue
                if line.startswith('pid'):
                    continue

                p = line.strip().split(',')

                if section == 'v1' and len(p) >= 12:
                    pid, yb = int(p[0]), int(p[1])
                    if pid in agg_y:
                        for k in range(9):
                            agg_y[pid][yb][k] += float(p[3 + k])

                elif section == 'v2' and len(p) >= 8:
                    pid, ptb = int(p[0]), int(p[1])
                    if pid in agg_pt:
                        for k in range(5):
                            agg_pt[pid][ptb][k] += float(p[3 + k])

    # Reduce v1(y)
    res_v1 = {}
    for pid in target_pids:
        y_a, v1_a, v1e = [], [], []
        for yb in range(Y_BINS):
            d = agg_y[pid][yb]; N = d[0]
            if N > 10:
                yc = Y_MIN + (yb + 0.5) * DY
                mc1 = d[1] / N
                y_a.append(yc)
                v1_a.append(mc1)
                v1e.append(np.sqrt(max(0, d[2] / N - mc1**2) / N))
        res_v1[pid] = {k: np.array(v) for k, v in
                       zip(['y', 'v1', 'v1_err'], [y_a, v1_a, v1e])}

    # Reduce v2(pT)
    res_v2 = {}
    for pid in target_pids:
        pt_a, v2_a, v2e = [], [], []
        for ib in range(PT_BINS):
            d = agg_pt[pid][ib]; N = d[0]
            if N > 10:
                ptc = 0.5 * (PT_EDGES[ib] + PT_EDGES[ib + 1])
                mc2 = d[1] / N
                pt_a.append(ptc)
                v2_a.append(mc2)
                v2e.append(np.sqrt(max(0, d[2] / N - mc2**2) / N))
        res_v2[pid] = {k: np.array(v) for k, v in
                       zip(['pt', 'v2', 'v2_err'], [pt_a, v2_a, v2e])}

    return res_v1, res_v2, nevt


def aggregate_legacy_format(dirpath):
    """Aggregate old-format CSV files (v1 only, no v2_pt section)."""
    files = glob.glob(os.path.join(dirpath, "output/*.csv"))
    if not files:
        return None

    agg_y = {pid: np.zeros((Y_BINS, 9)) for pid in target_pids}
    nevt = 0

    for fpath in files:
        with open(fpath) as fin:
            for line in fin:
                if line.startswith('#'):
                    if 'events=' in line:
                        nevt += int(line.strip().split('=')[1])
                    continue
                if line.startswith('pid'):
                    continue
                p = line.strip().split(',')
                if len(p) >= 12:
                    pid, yb = int(p[0]), int(p[1])
                    if pid in agg_y:
                        for k in range(9):
                            agg_y[pid][yb][k] += float(p[3 + k])

    res_v1 = {}
    for pid in target_pids:
        y_a, v1_a, v1e = [], [], []
        for yb in range(Y_BINS):
            d = agg_y[pid][yb]; N = d[0]
            if N > 10:
                yc = Y_MIN + (yb + 0.5) * DY
                mc1 = d[1] / N
                y_a.append(yc)
                v1_a.append(mc1)
                v1e.append(np.sqrt(max(0, d[2] / N - mc1**2) / N))
        res_v1[pid] = {k: np.array(v) for k, v in
                       zip(['y', 'v1', 'v1_err'], [y_a, v1_a, v1e])}

    return res_v1, None, nevt


def smart_aggregate(dirpath):
    """Try v2 format first, fall back to legacy."""
    # Peek at first CSV to detect format
    csvs = glob.glob(os.path.join(dirpath, "output/*.csv"))
    if not csvs:
        return None
    with open(csvs[0]) as f:
        content = f.read()
    if 'SECTION: v2_pt' in content:
        return aggregate_v2_format(dirpath)
    else:
        return aggregate_legacy_format(dirpath)

# =====================================================================
# Chi^2 computation
# =====================================================================
def compute_chi2(star_x, star_y, star_err, model_x, model_y, model_err):
    chi2, ndf = 0.0, 0
    for i, xv in enumerate(star_x):
        idx = np.argmin(np.abs(model_x - xv))
        if abs(model_x[idx] - xv) < 0.15:
            sigma2 = star_err[i]**2 + model_err[idx]**2
            if sigma2 > 0:
                chi2 += (star_y[i] - model_y[idx])**2 / sigma2
                ndf += 1
    return chi2, ndf


# =====================================================================
# Main
# =====================================================================
if __name__ == '__main__':
    os.makedirs('ana', exist_ok=True)

    # -- Detect available configurations --
    # Phase3 naming: pheno_a{alpha}_s{sigma}
    # Legacy naming: pheno_v{alpha}
    configs = {}
    
    # Phase 3 directories
    for d in sorted(glob.glob(os.path.join(BASE, "pheno_a*_s*"))):
        name = os.path.basename(d)
        parts = name.replace('pheno_a', '').split('_s')
        if len(parts) == 2:
            alpha, sigma = parts
            label = f"α={alpha}, σ={sigma}"
            r = smart_aggregate(d)
            if r:
                configs[label] = {'alpha': alpha, 'sigma': sigma, 'data': r}

    # Legacy directories (only α_V = 0.75, 1.00, 1.25)
    for alpha in ['0.75', '1.00', '1.25']:
        d = os.path.join(BASE, f"pheno_v{alpha}")
        label = f"α={alpha}, σ=3mb"
        if label not in configs and os.path.isdir(d):
            r = smart_aggregate(d)
            if r:
                configs[label] = {'alpha': alpha, 'sigma': '3mb', 'data': r}

    # Pilot
    pilot_dir = os.path.join(BASE, "phase3_pilot")
    if os.path.isdir(pilot_dir):
        r = smart_aggregate(pilot_dir)
        if r:
            configs['pilot'] = {'alpha': '1.00', 'sigma': '3mb', 'data': r}

    if not configs:
        print("ERROR: No data found!")
        sys.exit(1)

    print(f"Found {len(configs)} configurations:")
    for label, c in configs.items():
        _, _, nevt = c['data']
        print(f"  {label}: {nevt} events")

    # -- Load STAR data --
    star_v1_p = parse_hepdata_v1_flow(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
    star_v1_pi = parse_hepdata_v1_flow(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)

    star_v2_tables = {
        2212: parse_hepdata_v2_pt(os.path.join(HEPDATA_V2, "Table107.csv")),   # proton
        -2212: parse_hepdata_v2_pt(os.path.join(HEPDATA_V2, "Table108.csv")),  # pbar
        -211: parse_hepdata_v2_pt(os.path.join(HEPDATA_V2, "Table109.csv")),   # pi-
        211: parse_hepdata_v2_pt(os.path.join(HEPDATA_V2, "Table110.csv")),    # pi+
    }

    # Color scheme
    color_cycle = plt.cm.tab10(np.linspace(0, 1, 10))

    # ==================================================================
    # PLOT 1: v1(y) — Proton, best configs
    # ==================================================================
    fig, axes = plt.subplots(1, 2, figsize=(16, 7), sharey=True)

    # Proton panel
    ax = axes[0]
    if len(star_v1_p) >= 1:
        ax.errorbar(*star_v1_p[0], fmt='ks', ms=10, capsize=4, lw=2,
                    label='STAR (10-40%)', zorder=10)
    for i, (label, c) in enumerate(sorted(configs.items())):
        if label == 'pilot': continue
        v1d = c['data'][0][2212]
        m = np.abs(v1d['y']) <= 1.0
        ax.errorbar(v1d['y'][m], v1d['v1'][m], yerr=v1d['v1_err'][m],
                    fmt='o', color=color_cycle[i], ms=5, lw=1.5, alpha=0.8,
                    label=label)
    ax.axhline(0, color='gray', ls='--'); ax.axvline(0, color='gray', ls='--', alpha=0.5)
    ax.set_xlabel('Rapidity $y$', fontsize=16); ax.set_ylabel(r'$v_1$', fontsize=16)
    ax.set_title(r'Proton $v_1(y)$', fontsize=16)
    ax.legend(fontsize=8, ncol=2); ax.set_xlim(-1, 1); ax.grid(alpha=0.3)

    # Pion panel
    ax = axes[1]
    if len(star_v1_pi) >= 1:
        ax.errorbar(*star_v1_pi[0], fmt='ks', ms=10, capsize=4, lw=2,
                    label=r'STAR $\pi^+$ (10-40%)', zorder=10)
    for i, (label, c) in enumerate(sorted(configs.items())):
        if label == 'pilot': continue
        v1d = c['data'][0][211]
        m = np.abs(v1d['y']) <= 1.0
        if len(v1d['y'][m]) > 0:
            ax.errorbar(v1d['y'][m], v1d['v1'][m], yerr=v1d['v1_err'][m],
                        fmt='o', color=color_cycle[i], ms=5, lw=1.5, alpha=0.8,
                        label=label)
    ax.axhline(0, color='gray', ls='--'); ax.axvline(0, color='gray', ls='--', alpha=0.5)
    ax.set_xlabel('Rapidity $y$', fontsize=16)
    ax.set_title(r'$\pi^+$ $v_1(y)$', fontsize=16)
    ax.legend(fontsize=8, ncol=2); ax.set_xlim(-1, 1); ax.grid(alpha=0.3)

    plt.suptitle(r'AMPT-CQMF (OHM) vs STAR — $\sqrt{s_{NN}}=7.7$ GeV, 10-40%',
                 fontsize=14, y=1.02)
    plt.tight_layout()
    plt.savefig('ana/phase3_v1.png', dpi=300, bbox_inches='tight')
    print("Saved ana/phase3_v1.png")

    # ==================================================================
    # PLOT 2: v2(pT) — 4-panel (proton, pbar, pi+, pi-)
    # ==================================================================
    has_v2 = any(c['data'][1] is not None for c in configs.values()
                 if c != configs.get('pilot'))
    if has_v2:
        fig, axes = plt.subplots(2, 2, figsize=(16, 14))
        species = [(2212, 'Proton'), (-2212, r'$\bar{p}$'),
                   (211, r'$\pi^+$'), (-211, r'$\pi^-$')]

        for ax, (pid, name) in zip(axes.flat, species):
            # STAR data
            if pid in star_v2_tables:
                sp, sv, se, ss = star_v2_tables[pid]
                ax.errorbar(sp, sv, yerr=se, fmt='ks', ms=10, capsize=4, lw=2,
                            label='STAR (10-40%)', zorder=10)

            # Model configs
            for i, (label, c) in enumerate(sorted(configs.items())):
                if label == 'pilot': continue
                v2d = c['data'][1]
                if v2d is None: continue
                d = v2d[pid]
                if len(d['pt']) > 0:
                    ax.errorbar(d['pt'], d['v2'], yerr=d['v2_err'],
                                fmt='o', color=color_cycle[i], ms=5, lw=1.5,
                                alpha=0.8, label=label)

            ax.axhline(0, color='gray', ls='--')
            ax.set_xlabel(r'$p_T$ (GeV/$c$)', fontsize=14)
            ax.set_ylabel(r'$v_2$', fontsize=14)
            ax.set_title(f'{name} $v_2(p_T)$', fontsize=16)
            ax.legend(fontsize=8, ncol=2)
            ax.set_xlim(0, 2.5); ax.grid(alpha=0.3)

        plt.suptitle(r'AMPT-CQMF (OHM) vs STAR BES-I — $v_2(p_T)$, $\sqrt{s_{NN}}=7.7$ GeV',
                     fontsize=14, y=1.01)
        plt.tight_layout()
        plt.savefig('ana/phase3_v2_pt.png', dpi=300, bbox_inches='tight')
        print("Saved ana/phase3_v2_pt.png")
    else:
        print("No v2(pT) data available yet (legacy format only). "
              "Re-run with extract_pheno_v2.py to get pT-binned v2.")

    # ==================================================================
    # Chi^2 summary table
    # ==================================================================
    print("\n" + "=" * 80)
    print("χ² / NDF SUMMARY")
    print("=" * 80)
    print(f"{'Config':<30} {'v1(p) χ²/ndf':<20} {'v2(p) χ²/ndf':<20} "
          f"{'v2(π+) χ²/ndf':<20}")
    print("-" * 80)

    for label, c in sorted(configs.items()):
        if label == 'pilot': continue
        v1d, v2d, nevt = c['data']
        row = f"{label:<30}"

        # v1 proton chi2
        d = v1d[2212]
        if len(star_v1_p) >= 1 and len(d['y']) > 0:
            m = np.abs(d['y']) <= 1.0
            c2, ndf = compute_chi2(star_v1_p[0][0], star_v1_p[0][1], star_v1_p[0][2],
                                   d['y'][m], d['v1'][m], d['v1_err'][m])
            row += f"{c2:.1f}/{ndf:<14}"
        else:
            row += f"{'—':<20}"

        # v2(pT) proton chi2
        if v2d is not None and len(v2d[2212]['pt']) > 0:
            sp, sv, se, ss = star_v2_tables[2212]
            c2, ndf = compute_chi2(sp, sv, se,
                                   v2d[2212]['pt'], v2d[2212]['v2'], v2d[2212]['v2_err'])
            row += f"{c2:.1f}/{ndf:<14}"
        else:
            row += f"{'—':<20}"

        # v2(pT) pi+ chi2
        if v2d is not None and len(v2d[211]['pt']) > 0:
            sp, sv, se, ss = star_v2_tables[211]
            c2, ndf = compute_chi2(sp, sv, se,
                                   v2d[211]['pt'], v2d[211]['v2'], v2d[211]['v2_err'])
            row += f"{c2:.1f}/{ndf:<14}"
        else:
            row += f"{'—':<20}"

        print(row)

    print("=" * 80)
    print("\nAll done.")
