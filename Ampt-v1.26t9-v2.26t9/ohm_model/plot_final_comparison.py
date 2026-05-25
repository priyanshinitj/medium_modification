#!/usr/bin/env python3
"""
Publication-quality comparison plots: AMPT baseline vs CQMF vs STAR BES-I 7.7 GeV
Reads pheno CSVs (from KEKCC final runs) and STAR HEPData tables.
"""
import os, sys, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# ── Paths ──
HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
HEPDATA_V2 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1395151-v2-csv"
DATA_DIR = "final_data"  # will contain extracted pheno CSVs
OUT_DIR = "ana"

os.makedirs(OUT_DIR, exist_ok=True)

seeds = ["12345", "54321", "99887"]
configs = [
    ("D1_baseline", "AMPT Baseline (iqmc=0)", "#2196F3", "o"),
    ("D2_cqmf",     "AMPT+CQMF (m=0.25,v=2.0)", "#E91E63", "s"),
]

# ── STAR HEPData parsers ──
def parse_star_v1(filepath, target_energy=7.7):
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

def parse_star_v2(filepath):
    pt, v2, stat, sys_p = [], [], [], []
    with open(filepath) as f:
        for line in f:
            if line.startswith('#') or line.startswith('PT'): continue
            parts = line.strip().split(',')
            if len(parts) >= 5:
                try:
                    pt.append(float(parts[0]))
                    v2.append(float(parts[1]))
                    st = abs(float(parts[2]))
                    sy = abs(float(parts[4]))
                    stat.append(st)
                    sys_p.append((st**2 + sy**2)**0.5)
                except: pass
    return np.array(pt), np.array(v2), np.array(stat), np.array(sys_p)

# ── Model data parsers ──
def parse_model_v1(csv_file, pid_target):
    v1_lines = []
    with open(csv_file, 'r') as f:
        in_v1 = False
        for line in f:
            if "# SECTION: v1_rapidity" in line: in_v1 = True; continue
            if "# SECTION:" in line and in_v1: in_v1 = False; continue
            line = line.strip()
            if not line or line.startswith('#'): continue
            if in_v1: v1_lines.append(line.split(','))
    if not v1_lines: return [], [], []
    header = {c: i for i, c in enumerate(v1_lines[0])}
    pts = []
    for row in v1_lines[1:]:
        pid = int(row[header['pid']])
        if pid != pid_target: continue
        y = float(row[header['y_center']])
        n = int(row[header['N']])
        c1 = float(row[header['sum_c1']])
        pts.append((y, c1, n))
    return pts

def parse_model_v2(csv_file, pid_target):
    v2_lines = []
    with open(csv_file, 'r') as f:
        in_v2 = False
        for line in f:
            if "# SECTION: v2_pt" in line: in_v2 = True; continue
            if "# SECTION:" in line and in_v2: in_v2 = False; continue
            line = line.strip()
            if not line or line.startswith('#'): continue
            if in_v2: v2_lines.append(line.split(','))
    if not v2_lines: return [], [], []
    header = {c: i for i, c in enumerate(v2_lines[0])}
    pts = []
    for row in v2_lines[1:]:
        pid = int(row[header['pid']])
        if pid != pid_target: continue
        pt = float(row[header['pt_center']])
        n = int(row[header['N']])
        c2 = float(row[header['sum_c2']])
        pts.append((pt, c2, n))
    return pts

def combine_seeds(all_pts):
    """Combine data across seeds: returns (x, val, err) arrays."""
    combined = {}
    for pts in all_pts:
        for x, c, n in pts:
            xr = round(x, 3)
            if xr not in combined: combined[xr] = {'c': 0.0, 'n': 0}
            combined[xr]['c'] += c
            combined[xr]['n'] += n
    x_arr, v_arr, e_arr = [], [], []
    for xr in sorted(combined.keys()):
        n = combined[xr]['n']; c = combined[xr]['c']
        if n > 10:
            v = c / n
            err = (1.0 - v**2)**0.5 / n**0.5
            x_arr.append(xr); v_arr.append(v); e_arr.append(err)
    return np.array(x_arr), np.array(v_arr), np.array(e_arr)

# ── Style ──
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 14,
    'axes.linewidth': 1.2,
    'xtick.major.width': 1.2,
    'ytick.major.width': 1.2,
    'legend.fontsize': 11,
    'figure.dpi': 150,
})

# =====================================================================
# FIGURE 1: v1(y) — proton and pion
# =====================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# Load STAR v1
star_v1_p = parse_star_v1(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
star_v1_pi = parse_star_v1(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)

for ax, pid, star_blocks, title, ylabel in [
    (ax1, 2212, star_v1_p, r"Proton $v_1(y)$", r"$v_1$"),
    (ax2, 211, star_v1_pi, r"$\pi^+$ $v_1(y)$", r"$v_1$"),
]:
    # STAR data
    if len(star_blocks) >= 1:
        sy, sv, se = star_blocks[0]
        ax.errorbar(sy, sv, yerr=se, fmt='k*', ms=12, capsize=4, lw=1.5,
                    label='STAR BES-I 7.7 GeV', zorder=10)
    
    # Model data
    for tag, label, color, marker in configs:
        all_pts = []
        for seed in seeds:
            csv = os.path.join(DATA_DIR, f"pheno_{tag}_s{seed}.csv")
            if os.path.exists(csv):
                all_pts.append(parse_model_v1(csv, pid))
        if all_pts:
            x, v, e = combine_seeds(all_pts)
            ax.errorbar(x, v, yerr=e, fmt=f'{marker}-', color=color, ms=6,
                       capsize=3, lw=1.5, label=label, alpha=0.85)
    
    ax.axhline(0, color='gray', ls='--', lw=0.8)
    ax.set_xlabel('Rapidity $y$', fontsize=14)
    ax.set_ylabel(ylabel, fontsize=14)
    ax.set_title(title, fontsize=15, fontweight='bold')
    ax.set_xlim(-1.2, 1.2)
    ax.legend(loc='best', framealpha=0.9)
    ax.grid(True, alpha=0.3)

fig.suptitle(r'Au+Au $\sqrt{s_{NN}}$ = 7.7 GeV, 10-40%, $\sigma\approx$1.7 mb',
             fontsize=16, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, 'v1_comparison.png'), dpi=200, bbox_inches='tight')
print(f"Saved {OUT_DIR}/v1_comparison.png")

# =====================================================================
# FIGURE 2: v2(pT) — all species  (2×3 grid)
# =====================================================================
star_v2_tables = {
    2212:  ("Table107.csv", r"Proton $v_2(p_T)$"),
    -2212: ("Table108.csv", r"$\bar{p}$ $v_2(p_T)$"),
    211:   ("Table110.csv", r"$\pi^+$ $v_2(p_T)$"),
    -211:  ("Table109.csv", r"$\pi^-$ $v_2(p_T)$"),
    321:   ("Table112.csv", r"$K^+$ $v_2(p_T)$"),
    -321:  ("Table111.csv", r"$K^-$ $v_2(p_T)$"),
}

fig, axes = plt.subplots(2, 3, figsize=(18, 11))
axes = axes.flatten()

for idx, (pid, (table, title)) in enumerate(star_v2_tables.items()):
    ax = axes[idx]
    
    # STAR data
    star_file = os.path.join(HEPDATA_V2, table)
    if os.path.exists(star_file):
        spt, sv2, sstat, stot = parse_star_v2(star_file)
        ax.errorbar(spt, sv2, yerr=sstat, fmt='k*', ms=10, capsize=4, lw=1.5,
                    label='STAR', zorder=10)
    
    # Model data
    for tag, label, color, marker in configs:
        all_pts = []
        for seed in seeds:
            csv = os.path.join(DATA_DIR, f"pheno_{tag}_s{seed}.csv")
            if os.path.exists(csv):
                all_pts.append(parse_model_v2(csv, pid))
        if all_pts:
            x, v, e = combine_seeds(all_pts)
            # Only plot where stats are reasonable
            mask = x <= 2.0
            ax.errorbar(x[mask], v[mask], yerr=e[mask], fmt=f'{marker}-',
                       color=color, ms=6, capsize=3, lw=1.5, label=label, alpha=0.85)
    
    ax.axhline(0, color='gray', ls='--', lw=0.8)
    ax.set_xlabel(r'$p_T$ (GeV/$c$)', fontsize=13)
    ax.set_ylabel(r'$v_2$', fontsize=13)
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.set_xlim(0, 2.2)
    ax.legend(loc='upper left', framealpha=0.9, fontsize=9)
    ax.grid(True, alpha=0.3)

fig.suptitle(r'$v_2(p_T)$: Au+Au $\sqrt{s_{NN}}$ = 7.7 GeV, 10-40%',
             fontsize=16, fontweight='bold', y=1.01)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, 'v2_comparison.png'), dpi=200, bbox_inches='tight')
print(f"Saved {OUT_DIR}/v2_comparison.png")

# =====================================================================
# FIGURE 3: Δv2(pT) = CQMF - Baseline (the key diagnostic)
# =====================================================================
fig, axes = plt.subplots(1, 3, figsize=(16, 5))

for idx, (pid, name) in enumerate([(2212, "Proton"), (211, r"$\pi^+$"), (321, r"$K^+$")]):
    ax = axes[idx]
    
    base_data, cqmf_data = {}, {}
    for seed in seeds:
        for tag, store in [("D1_baseline", base_data), ("D2_cqmf", cqmf_data)]:
            csv = os.path.join(DATA_DIR, f"pheno_{tag}_s{seed}.csv")
            if not os.path.exists(csv): continue
            for pt, c2, n in parse_model_v2(csv, pid):
                ptr = round(pt, 3)
                if ptr not in store: store[ptr] = {'c': 0, 'n': 0}
                store[ptr]['c'] += c2; store[ptr]['n'] += n
    
    pts_common = sorted(set(base_data.keys()) & set(cqmf_data.keys()))
    x_arr, dv2_arr, err_arr = [], [], []
    for ptr in pts_common:
        if ptr > 2.0: continue
        bn = base_data[ptr]['n']; cn = cqmf_data[ptr]['n']
        if bn < 100 or cn < 100: continue
        bv2 = base_data[ptr]['c'] / bn
        cv2 = cqmf_data[ptr]['c'] / cn
        be = (1 - bv2**2)**0.5 / bn**0.5
        ce = (1 - cv2**2)**0.5 / cn**0.5
        err = (be**2 + ce**2)**0.5
        x_arr.append(ptr); dv2_arr.append(cv2 - bv2); err_arr.append(err)
    
    ax.errorbar(x_arr, dv2_arr, yerr=err_arr, fmt='rs-', ms=7, capsize=4, lw=1.5)
    ax.axhline(0, color='gray', ls='--', lw=1.2)
    ax.fill_between([0, 2.2], [-0.003]*2, [0.003]*2, alpha=0.15, color='gray',
                    label='±0.003 band')
    ax.set_xlabel(r'$p_T$ (GeV/$c$)', fontsize=13)
    ax.set_ylabel(r'$\Delta v_2$ (CQMF − Base)', fontsize=13)
    ax.set_title(f'{name}', fontsize=14, fontweight='bold')
    ax.set_xlim(0, 2.1)
    ax.set_ylim(-0.02, 0.02)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

fig.suptitle(r'CQMF Effect: $\Delta v_2(p_T)$ = CQMF − Baseline',
             fontsize=15, fontweight='bold')
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, 'delta_v2.png'), dpi=200, bbox_inches='tight')
print(f"Saved {OUT_DIR}/delta_v2.png")

print("\nAll plots saved to ana/")
