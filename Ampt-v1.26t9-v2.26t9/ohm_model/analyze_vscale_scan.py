#!/usr/bin/env python3
"""Analyze v_scale scan: extract proton dv1/dy, v2(pT) anchors, and pion v2."""
import os, sys

def analyze_file(csv_file):
    v1_lines, v2_lines = [], []
    with open(csv_file, 'r') as f:
        section = None
        for line in f:
            if "# SECTION: v1_rapidity" in line:
                section = 'v1'; continue
            if "# SECTION: v2_pt" in line:
                section = 'v2'; continue
            line = line.strip()
            if not line or line.startswith('#'): continue
            if section == 'v1': v1_lines.append(line.split(','))
            elif section == 'v2': v2_lines.append(line.split(','))

    # --- v1 slope for protons (|y| < 0.8) ---
    h1 = {c: i for i, c in enumerate(v1_lines[0])}
    fit_x, fit_y = [], []
    for row in v1_lines[1:]:
        if int(row[h1['pid']]) != 2212: continue
        y, n, c1 = float(row[h1['y_center']]), int(row[h1['N']]), float(row[h1['sum_c1']])
        if n > 0 and -0.8 <= y <= 0.8:
            fit_x.append(y); fit_y.append(c1/n)
    slope = 0
    if len(fit_x) > 1:
        xm = sum(fit_x)/len(fit_x); ym = sum(fit_y)/len(fit_y)
        num = sum((x-xm)*(y-ym) for x,y in zip(fit_x,fit_y))
        den = sum((x-xm)**2 for x in fit_x)
        if den: slope = num/den

    # --- v2(pT) for protons at anchor bins ---
    h2 = {c: i for i, c in enumerate(v2_lines[0])}
    proton_v2 = {}
    pion_v2 = {}
    for row in v2_lines[1:]:
        pid = int(row[h2['pid']])
        pt = float(row[h2['pt_center']])
        n = int(row[h2['N']])
        c2 = float(row[h2['sum_c2']])
        if n > 0:
            v2val = c2/n
            if pid == 2212:
                proton_v2[f"{pt:.1f}"] = (v2val, n)
            elif pid == 211:
                pion_v2[f"{pt:.1f}"] = (v2val, n)

    pv2_07 = proton_v2.get("0.7", (0, 0))
    pv2_13 = proton_v2.get("1.3", (0, 0))
    
    # Integrated pion v2 (0.2 < pT < 2.0)
    pion_sum_c2, pion_sum_n = 0, 0
    for row in v2_lines[1:]:
        pid = int(row[h2['pid']])
        pt = float(row[h2['pt_center']])
        n = int(row[h2['N']])
        c2 = float(row[h2['sum_c2']])
        if pid == 211 and 0.2 <= pt <= 2.0:
            pion_sum_c2 += c2
            pion_sum_n += n
    pion_int_v2 = pion_sum_c2/pion_sum_n if pion_sum_n > 0 else 0

    return slope, pv2_07, pv2_13, pion_int_v2

# STAR BES-I reference values (7.7 GeV, 10-40% centrality, approximate)
star_dv1dy = -0.01  # approximate proton dv1/dy slope
star_pv2_07 = 0.04  # approximate proton v2 at pT~0.7 GeV

print("=" * 80)
print(f"{'v_scale':<8} | {'p dv1/dy':>10} | {'p v2(0.7)':>10} {'(N)':>5} | {'p v2(1.3)':>10} {'(N)':>5} | {'π+ <v2>':>10}")
print("-" * 80)

for vs in ["0.00", "0.25", "0.50", "0.75", "1.00"]:
    csv = f"vscale_scan/run_{vs}/pheno_{vs}.csv"
    if os.path.exists(csv):
        s, pv07, pv13, piv2 = analyze_file(csv)
        print(f"{vs:<8} | {s:>10.4f} | {pv07[0]:>10.4f} {pv07[1]:>5d} | {pv13[0]:>10.4f} {pv13[1]:>5d} | {piv2:>10.4f}")
    else:
        print(f"{vs:<8} | {'MISSING':>10} | {'':>10} {'':>5} | {'':>10} {'':>5} | {'':>10}")

print("=" * 80)
print(f"{'STAR':>8} | {star_dv1dy:>10.4f} | {star_pv2_07:>10.4f} {'':>5} | {'':>10} {'':>5} | {'':>10}")
print("=" * 80)
