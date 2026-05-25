#!/usr/bin/env python3
"""Analyze multi-seed v_scale test: print v1(y) curves and per-seed slopes."""
import os, sys

def parse_v1_curve(csv_file, pid_target=2212):
    """Extract v1(y) data for a given PID from the pheno CSV."""
    v1_lines = []
    with open(csv_file, 'r') as f:
        in_v1 = False
        for line in f:
            if "# SECTION: v1_rapidity" in line:
                in_v1 = True; continue
            if "# SECTION:" in line and in_v1:
                in_v1 = False; continue
            line = line.strip()
            if not line or line.startswith('#'): continue
            if in_v1: v1_lines.append(line.split(','))
    
    if not v1_lines: return [], 0.0
    
    header = {c: i for i, c in enumerate(v1_lines[0])}
    points = []
    for row in v1_lines[1:]:
        pid = int(row[header['pid']])
        if pid != pid_target: continue
        y = float(row[header['y_center']])
        n = int(row[header['N']])
        c1 = float(row[header['sum_c1']])
        v1 = c1/n if n > 0 else 0
        points.append((y, v1, n))
    
    # Linear fit in |y| < 0.8
    fit_x = [p[0] for p in points if -0.8 <= p[0] <= 0.8 and p[2] > 0]
    fit_y = [p[1] for p in points if -0.8 <= p[0] <= 0.8 and p[2] > 0]
    slope = 0
    if len(fit_x) > 1:
        xm = sum(fit_x)/len(fit_x); ym = sum(fit_y)/len(fit_y)
        num = sum((x-xm)*(y-ym) for x,y in zip(fit_x,fit_y))
        den = sum((x-xm)**2 for x in fit_x)
        if den: slope = num/den
    
    return points, slope

seeds = ["12345", "54321", "99887"]
vscales = ["0.00", "1.00"]

for vs in vscales:
    print(f"\n{'='*70}")
    print(f"  v_scale = {vs}")
    print(f"{'='*70}")
    
    slopes = []
    for seed in seeds:
        tag = f"v{vs}_s{seed}"
        csv = f"vsign_test/{tag}/pheno_{tag}.csv"
        if not os.path.exists(csv):
            print(f"  Seed {seed}: MISSING")
            continue
        
        points, slope = parse_v1_curve(csv)
        slopes.append(slope)
        
        print(f"\n  Seed {seed}: proton dv1/dy = {slope:+.4f}")
        print(f"  {'y':>6} | {'v1':>8} | {'N':>5}")
        print(f"  {'-'*25}")
        for y, v1, n in sorted(points):
            marker = " <--" if -0.8 <= y <= 0.8 else ""
            print(f"  {y:>6.2f} | {v1:>+8.4f} | {n:>5d}{marker}")
    
    if slopes:
        mean_s = sum(slopes)/len(slopes)
        std_s = (sum((s-mean_s)**2 for s in slopes)/max(len(slopes)-1,1))**0.5
        print(f"\n  >>> Mean slope = {mean_s:+.4f} ± {std_s:.4f} (N={len(slopes)} seeds)")
        print(f"  >>> Sign: {'POSITIVE' if mean_s > 0 else 'NEGATIVE'}")

print(f"\n{'='*70}")
print(f"  STAR BES-I (7.7 GeV, 10-40%): proton dv1/dy ≈ -0.01")
print(f"{'='*70}")
