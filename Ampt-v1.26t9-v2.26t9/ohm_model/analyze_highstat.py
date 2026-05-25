#!/usr/bin/env python3
"""Analyze high-stat 3-point validation runs."""
import os, sys

def parse_v1_slope(csv_file, pid_target):
    """Extract dv1/dy slope for a given PID from pheno CSV."""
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
    
    if not v1_lines: return None, []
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
    return slope, points

seeds = ["12345", "54321", "99887"]

configs = [
    ("A_baseline",   "iqmc=0 (pure baseline)"),
    ("B_iqmc2_zero", "iqmc=2, m=0, v=0 (infra only)"),
    ("C_physics",    "iqmc=2, m=0.25, v=2.0 (best)"),
]

# STAR targets
TARGET_P = +0.030
TARGET_PI = -0.028

print("=" * 90)
print(f"{'Config':<35} | {'p dv1/dy':>10} | {'p σ':>8} | {'π dv1/dy':>10} | {'π σ':>8}")
print("=" * 90)

for tag, label in configs:
    p_slopes, pi_slopes = [], []
    for seed in seeds:
        csv = f"highstat_validation/{tag}_s{seed}/pheno_{tag}_s{seed}.csv"
        if os.path.exists(csv):
            ps, _ = parse_v1_slope(csv, 2212)
            pis, _ = parse_v1_slope(csv, 211)
            if ps is not None: p_slopes.append(ps)
            if pis is not None: pi_slopes.append(pis)
    
    if p_slopes:
        p_mean = sum(p_slopes)/len(p_slopes)
        p_std = (sum((s-p_mean)**2 for s in p_slopes)/max(len(p_slopes)-1,1))**0.5
        pi_mean = sum(pi_slopes)/len(pi_slopes)
        pi_std = (sum((s-pi_mean)**2 for s in pi_slopes)/max(len(pi_slopes)-1,1))**0.5
        
        print(f"{label:<35} | {p_mean:>+10.4f} | {p_std:>8.4f} | {pi_mean:>+10.4f} | {pi_std:>8.4f}")
        
        # Print per-seed for transparency
        for i, seed in enumerate(seeds):
            if i < len(p_slopes):
                print(f"  seed {seed}: p={p_slopes[i]:+.4f}, π={pi_slopes[i]:+.4f}")
    else:
        print(f"{label:<35} | {'MISSING':>10} | {'-':>8} | {'MISSING':>10} | {'-':>8}")

print("=" * 90)
print(f"{'STAR BES-I 7.7 GeV (10-40%)':<35} | {TARGET_P:>+10.4f} |          | {TARGET_PI:>+10.4f} |")
print("=" * 90)

# Comparison: is (A) ≈ (B)?
print("\n--- Diagnostic: A vs B (baseline consistency check) ---")
print("If A ≈ B, the iqmc=2 infrastructure itself is neutral.")
print("If A ≠ B, there's a software artifact in the grid/density machinery.\n")

# Comparison: C vs A (does CQMF help?)
print("--- Diagnostic: C vs A (does CQMF physics help?) ---")
print("C should keep pion negative while not worsening proton vs A.")
