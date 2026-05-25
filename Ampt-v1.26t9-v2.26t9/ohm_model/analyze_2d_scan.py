#!/usr/bin/env python3
import os

def parse_v1_curve(csv_file, pid_target):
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
    
    if not v1_lines: return 0.0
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
    
    fit_x = [p[0] for p in points if -0.8 <= p[0] <= 0.8 and p[2] > 0]
    fit_y = [p[1] for p in points if -0.8 <= p[0] <= 0.8 and p[2] > 0]
    slope = 0
    if len(fit_x) > 1:
        xm = sum(fit_x)/len(fit_x); ym = sum(fit_y)/len(fit_y)
        num = sum((x-xm)*(y-ym) for x,y in zip(fit_x,fit_y))
        den = sum((x-xm)**2 for x in fit_x)
        if den: slope = num/den
    return slope

seeds = ["12345", "54321", "99887"]
mscales = ["0.00", "0.15", "0.25", "0.35"]
vscales = ["0.00", "0.50", "1.00", "2.00"]

# Target values based on STAR data at 7.7 GeV (10-40%)
TARGET_P = +0.030
TARGET_PI = -0.028

results = []

for ms in mscales:
    for vs in vscales:
        p_slopes, pi_slopes = [], []
        for seed in seeds:
            csv = f"scan_2d/m{ms}_v{vs}_s{seed}/pheno_m{ms}_v{vs}_s{seed}.csv"
            if os.path.exists(csv):
                p_slopes.append(parse_v1_curve(csv, 2212))
                pi_slopes.append(parse_v1_curve(csv, 211))
        
        if len(p_slopes) == len(seeds):
            p_mean = sum(p_slopes)/len(p_slopes)
            p_std = (sum((s-p_mean)**2 for s in p_slopes)/max(len(p_slopes)-1,1))**0.5
            
            pi_mean = sum(pi_slopes)/len(pi_slopes)
            pi_std = (sum((s-pi_mean)**2 for s in pi_slopes)/max(len(pi_slopes)-1,1))**0.5
            
            # Avoid division by zero if std is unusually small
            p_err = max(p_std, 0.001)
            pi_err = max(pi_std, 0.001)
            
            chi2 = ((p_mean - TARGET_P)/p_err)**2 + ((pi_mean - TARGET_PI)/pi_err)**2
            
            results.append({
                'm_scale': ms, 'v_scale': vs,
                'p_mean': p_mean, 'p_std': p_std,
                'pi_mean': pi_mean, 'pi_std': pi_std,
                'chi2': chi2
            })

results.sort(key=lambda x: x['chi2'])

print(f"{'m_scale':<8} | {'v_scale':<8} | {'p dv1/dy':>10} | {'p std':>8} | {'pi dv1/dy':>10} | {'pi std':>8} | {'Score (Chi2)':>12}")
print("-" * 85)
for r in results:
    print(f"{r['m_scale']:<8} | {r['v_scale']:<8} | {r['p_mean']:>10.4f} | {r['p_std']:>8.4f} | {r['pi_mean']:>10.4f} | {r['pi_std']:>8.4f} | {r['chi2']:>12.2f}")
