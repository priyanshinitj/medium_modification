import os, sys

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
mscales = ["1.00", "0.75", "0.50", "0.25", "0.10", "0.05", "0.00"]

print(f"{'m_scale':<8} | {'p dv1/dy':>10} | {'pi dv1/dy':>10}")
print("-" * 35)

for ms in mscales:
    p_slopes, pi_slopes = [], []
    for seed in seeds:
        csv = f"mscale_scan/m{ms}_s{seed}/pheno_m{ms}_s{seed}.csv"
        if os.path.exists(csv):
            _, p_slope = parse_v1_curve(csv, 2212)
            _, pi_slope = parse_v1_curve(csv, 211)
            p_slopes.append(p_slope)
            pi_slopes.append(pi_slope)
    
    if p_slopes:
        print(f"{ms:<8} | {sum(p_slopes)/len(p_slopes):>10.4f} | {sum(pi_slopes)/len(pi_slopes):>10.4f}")

# Pure ZPC
p_slopes, pi_slopes = [], []
for seed in seeds:
    csv = f"mscale_scan/m0.00_s{seed}/pheno_iqmc0.csv"
    if os.path.exists(csv):
        _, p_slope = parse_v1_curve(csv, 2212)
        _, pi_slope = parse_v1_curve(csv, 211)
        p_slopes.append(p_slope)
        pi_slopes.append(pi_slope)
if p_slopes:
    print(f"{'iqmc=0':<8} | {sum(p_slopes)/len(p_slopes):>10.4f} | {sum(pi_slopes)/len(pi_slopes):>10.4f}")

