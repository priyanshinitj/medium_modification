import sys
import glob
import os

def analyze_file(csv_file):
    v1_lines = []
    v2_lines = []
    with open(csv_file, 'r') as f:
        in_v1 = False
        in_v2 = False
        for line in f:
            if "# SECTION: v1_rapidity" in line:
                in_v1 = True
                in_v2 = False
                continue
            if "# SECTION: v2_pt" in line:
                in_v1 = False
                in_v2 = True
                continue
            
            line = line.strip()
            if not line or line.startswith('#'):
                continue
                
            if in_v1:
                v1_lines.append(line.split(','))
            elif in_v2:
                v2_lines.append(line.split(','))
                
    # V1 Analysis
    header1 = v1_lines[0]
    p1 = {col: i for i, col in enumerate(header1)}
    
    fit_x, fit_y = [], []
    for row in v1_lines[1:]:
        if int(row[p1['pid']]) == 2212:
            y = float(row[p1['y_center']])
            n = int(row[p1['N']])
            c1 = float(row[p1['sum_c1']])
            if n > 0 and -0.8 <= y <= 0.8:
                fit_x.append(y)
                fit_y.append(c1/n)
                
    slope = 0
    if len(fit_x) > 1:
        x_mean = sum(fit_x)/len(fit_x)
        y_mean = sum(fit_y)/len(fit_y)
        num = sum((x-x_mean)*(y-y_mean) for x, y in zip(fit_x, fit_y))
        den = sum((x-x_mean)**2 for x in fit_x)
        if den != 0: slope = num/den
        
    # V2 Analysis
    header2 = v2_lines[0]
    p2 = {col: i for i, col in enumerate(header2)}
    
    v2_07 = 0
    v2_13 = 0
    
    for row in v2_lines[1:]:
        if int(row[p2['pid']]) == 2212:
            pt = float(row[p2['pt_center']])
            n = int(row[p2['N']])
            c2 = float(row[p2['sum_c2']])
            if n > 0:
                if abs(pt - 0.7) < 0.1:
                    v2_07 = c2/n
                elif abs(pt - 1.3) < 0.1:
                    v2_13 = c2/n
                    
    return slope, v2_07, v2_13

print(f"{'Alpha_V':<10} | {'dv1/dy':<10} | {'v2(0.7)':<10} | {'v2(1.3)':<10}")
print("-" * 47)
for alpha in ["0.50", "0.75", "1.00"]:
    csv_file = f"alpha_scan/run_{alpha}/pheno_v1v2_{alpha}.csv"
    if os.path.exists(csv_file):
        slope, v2_07, v2_13 = analyze_file(csv_file)
        print(f"{alpha:<10} | {slope:<10.4f} | {v2_07:<10.4f} | {v2_13:<10.4f}")
    else:
        print(f"{alpha:<10} | {'Missing':<10} | {'Missing':<10} | {'Missing':<10}")
