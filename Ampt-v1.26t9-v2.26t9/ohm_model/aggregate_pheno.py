import os
import glob
import numpy as np
import matplotlib.pyplot as plt

# =====================================================================
# OHM Pheno: Local Aggregation and Sanity Check
# Computes exact particle-weighted errors and plots v1, v2
# =====================================================================

PILOT_DIR = "pheno_pilot_v1.50"
# We'll just look for any csv in the current directory if they extracted it here
# Wait, let's assume they extract it to pheno_v1.50_pilot/output/
search_path = "pheno_v1.50_pilot/output/*.csv"
files = glob.glob(search_path)

if not files:
    print(f"No CSV files found in {search_path}. Please extract the tarball!")
    exit(1)

# PIDs: 2212=p, -2212=pbar, 211=pi+, -211=pi-, 321=K+, -321=K-
# 20 y-bins
Y_BINS = 20
target_pids = {2212: 'p', -2212: 'pbar', 211: 'pi+', -211: 'pi-', 321: 'K+', -321: 'K-'}

# data[pid][y_bin] = [N, sum_c1, sum_c1_sq, sum_c2, sum_c2_sq, y_center]
agg_data = {pid: np.zeros((Y_BINS, 6)) for pid in target_pids.keys()}

print(f"Aggregating {len(files)} files...")

for f in files:
    with open(f, 'r') as fin:
        header = fin.readline()
        for line in fin:
            parts = line.strip().split(',')
            if len(parts) < 8: continue
            
            pid = int(parts[0])
            y_bin = int(parts[1])
            y_center = float(parts[2])
            N = int(parts[3])
            s_c1 = float(parts[4])
            s_c1sq = float(parts[5])
            s_c2 = float(parts[6])
            s_c2sq = float(parts[7])
            
            if pid in agg_data:
                agg_data[pid][y_bin][0] += N
                agg_data[pid][y_bin][1] += s_c1
                agg_data[pid][y_bin][2] += s_c1sq
                agg_data[pid][y_bin][3] += s_c2
                agg_data[pid][y_bin][4] += s_c2sq
                agg_data[pid][y_bin][5] = y_center # Keep track of y_center

# Calculate means and errors
results = {pid: {'y': [], 'v1': [], 'v1_err': [], 'v2': [], 'v2_err': []} for pid in target_pids}

for pid in target_pids:
    for y_bin in range(Y_BINS):
        d = agg_data[pid][y_bin]
        N = d[0]
        y_center = d[5]
        
        if N > 5: # Need a minimum number of particles to trust the bin
            v1_mean = d[1] / N
            v1_var  = (d[2] / N) - (v1_mean**2)
            v1_err  = np.sqrt(max(0, v1_var) / N) # Standard error of the mean
            
            v2_mean = d[3] / N
            v2_var  = (d[4] / N) - (v2_mean**2)
            v2_err  = np.sqrt(max(0, v2_var) / N)
            
            results[pid]['y'].append(y_center)
            results[pid]['v1'].append(v1_mean)
            results[pid]['v1_err'].append(v1_err)
            results[pid]['v2'].append(v2_mean)
            results[pid]['v2_err'].append(v2_err)

# =====================================================================
# Sanity Plot 1: v1(y) Antisymmetry (Protons)
# =====================================================================
pid = 2212 # Proton
plt.figure(figsize=(8, 6))
plt.errorbar(results[pid]['y'], results[pid]['v1'], yerr=results[pid]['v1_err'], 
             fmt='ro-', linewidth=2, label=r'Proton $v_1(y)$')

# Plot the odd component (v1(y) - v1(-y))/2 to check for even contamination
y_arr = np.array(results[pid]['y'])
v1_arr = np.array(results[pid]['v1'])
# Simple reflection for perfectly symmetric bins:
v1_odd = []
y_odd = []
for i in range(len(y_arr)):
    y_val = y_arr[i]
    if y_val > 0:
        # find matching -y
        idx_neg = np.argmin(np.abs(y_arr + y_val))
        if abs(y_arr[idx_neg] + y_val) < 0.01:
            v_odd = (v1_arr[i] - v1_arr[idx_neg]) / 2.0
            v1_odd.append(v_odd)
            y_odd.append(y_val)

if len(y_odd) > 0:
    plt.plot(y_odd, v1_odd, 'k--', linewidth=2, label=r'Odd Component $(v_1(y)-v_1(-y))/2$')
    # Plot mirror for negative y
    plt.plot([-y for y in y_odd], [-v for v in v1_odd], 'k--', linewidth=2)

plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
plt.xlabel('Rapidity $y$', fontsize=16)
plt.ylabel('Directed Flow $v_1$', fontsize=16)
plt.title(r'Sanity Check: Proton $v_1(y)$ Antisymmetry', fontsize=16)
plt.legend(fontsize=14)
plt.grid(alpha=0.3)
plt.tight_layout()
os.makedirs('ana', exist_ok=True)
plt.savefig('ana/pilot_v1_antisymmetry.png', dpi=300)

# =====================================================================
# Sanity Plot 2: v2(y) Symmetry (Protons & Pions)
# =====================================================================
plt.figure(figsize=(8, 6))
plt.errorbar(results[2212]['y'], results[2212]['v2'], yerr=results[2212]['v2_err'], 
             fmt='ro-', linewidth=2, label=r'Proton $v_2(y)$')
plt.errorbar(results[211]['y'], results[211]['v2'], yerr=results[211]['v2_err'], 
             fmt='go-', linewidth=2, label=r'$\pi^+ \ v_2(y)$')

plt.axhline(0, color='gray', linestyle='--')
plt.axvline(0, color='gray', linestyle='--')
plt.xlabel('Rapidity $y$', fontsize=16)
plt.ylabel('Elliptic Flow $v_2$', fontsize=16)
plt.title(r'Sanity Check: $v_2(y)$ Symmetry & Positivity', fontsize=16)
plt.legend(fontsize=14)
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig('ana/pilot_v2_symmetry.png', dpi=300)

print("Sanity checks complete. Plots saved to ana/pilot_v1_antisymmetry.png and ana/pilot_v2_symmetry.png")
