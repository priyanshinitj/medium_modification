import os, glob, numpy as np, matplotlib.pyplot as plt

HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
SCALES = ["0.00", "0.25", "0.50", "0.65", "0.75", "1.00", "1.25", "1.50"]
Y_BINS, Y_MIN, Y_MAX = 20, -2.0, 2.0
DY = (Y_MAX - Y_MIN) / Y_BINS
target_pids = {2212:'p', -2212:r'$\bar{p}$', 211:r'$\pi^+$', -211:r'$\pi^-$', 321:r'$K^+$', -321:r'$K^-$'}

def parse_hepdata_v1(filepath, target_energy=7.7):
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
            if in_block and y_v and '10-40' in str(cent) and energy and abs(energy-target_energy)<0.5:
                results.append((np.array(y_v), np.array(v1_v), np.array(err_v)))
            in_block = False; continue
        if in_block:
            p = line.split(',')
            if len(p)>=3:
                try: y_v.append(float(p[0])); v1_v.append(float(p[1])); err_v.append(abs(float(p[2])))
                except: pass
    if in_block and y_v and '10-40' in str(cent) and energy and abs(energy-target_energy)<0.5:
        results.append((np.array(y_v), np.array(v1_v), np.array(err_v)))
    return results

def aggregate_pheno(scale):
    files = glob.glob(f"pheno_v{scale}/output/*.csv")
    if not files: return None
    agg = {pid: np.zeros((Y_BINS, 9)) for pid in target_pids}
    nevt = 0
    for f in files:
        with open(f) as fin:
            for line in fin:
                if line.startswith('#'):
                    if 'events=' in line: nevt += int(line.strip().split('=')[1])
                    continue
                if line.startswith('pid'): continue
                p = line.strip().split(',')
                if len(p)<12: continue
                pid, yb = int(p[0]), int(p[1])
                if pid in agg:
                    for k,idx in enumerate(range(3,12)): agg[pid][yb][k] += float(p[idx])
    results = {}
    for pid in target_pids:
        y_a, v1_a, v1e, v2_a, v2e = [],[],[],[],[]
        for yb in range(Y_BINS):
            d = agg[pid][yb]; N = d[0]
            if N > 10:
                yc = Y_MIN + (yb+0.5)*DY
                mc1 = d[1]/N; mc2 = d[3]/N
                y_a.append(yc)
                v1_a.append(mc1); v1e.append(np.sqrt(max(0,d[2]/N-mc1**2)/N))
                v2_a.append(mc2); v2e.append(np.sqrt(max(0,d[4]/N-mc2**2)/N))
        results[pid] = {k:np.array(v) for k,v in zip(['y','v1','v1_err','v2','v2_err'],[y_a,v1_a,v1e,v2_a,v2e])}
    return results, nevt

# Load STAR data
star_p = parse_hepdata_v1(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
star_pi = parse_hepdata_v1(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)
os.makedirs('ana', exist_ok=True)
colors = plt.cm.viridis(np.linspace(0.1, 0.9, len(SCALES)))

# Pre-aggregate all scales
all_data = {}
for scale in SCALES:
    r = aggregate_pheno(scale)
    if r: all_data[scale] = r

# ====================== CHI^2 CALCULATION ======================
def compute_chi2(star_y, star_v1, star_err, model_y, model_v1, model_err):
    chi2, ndf = 0.0, 0
    for i, yv in enumerate(star_y):
        idx = np.argmin(np.abs(model_y - yv))
        if abs(model_y[idx] - yv) < 0.15:
            sigma2 = star_err[i]**2 + model_err[idx]**2
            if sigma2 > 0:
                chi2 += (star_v1[i] - model_v1[idx])**2 / sigma2
                ndf += 1
    return chi2, ndf

print("="*70)
print("CHI^2 / NDF for each alpha_V (proton v1, |y|<1, 10-40%)")
print("="*70)
chi2_results = {}
for scale in SCALES:
    if scale not in all_data: continue
    data, nevt = all_data[scale]
    pid = 2212
    if len(star_p) >= 1 and len(data[pid]['y']) > 0:
        mask = np.abs(data[pid]['y']) <= 1.0
        c2, ndf = compute_chi2(star_p[0][0], star_p[0][1], star_p[0][2],
                               data[pid]['y'][mask], data[pid]['v1'][mask], data[pid]['v1_err'][mask])
        chi2_results[scale] = (c2, ndf)
        print(f"  alpha_V = {scale}: chi2/ndf = {c2:.2f}/{ndf} = {c2/ndf:.3f}" if ndf>0 else f"  alpha_V = {scale}: no overlap")

best = min(chi2_results, key=lambda s: chi2_results[s][0]/max(1,chi2_results[s][1]))
print(f"\n  >>> BEST FIT: alpha_V = {best} (chi2/ndf = {chi2_results[best][0]:.2f}/{chi2_results[best][1]})")
print("="*70)

# ====================== PLOT 1: v1(y) proton/antiproton ======================
fig, axes = plt.subplots(1, 2, figsize=(16, 7), sharey=True)
ax = axes[0]
if len(star_p)>=1:
    ax.errorbar(*star_p[0], fmt='ks', ms=10, capsize=4, lw=2, label='STAR p (10-40%)', zorder=10)
for i, scale in enumerate(SCALES):
    if scale not in all_data: continue
    d = all_data[scale][0][2212]
    m = np.abs(d['y'])<=1.0
    lbl = rf'$\alpha_V$={scale}'
    if scale == best: lbl += r' $\bigstar$'
    ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1_err'][m], fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=lbl)
ax.axhline(0,color='gray',ls='--'); ax.axvline(0,color='gray',ls='--',alpha=0.5)
ax.set_xlabel('Rapidity $y$',fontsize=16); ax.set_ylabel(r'$v_1$',fontsize=16)
ax.set_title(r'Proton $v_1(y)$',fontsize=16); ax.legend(fontsize=9,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)

ax = axes[1]
if len(star_p)>=2:
    ax.errorbar(*star_p[1], fmt='ks', ms=10, capsize=4, lw=2, label=r'STAR $\bar{p}$ (10-40%)', zorder=10)
for i, scale in enumerate(SCALES):
    if scale not in all_data: continue
    d = all_data[scale][0][-2212]
    m = np.abs(d['y'])<=1.0
    if len(d['y'][m])>0:
        ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1_err'][m], fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=rf'$\alpha_V$={scale}')
ax.axhline(0,color='gray',ls='--'); ax.axvline(0,color='gray',ls='--',alpha=0.5)
ax.set_xlabel('Rapidity $y$',fontsize=16); ax.set_title(r'Antiproton $v_1(y)$',fontsize=16)
ax.legend(fontsize=9,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)
plt.suptitle(r'AMPT-CQMF (OHM) vs STAR — $\sqrt{s_{NN}}=7.7$ GeV, $b\in[4.5,10.5]$ fm',fontsize=14,y=1.02)
plt.tight_layout(); plt.savefig('ana/star_v1_proton.png',dpi=300,bbox_inches='tight')

# ====================== PLOT 2: v1(y) pions ======================
fig, axes = plt.subplots(1, 2, figsize=(16, 7), sharey=True)
for panel, (pidx, pid, star_idx) in enumerate([(0,211,0),(1,-211,1)]):
    ax = axes[panel]
    if len(star_pi)>star_idx:
        ax.errorbar(*star_pi[star_idx], fmt='ks', ms=10, capsize=4, lw=2, label=f'STAR {target_pids[pid]} (10-40%)', zorder=10)
    for i, scale in enumerate(SCALES):
        if scale not in all_data: continue
        d = all_data[scale][0][pid]; m = np.abs(d['y'])<=1.0
        if len(d['y'][m])>0:
            ax.errorbar(d['y'][m], d['v1'][m], yerr=d['v1_err'][m], fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=rf'$\alpha_V$={scale}')
    ax.axhline(0,color='gray',ls='--'); ax.axvline(0,color='gray',ls='--',alpha=0.5)
    ax.set_xlabel('Rapidity $y$',fontsize=16); ax.set_title(f'{target_pids[pid]} $v_1(y)$',fontsize=16)
    ax.legend(fontsize=9,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)
axes[0].set_ylabel(r'$v_1$',fontsize=16)
plt.suptitle(r'AMPT-CQMF (OHM) vs STAR — $\sqrt{s_{NN}}=7.7$ GeV',fontsize=14,y=1.02)
plt.tight_layout(); plt.savefig('ana/star_v1_pion.png',dpi=300,bbox_inches='tight')

# ====================== PLOT 3: Delta v1 ======================
fig, axes = plt.subplots(1, 2, figsize=(16, 7))
# p - pbar
ax = axes[0]
if len(star_p)>=2:
    cy = np.intersect1d(star_p[0][0], star_p[1][0])
    dv = [star_p[0][1][np.where(star_p[0][0]==y)[0][0]] - star_p[1][1][np.where(star_p[1][0]==y)[0][0]] for y in cy]
    de = [np.sqrt(star_p[0][2][np.where(star_p[0][0]==y)[0][0]]**2 + star_p[1][2][np.where(star_p[1][0]==y)[0][0]]**2) for y in cy]
    ax.errorbar(cy, dv, yerr=de, fmt='ks', ms=10, capsize=4, lw=2, label=r'STAR $\Delta v_1(p-\bar{p})$', zorder=10)
for i, scale in enumerate(SCALES):
    if scale not in all_data: continue
    dp, dpb = all_data[scale][0][2212], all_data[scale][0][-2212]
    cy = np.intersect1d(dp['y'], dpb['y']); cy = cy[np.abs(cy)<=1.0]
    if len(cy)>0:
        dv = [dp['v1'][np.where(dp['y']==y)[0][0]]-dpb['v1'][np.where(dpb['y']==y)[0][0]] for y in cy]
        de = [np.sqrt(dp['v1_err'][np.where(dp['y']==y)[0][0]]**2+dpb['v1_err'][np.where(dpb['y']==y)[0][0]]**2) for y in cy]
        ax.errorbar(cy, dv, yerr=de, fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=rf'$\alpha_V$={scale}')
ax.axhline(0,color='gray',ls='--'); ax.set_xlabel('Rapidity $y$',fontsize=16)
ax.set_ylabel(r'$\Delta v_1$',fontsize=16); ax.set_title(r'$\Delta v_1(p-\bar{p})$',fontsize=16)
ax.legend(fontsize=9,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)

# pi+ - pi-
ax = axes[1]
if len(star_pi)>=2:
    cy = np.intersect1d(star_pi[0][0], star_pi[1][0])
    dv = [star_pi[0][1][np.where(star_pi[0][0]==y)[0][0]] - star_pi[1][1][np.where(star_pi[1][0]==y)[0][0]] for y in cy]
    de = [np.sqrt(star_pi[0][2][np.where(star_pi[0][0]==y)[0][0]]**2 + star_pi[1][2][np.where(star_pi[1][0]==y)[0][0]]**2) for y in cy]
    ax.errorbar(cy, dv, yerr=de, fmt='ks', ms=10, capsize=4, lw=2, label=r'STAR $\Delta v_1(\pi^+-\pi^-)$', zorder=10)
for i, scale in enumerate(SCALES):
    if scale not in all_data: continue
    dp, dm = all_data[scale][0][211], all_data[scale][0][-211]
    cy = np.intersect1d(dp['y'], dm['y']); cy = cy[np.abs(cy)<=1.0]
    if len(cy)>0:
        dv = [dp['v1'][np.where(dp['y']==y)[0][0]]-dm['v1'][np.where(dm['y']==y)[0][0]] for y in cy]
        de = [np.sqrt(dp['v1_err'][np.where(dp['y']==y)[0][0]]**2+dm['v1_err'][np.where(dm['y']==y)[0][0]]**2) for y in cy]
        ax.errorbar(cy, dv, yerr=de, fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=rf'$\alpha_V$={scale}')
ax.axhline(0,color='gray',ls='--'); ax.set_xlabel('Rapidity $y$',fontsize=16)
ax.set_title(r'$\Delta v_1(\pi^+-\pi^-)$',fontsize=16)
ax.legend(fontsize=9,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)
plt.suptitle(r'Flow Splitting — $\sqrt{s_{NN}}=7.7$ GeV',fontsize=14,y=1.02)
plt.tight_layout(); plt.savefig('ana/star_delta_v1.png',dpi=300,bbox_inches='tight')

# ====================== PLOT 4: v2(y) all species ======================
fig, axes = plt.subplots(2, 2, figsize=(16, 14))
for ax, pid, name in zip(axes.flat, [2212,-2212,211,-211], ['Proton',r'$\bar{p}$',r'$\pi^+$',r'$\pi^-$']):
    for i, scale in enumerate(SCALES):
        if scale not in all_data: continue
        d = all_data[scale][0][pid]; m = np.abs(d['y'])<=1.0
        if len(d['y'][m])>0:
            ax.errorbar(d['y'][m], d['v2'][m], yerr=d['v2_err'][m], fmt='o', color=colors[i], ms=5, lw=1.5, alpha=0.8, label=rf'$\alpha_V$={scale}')
    ax.axhline(0,color='gray',ls='--'); ax.axvline(0,color='gray',ls='--',alpha=0.5)
    ax.set_xlabel('Rapidity $y$',fontsize=14); ax.set_ylabel(r'$v_2$',fontsize=14)
    ax.set_title(f'{name} $v_2(y)$',fontsize=16); ax.legend(fontsize=8,ncol=2); ax.set_xlim(-1,1); ax.grid(alpha=0.3)
plt.suptitle(r'AMPT-CQMF (OHM) $v_2(y)$ — $\sqrt{s_{NN}}=7.7$ GeV',fontsize=14,y=1.01)
plt.tight_layout(); plt.savefig('ana/star_v2_rapidity.png',dpi=300,bbox_inches='tight')

# ====================== PLOT 5: Delta v2 integrated ======================
print("\n" + "="*70)
print("Integrated v2 (|y|<1) and Delta v2 = v2(particle) - v2(antiparticle)")
print("="*70)
# STAR integrated delta v2 from Figure6a: p-pbar at 7.7 GeV = 0.0464 +/- 0.0065
star_dv2_ppbar = (0.0464, 0.0065)

fig, ax = plt.subplots(figsize=(10, 7))
alpha_vals, dv2_vals, dv2_errs = [], [], []
for scale in SCALES:
    if scale not in all_data: continue
    dp, dpb = all_data[scale][0][2212], all_data[scale][0][-2212]
    mp = np.abs(dp['y'])<=1.0; mpb = np.abs(dpb['y'])<=1.0
    if np.sum(mp)>0 and np.sum(mpb)>0:
        v2p = np.mean(dp['v2'][mp]); v2pb = np.mean(dpb['v2'][mpb])
        e2p = np.sqrt(np.sum(dp['v2_err'][mp]**2))/np.sum(mp)
        e2pb = np.sqrt(np.sum(dpb['v2_err'][mpb]**2))/np.sum(mpb)
        dv2 = v2p - v2pb; dv2e = np.sqrt(e2p**2 + e2pb**2)
        alpha_vals.append(float(scale)); dv2_vals.append(dv2); dv2_errs.append(dv2e)
        print(f"  alpha_V={scale}: v2(p)={v2p:.4f}, v2(pbar)={v2pb:.4f}, Dv2={dv2:.4f}+/-{dv2e:.4f}")

ax.errorbar(alpha_vals, dv2_vals, yerr=dv2_errs, fmt='bo-', ms=8, lw=2, label=r'OHM $\Delta v_2(p-\bar{p})$')
ax.axhspan(star_dv2_ppbar[0]-star_dv2_ppbar[1], star_dv2_ppbar[0]+star_dv2_ppbar[1], alpha=0.3, color='red', label=f'STAR = {star_dv2_ppbar[0]}±{star_dv2_ppbar[1]}')
ax.axhline(star_dv2_ppbar[0], color='red', ls='--', lw=2)
ax.set_xlabel(r'$\alpha_V$',fontsize=16); ax.set_ylabel(r'$\Delta v_2(p-\bar{p})$',fontsize=16)
ax.set_title(r'$\Delta v_2$ vs Coupling — $\sqrt{s_{NN}}=7.7$ GeV, 10-40%',fontsize=16)
ax.legend(fontsize=14); ax.grid(alpha=0.3)
plt.tight_layout(); plt.savefig('ana/star_delta_v2_vs_alpha.png',dpi=300,bbox_inches='tight')

print("\nAll plots saved to ana/")
