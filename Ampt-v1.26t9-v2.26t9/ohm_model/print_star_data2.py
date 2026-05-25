import os, numpy as np
def parse_hepdata_v1_flow(filepath, target_energy=7.7):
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

HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
star_p = parse_hepdata_v1_flow(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
star_pi = parse_hepdata_v1_flow(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)

print("STAR Protons (7.7 GeV, 10-40%):")
if len(star_p) > 0:
    for x, y in zip(star_p[0][0], star_p[0][1]):
        print(f"y: {x:+.2f}, v1: {y:+.5f}")
print("\nSTAR Pions (7.7 GeV, 10-40%):")
if len(star_pi) > 0:
    for x, y in zip(star_pi[0][0], star_pi[0][1]):
        print(f"y: {x:+.2f}, v1: {y:+.5f}")
