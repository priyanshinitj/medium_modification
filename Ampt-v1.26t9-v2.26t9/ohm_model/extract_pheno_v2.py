import sys
import math

# =====================================================================
# STAR BES Phenomenology Extractor v2 (Pure Python)
# Parses ampt.dat on-the-fly to calculate:
#   - v1(y) in rapidity bins   (same as before)
#   - v2(pT) in pT bins        (NEW: for direct STAR v2(pT) comparison)
# Stores cos AND sin moments for full RP-alignment verification
# =====================================================================

def main():
    if len(sys.argv) < 3:
        print("Usage: python3 extract_pheno_v2.py <input_ampt_dat> <output_csv>")
        sys.exit(1)
        
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    # ---- Rapidity bins for v1(y) ----
    Y_MIN = -2.0
    Y_MAX = 2.0
    Y_BINS = 20
    DY = (Y_MAX - Y_MIN) / Y_BINS
    PT_MIN_V1 = 0.4
    PT_MAX_V1 = 2.0
    
    # ---- pT bins for v2(pT) ----
    PT_EDGES = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0]
    PT_BINS = len(PT_EDGES) - 1
    Y_CUT_V2 = 1.0  # |y| < 1.0 for v2(pT), matching STAR

    # Species to track
    target_pids = {2212: 'p', -2212: 'pbar', 211: 'pip', -211: 'pim',
                   321: 'kp', -321: 'km'}
    
    # v1(y) data: data_y[pid][y_bin] = [N, sum_c1, sum_c1_sq, sum_c2, sum_c2_sq,
    #                                       sum_s1, sum_s1_sq, sum_s2, sum_s2_sq]
    data_y = {}
    for pid in target_pids:
        data_y[pid] = [[0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                       for _ in range(Y_BINS)]
    
    # v2(pT) data: data_pt[pid][pt_bin] = [N, sum_c2, sum_c2_sq, sum_s2, sum_s2_sq]
    data_pt = {}
    for pid in target_pids:
        data_pt[pid] = [[0, 0.0, 0.0, 0.0, 0.0] for _ in range(PT_BINS)]
        
    total_events = 0
    total_particles = 0
    
    with open(input_file, 'r') as f:
        particles_to_read = 0
        for line in f:
            parts = line.split()
            if not parts:
                continue
                
            if particles_to_read == 0:
                if len(parts) >= 3:
                    particles_to_read = int(parts[2])
                    total_events += 1
                continue
                
            particles_to_read -= 1
            if len(parts) < 5:
                continue
                
            pid = int(parts[0])
            if pid not in target_pids:
                continue
                
            px = float(parts[1])
            py = float(parts[2])
            pz = float(parts[3])
            m = float(parts[4])
            
            pt_sq = px*px + py*py
            pt = math.sqrt(pt_sq)
            
            if pt < 1e-10:
                continue
                
            e_sq = pt_sq + pz*pz + m*m
            e = math.sqrt(e_sq)
            
            if abs(e - abs(pz)) < 1e-10:
                continue
                
            y = 0.5 * math.log((e + pz) / (e - pz))
            
            # Trig moments
            c1 = px / pt
            c2 = (px*px - py*py) / pt_sq
            s1 = py / pt
            s2 = 2.0 * px * py / pt_sq
            
            total_particles += 1
            
            # ---- Fill v1(y) rapidity bins ----
            if PT_MIN_V1 <= pt <= PT_MAX_V1 and Y_MIN <= y <= Y_MAX:
                y_bin = int((y - Y_MIN) / DY)
                if y_bin < 0: y_bin = 0
                if y_bin >= Y_BINS: y_bin = Y_BINS - 1
                
                bd = data_y[pid][y_bin]
                bd[0] += 1
                bd[1] += c1;  bd[2] += c1*c1
                bd[3] += c2;  bd[4] += c2*c2
                bd[5] += s1;  bd[6] += s1*s1
                bd[7] += s2;  bd[8] += s2*s2
            
            # ---- Fill v2(pT) bins ----
            if abs(y) <= Y_CUT_V2:
                for ib in range(PT_BINS):
                    if PT_EDGES[ib] <= pt < PT_EDGES[ib+1]:
                        bd = data_pt[pid][ib]
                        bd[0] += 1
                        bd[1] += c2;  bd[2] += c2*c2
                        bd[3] += s2;  bd[4] += s2*s2
                        break

    # Write output
    with open(output_file, 'w') as out:
        out.write(f"# events={total_events}\n")
        
        # Section 1: v1(y) rapidity-binned data
        out.write("# SECTION: v1_rapidity\n")
        out.write("pid,y_bin,y_center,N,sum_c1,sum_c1_sq,sum_c2,sum_c2_sq,"
                  "sum_s1,sum_s1_sq,sum_s2,sum_s2_sq\n")
        for pid in target_pids:
            for y_bin in range(Y_BINS):
                y_center = Y_MIN + (y_bin + 0.5) * DY
                d = data_y[pid][y_bin]
                if d[0] > 0:
                    out.write(f"{pid},{y_bin},{y_center:.3f},{d[0]},"
                              f"{d[1]:.6f},{d[2]:.6f},{d[3]:.6f},{d[4]:.6f},"
                              f"{d[5]:.6f},{d[6]:.6f},{d[7]:.6f},{d[8]:.6f}\n")
        
        # Section 2: v2(pT) pT-binned data
        out.write("# SECTION: v2_pt\n")
        out.write("pid,pt_bin,pt_center,N,sum_c2,sum_c2_sq,sum_s2,sum_s2_sq\n")
        for pid in target_pids:
            for ib in range(PT_BINS):
                pt_center = 0.5 * (PT_EDGES[ib] + PT_EDGES[ib+1])
                d = data_pt[pid][ib]
                if d[0] > 0:
                    out.write(f"{pid},{ib},{pt_center:.3f},{d[0]},"
                              f"{d[1]:.6f},{d[2]:.6f},{d[3]:.6f},{d[4]:.6f}\n")
                    
    print(f"Done. Events: {total_events}. Particles: {total_particles}")

if __name__ == '__main__':
    main()
