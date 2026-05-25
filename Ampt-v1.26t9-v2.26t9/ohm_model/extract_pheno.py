import sys
import math

# =====================================================================
# STAR BES Phenomenology Extractor (Pure Python)
# Parses ampt.dat on-the-fly to calculate binned v1 and v2
# Stores cos AND sin moments for full RP-alignment verification
# =====================================================================

def main():
    if len(sys.argv) < 3:
        print("Usage: python3 extract_pheno.py <input_ampt_dat> <output_csv>")
        sys.exit(1)
        
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    # Kinematic Cuts (STAR BES 7.7 GeV)
    PT_MIN = 0.4
    PT_MAX = 2.0
    Y_MIN = -2.0
    Y_MAX = 2.0
    Y_BINS = 20
    DY = (Y_MAX - Y_MIN) / Y_BINS
    
    # Species to track
    # 2212=p, -2212=pbar, 211=pi+, -211=pi-, 321=K+, -321=K-
    target_pids = {2212: 'p', -2212: 'pbar', 211: 'pip', -211: 'pim', 321: 'kp', -321: 'km'}
    
    # Data structure: data[pid][y_bin] = [N, sum_c1, sum_c1_sq, sum_c2, sum_c2_sq,
    #                                        sum_s1, sum_s1_sq, sum_s2, sum_s2_sq]
    data = {}
    for pid in target_pids:
        data[pid] = [[0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] for _ in range(Y_BINS)]
        
    total_events = 0
    total_particles_parsed = 0
    
    with open(input_file, 'r') as f:
        particles_to_read = 0
        for line in f:
            parts = line.split()
            if not parts:
                continue
                
            if particles_to_read == 0:
                # This is an event header
                if len(parts) >= 3:
                    particles_to_read = int(parts[2])
                    total_events += 1
                continue
                
            # This is a particle record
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
            
            if pt < PT_MIN or pt > PT_MAX:
                continue
                
            e_sq = pt_sq + pz*pz + m*m
            e = math.sqrt(e_sq)
            
            # Protect against pathological rapidity: skip particle
            if abs(e - abs(pz)) < 1e-10:
                continue
                
            y = 0.5 * math.log((e + pz) / (e - pz))
            
            if y < Y_MIN or y > Y_MAX:
                continue
                
            y_bin = int((y - Y_MIN) / DY)
            if y_bin < 0: y_bin = 0
            if y_bin >= Y_BINS: y_bin = Y_BINS - 1
            
            # cos moments (flow signal)
            c1 = px / pt            # cos(phi)
            c2 = (px*px - py*py) / pt_sq  # cos(2*phi)
            # sin moments (RP alignment check — should average to ~0)
            s1 = py / pt            # sin(phi)
            s2 = 2.0 * px * py / pt_sq    # sin(2*phi)
            
            bin_data = data[pid][y_bin]
            bin_data[0] += 1
            bin_data[1] += c1
            bin_data[2] += c1 * c1
            bin_data[3] += c2
            bin_data[4] += c2 * c2
            bin_data[5] += s1
            bin_data[6] += s1 * s1
            bin_data[7] += s2
            bin_data[8] += s2 * s2
            total_particles_parsed += 1

    # Write output
    with open(output_file, 'w') as out:
        out.write(f"# events={total_events}\n")
        out.write("pid,y_bin,y_center,N,sum_c1,sum_c1_sq,sum_c2,sum_c2_sq,sum_s1,sum_s1_sq,sum_s2,sum_s2_sq\n")
        for pid in target_pids:
            for y_bin in range(Y_BINS):
                y_center = Y_MIN + (y_bin + 0.5) * DY
                d = data[pid][y_bin]
                if d[0] > 0:
                    out.write(f"{pid},{y_bin},{y_center:.3f},{d[0]},"
                              f"{d[1]:.6f},{d[2]:.6f},{d[3]:.6f},{d[4]:.6f},"
                              f"{d[5]:.6f},{d[6]:.6f},{d[7]:.6f},{d[8]:.6f}\n")
                    
    print(f"Extraction complete. Events: {total_events}. Target particles saved: {total_particles_parsed}")

if __name__ == '__main__':
    main()
