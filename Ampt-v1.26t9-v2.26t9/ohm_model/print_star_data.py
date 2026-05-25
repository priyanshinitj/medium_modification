import os
def parse_hepdata_v1(filename, target_energy):
    blocks = []
    with open(filename, 'r') as f:
        lines = f.readlines()
    current_energy = None
    current_x, current_y, current_e = [], [], []
    in_data = False
    for line in lines:
        line = line.strip()
        if "SQRT(S)/NUCLEON" in line:
            parts = line.split("==")
            if len(parts) > 1:
                current_energy = float(parts[1].split()[0])
        elif line.startswith("YRAP") and current_energy == target_energy:
            in_data = True
            current_x, current_y, current_e = [], [], []
        elif in_data and line == "-":
            in_data = False
            blocks.append((current_x, current_y, current_e))
        elif in_data and not line.startswith("*") and not line.startswith("YRAP"):
            parts = line.split(",")
            if len(parts) >= 4:
                try:
                    y = float(parts[0])
                    v1 = float(parts[1])
                    stat = float(parts[2])
                    sys = float(parts[3])
                    current_x.append(y)
                    current_y.append(v1)
                    current_e.append((stat**2 + sys**2)**0.5)
                except ValueError: pass
    if in_data and len(current_x) > 0: blocks.append((current_x, current_y, current_e))
    return blocks

HEPDATA_V1 = "/home/reet/medium_modification/Ampt-v1.26t9-v2.26t9/HEPData-ins1277069-v1-csv"
star_p = parse_hepdata_v1(os.path.join(HEPDATA_V1, "Table3.csv"), 7.7)
star_pi = parse_hepdata_v1(os.path.join(HEPDATA_V1, "Table4.csv"), 7.7)

print("STAR Protons (7.7 GeV):")
if len(star_p) > 0:
    for x, y in zip(star_p[0][0], star_p[0][1]):
        print(f"y: {x:.2f}, v1: {y:+.4f}")
print("\nSTAR Pions (7.7 GeV):")
if len(star_pi) > 0:
    for x, y in zip(star_pi[0][0], star_pi[0][1]):
        print(f"y: {x:.2f}, v1: {y:+.4f}")
