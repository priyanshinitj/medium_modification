#!/bin/bash
# =====================================================================
# OHM Model: Phase 3 — σ-parton scan + α_V refinement
# Strategy: 
#   1. σ scan at fixed α_V=1.00 → find best parton cross section
#   2. α_V scan at 0.75, 1.00, 1.25 with each σ
# Grid: 3 α_V × 3 σ = 9 configurations
# =====================================================================

# α_V values (best 3 from χ² analysis)
ALPHA_V_LIST=("0.75" "1.00" "1.25")

# σ_parton scan: screening mass μ for each cross section
# σ = 9πα²/(2μ²) with α=0.33
#   3 mb  → μ = 2.265 fm⁻¹ (current default)
#   6 mb  → μ = 1.602 fm⁻¹
#   10 mb → μ = 1.241 fm⁻¹
declare -A SIGMA_MAP
SIGMA_MAP["3mb"]="2.265d0"
SIGMA_MAP["6mb"]="1.602d0"
SIGMA_MAP["10mb"]="1.241d0"

NJOBS=500
NEVENTS=400
CONCURRENCY=50

echo "============================================================"
echo "  OHM Model: Phase 3 — σ scan + α_V refinement"
echo "  ${#ALPHA_V_LIST[@]} couplings × ${#SIGMA_MAP[@]} σ values"
echo "  = $((${#ALPHA_V_LIST[@]} * ${#SIGMA_MAP[@]})) configs"
echo "  × $NJOBS jobs × $NEVENTS events/job"
echo "============================================================"

for SIGMA_LABEL in "3mb" "6mb" "10mb"; do
    MU_VAL="${SIGMA_MAP[$SIGMA_LABEL]}"
    
    for ALPHA_V in "${ALPHA_V_LIST[@]}"; do
        DIR="pheno_a${ALPHA_V}_s${SIGMA_LABEL}"
        echo ""
        echo ">>> Setting up α_V=${ALPHA_V}, σ=${SIGMA_LABEL} (μ=${MU_VAL}) in ${DIR}/ ..."

        mkdir -p "$DIR/logs"
        mkdir -p "$DIR/output"

        # Copy executable and inputs
        ln -sf "$(pwd)/ampt" "$DIR/ampt"
        cp input.ampt "$DIR/"
        cp kekcc_pheno_run_v2.sh "$DIR/"
        cp extract_pheno_v2.py "$DIR/"
        if [ -f model_data.csv ]; then cp model_data.csv "$DIR/"; fi

        # Modify parton screening mass in input.ampt (line 23)
        sed -i "23s/.*/${MU_VAL}\t\t! parton screening mass in fm^(-1)/" "$DIR/input.ampt"

        # Write coupling-specific input.density
        cat > "$DIR/input.density" << EOF
1.0
2
1.0
${ALPHA_V}
EOF

        # Submit array job
        cd "$DIR"
        chmod +x kekcc_pheno_run_v2.sh
        bsub -q s -J "ohm_a${ALPHA_V}_s${SIGMA_LABEL}[1-${NJOBS}]%${CONCURRENCY}" \
             -o logs/out_%I.log \
             -e logs/err_%I.log \
             ./kekcc_pheno_run_v2.sh $NEVENTS
        cd ..
    done
done

echo ""
echo "============================================================"
echo "All Phase 3 jobs submitted."
echo "Total: $((${#ALPHA_V_LIST[@]} * ${#SIGMA_MAP[@]} * NJOBS)) jobs"
echo "Monitor with 'bjobs'."
echo "============================================================"
