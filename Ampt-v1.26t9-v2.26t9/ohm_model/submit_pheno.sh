#!/bin/bash
# =====================================================================
# OHM Model: Phenomenological Production Scan (KEKCC)
# =====================================================================

SCALES=("0.00" "0.25" "0.50" "0.65" "0.75" "1.00" "1.25" "1.50")
NJOBS=500
NEVENTS=100
CONCURRENCY=50

echo "============================================================"
echo "  OHM Model: Phenomenological Extraction (STAR BES)"
echo "  Total: ${#SCALES[@]} couplings × $NJOBS jobs × $NEVENTS events"
echo "============================================================"

for SCALE in "${SCALES[@]}"; do
    DIR="pheno_v${SCALE}"
    echo ""
    echo ">>> Setting up α_V = ${SCALE} in ${DIR}/ ..."

    mkdir -p "$DIR/logs"
    mkdir -p "$DIR/output"

    # Copy executable and inputs
    ln -sf "$(pwd)/ampt" "$DIR/ampt"
    cp input.ampt "$DIR/"
    cp kekcc_pheno_run.sh "$DIR/"
    cp extract_pheno.py "$DIR/"
    if [ -f model_data.csv ]; then cp model_data.csv "$DIR/"; fi

    # Write coupling-specific input.density
    cat > "$DIR/input.density" << EOF
1.0
2
1.0
${SCALE}
EOF

    # Submit array job
    cd "$DIR"
    chmod +x kekcc_pheno_run.sh
    bsub -q s -J "ohm_pheno_${SCALE}[1-${NJOBS}]%${CONCURRENCY}" \
         -o logs/out_%I.log \
         -e logs/err_%I.log \
         ./kekcc_pheno_run.sh $NEVENTS
    cd ..
done

echo "============================================================"
echo "All phenomenological array jobs submitted."
echo "Monitor with 'bjobs'."
echo "============================================================"
