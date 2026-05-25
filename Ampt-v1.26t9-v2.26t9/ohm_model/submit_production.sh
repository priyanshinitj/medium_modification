#!/bin/bash
# =====================================================================
# OHM Model: Full Production Scan (KEKCC)
# =====================================================================
# Produces 50,000 events per coupling configuration
# across 8 values of α_V: 0.00, 0.25, 0.50, 0.65, 0.75, 1.00, 1.25, 1.50
#
# Architecture:
#   500 array jobs × 100 events/job = 50,000 events per α_V
#   8 couplings → 400,000 total events
#   Max 50 concurrent jobs per coupling to avoid queue saturation
# =====================================================================

SCALES=("0.00" "0.25" "0.50" "0.65" "0.75" "1.00" "1.25" "1.50")

NJOBS=500
NEVENTS=100
CONCURRENCY=50

echo "============================================================"
echo "  OHM Model: 50k-Event Production Scan"
echo "  Total: ${#SCALES[@]} couplings × $NJOBS jobs × $NEVENTS events"
echo "============================================================"

for SCALE in "${SCALES[@]}"; do
    DIR="prod_v${SCALE}"
    echo ""
    echo ">>> Setting up α_V = ${SCALE} in ${DIR}/ ..."

    # Create isolated directory
    mkdir -p "$DIR/logs"
    mkdir -p "$DIR/output"
    mkdir -p "$DIR/ana"

    # Copy executable and inputs
    ln -sf "$(pwd)/ampt" "$DIR/ampt"
    cp input.ampt "$DIR/"
    cp kekcc_run.sh "$DIR/"
    cp merge_pilot.py "$DIR/"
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
    bsub -q s -J "ohm_${SCALE}[1-${NJOBS}]%${CONCURRENCY}" \
         -o logs/out_%I.log -e logs/err_%I.log \
         ./kekcc_run.sh ${NEVENTS}
    cd ..

    echo "    Submitted ohm_${SCALE}[1-${NJOBS}]"
done

echo ""
echo "============================================================"
echo "  All submissions complete!"
echo "  Monitor: bjobs"
echo "  When done, run in each prod_v* folder:"
echo "    python3 merge_pilot.py"
echo "============================================================"
