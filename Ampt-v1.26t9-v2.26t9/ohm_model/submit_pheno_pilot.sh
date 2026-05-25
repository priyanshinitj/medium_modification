#!/bin/bash
# =====================================================================
# OHM Model: Pilot Phenomenological Scan (KEKCC)
# =====================================================================

SCALE="1.50"
NJOBS=10
NEVENTS=100
CONCURRENCY=10

echo "============================================================"
echo "  OHM Model: Phenomenological Extraction PILOT"
echo "  Total: 1 coupling × $NJOBS jobs × $NEVENTS events = 1000 events"
echo "============================================================"

DIR="pheno_v${SCALE}_pilot"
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
bsub -q s -J "ohm_pheno_pilot[1-${NJOBS}]%${CONCURRENCY}" \
     -o logs/out_%I.log \
     -e logs/err_%I.log \
     ./kekcc_pheno_run.sh $NEVENTS
cd ..

echo "============================================================"
echo "Pilot phenomenological array job submitted."
echo "Monitor with 'bjobs'."
echo "============================================================"
