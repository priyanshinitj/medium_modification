#!/bin/bash
# Quick pilot: 10 jobs × 100 events for ONE config to validate v2(pT) pipeline

ALPHA_V="1.00"
SIGMA_LABEL="3mb"
MU_VAL="2.265d0"
NJOBS=10
NEVENTS=100

DIR="phase3_pilot"
echo "============================================================"
echo "  Phase 3 PILOT: α_V=${ALPHA_V}, σ=${SIGMA_LABEL}"
echo "  $NJOBS jobs × $NEVENTS events = $((NJOBS*NEVENTS)) events"
echo "============================================================"

mkdir -p "$DIR/logs" "$DIR/output"

ln -sf "$(pwd)/ampt" "$DIR/ampt"
cp input.ampt "$DIR/"
cp kekcc_pheno_run_v2.sh "$DIR/"
cp extract_pheno_v2.py "$DIR/"
if [ -f model_data.csv ]; then cp model_data.csv "$DIR/"; fi

sed -i "23s/.*/${MU_VAL}\t\t! parton screening mass in fm^(-1)/" "$DIR/input.ampt"

cat > "$DIR/input.density" << EOF
1.0
2
1.0
${ALPHA_V}
EOF

cd "$DIR"
chmod +x kekcc_pheno_run_v2.sh
bsub -q s -J "phase3_pilot[1-${NJOBS}]" \
     -o logs/out_%I.log \
     -e logs/err_%I.log \
     ./kekcc_pheno_run_v2.sh $NEVENTS
cd ..

echo "Pilot submitted. Validate output CSV has v2_pt section."
echo "============================================================"
