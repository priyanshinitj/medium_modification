#!/bin/bash
# submit_mini_array.sh
# OHM Model: Mini-Array Validation on KEKCC (1000 events)
#
# Validates the new Phase 2 infrastructure (ART, Kaons, Rcoll)
# before the massive 400k campaign.

SCALE="1.00"
NJOBS=10
NEVENTS=100
QUEUE="s"

echo "=========================================================="
echo " OHM Model: Launching Mini-Array Validation (Phase 2)"
echo " Scale: alpha_V = $SCALE"
echo " Total Events: $((NJOBS * NEVENTS)) ($NJOBS jobs x $NEVENTS events)"
echo "=========================================================="

mkdir -p logs output ana
rm -f output/ohm_time_evolution_*.dat
rm -f output/ohm_art_time_evolution_*.dat

# Clean compile
make clean
make

# Create the input.density with the correct 4-line format
cat > input.density << EOF
1.0
2
1.0
${SCALE}
EOF

echo "Submitting array job for alpha_V=$SCALE..."

bsub -q $QUEUE \
     -J "ohm_val[1-${NJOBS}]" \
     -o logs/out_%I.log \
     -e logs/err_%I.log \
     "./kekcc_run.sh $NEVENTS"

echo "Submission complete. Monitor with 'bjobs'."
echo "When finished, run: ./merge_pilot.py"
