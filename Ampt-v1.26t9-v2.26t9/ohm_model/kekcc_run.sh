#!/bin/bash
# KEKCC Worker Node Script for OHM Model

NEVENTS=${1:-10}
JOB_ID=${LSB_JOBINDEX:-1}

echo "Starting OHM Job $JOB_ID with $NEVENTS events"
echo "Running on node: $(hostname)"
echo "Start time: $(date)"

# Setup isolated run directory
WORKDIR=$PWD/job_${JOB_ID}
mkdir -p "$WORKDIR"
cd "$WORKDIR"

# Symlink executable to avoid heavy copying, copy text inputs
ln -s ../ampt .
cp ../input.ampt .
cp ../input.density .
if [ -f ../model_data.csv ]; then
    cp ../model_data.csv .
fi
mkdir -p ana

# Update input.ampt to run the specified number of events (line 9 = NEVNT)
sed -i "9s/^[0-9]*/${NEVENTS}/" input.ampt

# Generate unique random seed
nrandom=$(date '+%d%H%M%S')${JOB_ID}
# Keep it within standard integer limits
nrandom=$(echo $nrandom | cut -c 1-9)
echo $nrandom > nseed_runtime

# Run simulation
./ampt < nseed_runtime > "nohup_${JOB_ID}.out" 2>&1

# Harvest results
if [ -f ana/ohm_time_evolution.dat ]; then
    cp ana/ohm_time_evolution.dat ../output/ohm_time_evolution_${JOB_ID}.dat
    if [ -f ana/ohm_art_time_evolution.dat ]; then
        cp ana/ohm_art_time_evolution.dat ../output/ohm_art_time_evolution_${JOB_ID}.dat
    fi
    echo "Job $JOB_ID completed successfully."
else
    echo "ERROR: Output not found. AMPT may have crashed."
    cp nohup_${JOB_ID}.out ../logs/crash_${JOB_ID}.out
fi

# Cleanup local workspace
cd ..
rm -rf "$WORKDIR"

echo "End time: $(date)"
