#!/bin/bash
# KEKCC Worker Node Script for OHM Phenomenology Phase v2
# Now uses extract_pheno_v2.py (with pT-binned v2)

NEVENTS=${1:-100}
JOB_ID=${LSB_JOBINDEX:-1}

echo "Starting OHM Pheno Job $JOB_ID with $NEVENTS events"
echo "Running on node: $(hostname)"

WORKDIR=$PWD/job_${JOB_ID}
mkdir -p "$WORKDIR"
cd "$WORKDIR"

# Setup environment
ln -s ../ampt .
cp ../input.ampt .
cp ../input.density .
cp ../extract_pheno_v2.py .
if [ -f ../model_data.csv ]; then cp ../model_data.csv .; fi
mkdir -p ana

# Update input.ampt for NEVENTS
sed -i "9s/^[0-9]*/${NEVENTS}/" input.ampt

# Random seed
nrandom=$(date '+%d%H%M%S')${JOB_ID}
nrandom=$(echo $nrandom | cut -c 1-9)
echo $nrandom > nseed_runtime

# Run AMPT
./ampt < nseed_runtime > "nohup_${JOB_ID}.out" 2>&1

# Harvest Phenomenology
if [ -f ana/ampt.dat ]; then
    echo "AMPT finished successfully. Running pheno extraction..."
    python3 extract_pheno_v2.py ana/ampt.dat "../output/pheno_v1v2_${JOB_ID}.csv"
    
    if [ $? -eq 0 ]; then
        echo "Job $JOB_ID pheno extraction completed successfully."
    else
        echo "ERROR: python script failed."
        cp nohup_${JOB_ID}.out ../logs/crash_${JOB_ID}.out
    fi
else
    echo "ERROR: ampt.dat not found. AMPT crashed."
    cp nohup_${JOB_ID}.out ../logs/crash_${JOB_ID}.out
fi

# Cleanup
cd ..
rm -rf "$WORKDIR"
