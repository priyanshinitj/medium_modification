#!/bin/bash
set -e

echo "Setting up run directory..."
mkdir -p phase2_test
cp ampt phase2_test/
cp input.ampt phase2_test/
cp input.density phase2_test/
cp model_data.csv phase2_test/
cd phase2_test

# Create ana output directory
mkdir -p ana

# Ensure we run a small number of events
sed -i 's/^.*! nevn.*$/10      ! nevn (number of events)/' input.ampt

echo 12345 > nseed_runtime

echo "Running AMPT-CQMF Phase 2 for 10 events..."
./ampt < nseed_runtime > ampt.log 2>&1

echo "Done. Checking for tterr or crashes:"
grep -i "tterr" ampt.log || echo "No tterr found. Good!"

echo "Checking for NaN or Inf in debug output:"
if [ -f ana/ohm_debug.dat ]; then
    head -n 5 ana/ohm_debug.dat
    grep -i "nan\|inf" ana/ohm_debug.dat || echo "No NaNs found in debug data. Good!"
else
    echo "Warning: ana/ohm_debug.dat not found!"
fi

echo "Test completed."
