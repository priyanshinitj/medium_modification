#!/bin/bash
EVENTS=300
MU_VAL="1.602d0" # for 6mb
ALPHAS=("0.50" "0.75" "1.00")

mkdir -p alpha_scan
cd alpha_scan

for ALPHA in "${ALPHAS[@]}"; do
    echo "Running Alpha_V = $ALPHA"
    mkdir -p "run_$ALPHA/ana"
    cd "run_$ALPHA"
    ln -sf ../../ampt .
    cp ../../model_data.csv .
    cp ../../extract_pheno_v2.py .
    cp ../../input.ampt .
    
    # Configure input.ampt
    sed -i "23s/.*/${MU_VAL}\t\t! parton screening mass in fm^(-1)/" input.ampt
    sed -i "9s/.*/${EVENTS}    ! NEVNT/" input.ampt
    
    # Configure input.density
    cat > input.density << DENSITY
1.0
2
1.0
${ALPHA}
DENSITY

    echo 12345 > nseed_runtime
    ./ampt < nseed_runtime > stdout.log 2>&1
    
    python3 extract_pheno_v2.py ana/ampt.dat pheno_v1v2_${ALPHA}.csv
    cd ..
done
