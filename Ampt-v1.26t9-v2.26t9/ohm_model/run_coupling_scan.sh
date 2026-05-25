#!/bin/bash
# OHM Coupling Scan: Fine-grained α_V scan
# Maps Δv₁(α_V) to locate zero-crossing and test linearity
#
# Points: 0.0, 0.25, 0.5, 0.65, 0.75, 1.0, 1.25, 1.5
# (0.0, 0.5, 1.0 already exist but we rerun for consistency)

WORKDIR=$(dirname "$0")
cd "$WORKDIR"

SCALES="0.0 0.25 0.5 0.65 0.75 1.0 1.25 1.5"

run_scale() {
    local vscale=$1
    local tag=$(echo $vscale | tr '.' 'p')
    local outdir="ana/scan_v${tag}"
    
    echo "================================================"
    echo "  Coupling scan: α_V = $vscale"
    echo "  Started at $(date)"
    echo "================================================"
    
    mkdir -p "$outdir"
    
    # Set v_scale in input.density
    cat > input.density << EOF
1.0
2
1.0
$vscale
EOF
    
    # Clear previous output
    rm -f ana/ohm_time_evolution.dat ana/ohm_density_slices.dat
    
    # Generate unique seed and run
    nrandom=$(date '+%d%H%M%S')
    echo $nrandom > nseed_runtime
    
    ./ampt < nseed_runtime > "${outdir}/nohup.out" 2>&1
    
    # Archive
    cp ana/ohm_time_evolution.dat "${outdir}/"
    cp input.density "${outdir}/"
    
    local nlines=$(wc -l < "${outdir}/ohm_time_evolution.dat")
    echo "  Done: ${nlines} timesteps → ${outdir}/"
    echo ""
}

# Ensure 50 events
sed -i 's/^[0-9]* /50 /' input.ampt

for s in $SCALES; do
    run_scale "$s"
done

# Restore default
cat > input.density << EOF
1.0
2
1.0
1.0
EOF

echo "================================================"
echo "  COUPLING SCAN COMPLETE: $SCALES"
echo "================================================"
