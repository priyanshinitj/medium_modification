#!/bin/bash
# OHM Control Run Suite
# Runs three configurations sequentially:
#   1. Signal (v_scale=1.0) — full vector coupling
#   2. Control (v_scale=0.0) — U_V = 0
#   3. Scaling (v_scale=0.5) — 50% coupling
#
# Each run uses 50 events at 7.7 GeV Au+Au

WORKDIR=$(dirname "$0")
cd "$WORKDIR"

run_config() {
    local label=$1
    local vscale=$2
    
    echo "================================================"
    echo "  OHM Control Run: $label (v_scale=$vscale)"
    echo "  Started at $(date)"
    echo "================================================"
    
    # Set v_scale in input.density (line 4)
    cat > input.density << EOF
1.0
2
1.0
$vscale
EOF
    
    # Create output directory
    outdir="ana/control_${label}"
    mkdir -p "$outdir"
    
    # Clear previous OHM output
    rm -f ana/ohm_time_evolution.dat ana/ohm_density_slices.dat
    
    # Generate seed and run
    nrandom=$(date '+%d%H%M%S')
    echo $nrandom > nseed_runtime
    
    echo "Running AMPT..."
    ./ampt < nseed_runtime > "${outdir}/nohup.out" 2>&1
    
    # Archive results
    cp ana/ohm_time_evolution.dat "${outdir}/"
    cp ana/ohm_density_slices.dat "${outdir}/" 2>/dev/null
    cp input.density "${outdir}/"
    cp input.ampt "${outdir}/"
    
    echo "  Completed at $(date)"
    echo "  Output: ${outdir}/ohm_time_evolution.dat"
    wc -l "${outdir}/ohm_time_evolution.dat"
    echo ""
}

# Ensure 50 events
sed -i 's/^[0-9]* /50 /' input.ampt

# Run all three configurations
run_config "signal"  "1.0"
run_config "uv_zero" "0.0"
run_config "half"    "0.5"

# Restore signal config
cat > input.density << EOF
1.0
2
1.0
1.0
EOF

echo "================================================"
echo "  ALL CONTROL RUNS COMPLETE"
echo "================================================"
