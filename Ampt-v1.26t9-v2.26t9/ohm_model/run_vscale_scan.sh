#!/bin/bash
# v_scale scan using the ORIGINAL (stable) OHM binary
# Force kicks are disabled; this tunes collision-time vector potential only
EVENTS=500
MU_VAL="1.602d0"    # sigma=6mb
VSCALES=("0.00" "0.25" "0.50" "0.75" "1.00")
BASEDIR="$(pwd)"

rm -rf vscale_scan
mkdir -p vscale_scan

for VS in "${VSCALES[@]}"; do
    echo "=== Running v_scale = $VS ==="
    RUNDIR="vscale_scan/run_${VS}"
    mkdir -p "${RUNDIR}/ana"

    ln -sf "${BASEDIR}/ampt" "${RUNDIR}/ampt"
    cp "${BASEDIR}/model_data.csv" "${RUNDIR}/"
    cp "${BASEDIR}/extract_pheno_v2.py" "${RUNDIR}/"
    cp "${BASEDIR}/input.ampt" "${RUNDIR}/"

    sed -i "9s/.*/${EVENTS}    ! NEVNT/" "${RUNDIR}/input.ampt"
    sed -i "23s/.*/${MU_VAL}\t\t! parton screening mass/" "${RUNDIR}/input.ampt"

    cat > "${RUNDIR}/input.density" <<DENSITY
1.0
2
1.0
${VS}
DENSITY

    echo 12345 > "${RUNDIR}/nseed_runtime"
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    echo "  Exit=$?, Events=$(grep -c 'satisfied' stdout.log)"
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${VS}.csv"
    cd "${BASEDIR}"
done

echo "=== All scans done ==="
