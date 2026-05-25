#!/bin/bash
# m_scale 1D scan: 3 seeds × 500 events
EVENTS=500
MU_VAL="1.602d0"    # sigma=6mb
SEEDS=("12345" "54321" "99887")
MSCALES=("1.00" "0.75" "0.50" "0.25" "0.10" "0.05" "0.00")
VSCALE="0.00"
BASEDIR="$(pwd)"

rm -rf mscale_scan
mkdir -p mscale_scan

for MS in "${MSCALES[@]}"; do
for SEED in "${SEEDS[@]}"; do
    TAG="m${MS}_s${SEED}"
    echo "=== Running m_scale=${MS} seed=${SEED} ==="
    RUNDIR="mscale_scan/${TAG}"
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
${VSCALE}
${MS}
DENSITY

    echo ${SEED} > "${RUNDIR}/nseed_runtime"
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    echo "  Exit=$?, Events=$(grep -c 'satisfied' stdout.log)"
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${TAG}.csv"
    cd "${BASEDIR}"
done
done

echo "=== All runs done ==="
