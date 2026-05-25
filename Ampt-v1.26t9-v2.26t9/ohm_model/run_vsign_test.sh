#!/bin/bash
# v_scale=0 multi-seed test: 3 seeds × 500 events
# Also run v_scale=1.00 as control with same seeds
EVENTS=500
MU_VAL="1.602d0"    # sigma=6mb
SEEDS=("12345" "54321" "99887")
VSCALES=("0.00" "1.00")
BASEDIR="$(pwd)"

rm -rf vsign_test
mkdir -p vsign_test

for VS in "${VSCALES[@]}"; do
for SEED in "${SEEDS[@]}"; do
    TAG="v${VS}_s${SEED}"
    echo "=== Running v_scale=${VS} seed=${SEED} ==="
    RUNDIR="vsign_test/${TAG}"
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

    echo ${SEED} > "${RUNDIR}/nseed_runtime"
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    echo "  Exit=$?, Events=$(grep -c 'satisfied' stdout.log)"
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${TAG}.csv"
    cd "${BASEDIR}"
done
done

echo "=== All runs done ==="
