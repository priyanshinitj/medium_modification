#!/bin/bash
# Parallel 2D scan: m_scale and v_scale
EVENTS=500
MU_VAL="1.602d0"
SEEDS=("12345" "54321" "99887")
MSCALES=("0.00" "0.15" "0.25" "0.35")
VSCALES=("0.00" "0.50" "1.00" "2.00")
BASEDIR="$(pwd)"

rm -rf scan_2d
mkdir -p scan_2d

# Generate list of jobs
for MS in "${MSCALES[@]}"; do
for VS in "${VSCALES[@]}"; do
for SEED in "${SEEDS[@]}"; do
    echo "${MS} ${VS} ${SEED}"
done
done
done > jobs_2d.txt

run_job() {
    MS=$1
    VS=$2
    SEED=$3
    TAG="m${MS}_v${VS}_s${SEED}"
    RUNDIR="scan_2d/${TAG}"
    mkdir -p "${RUNDIR}/ana"

    ln -sf "${BASEDIR}/ampt" "${RUNDIR}/ampt"
    cp "${BASEDIR}/model_data.csv" "${RUNDIR}/"
    cp "${BASEDIR}/extract_pheno_v2.py" "${RUNDIR}/"
    cp "${BASEDIR}/input.ampt" "${RUNDIR}/"

    sed -i "9s/.*/500    ! NEVNT/" "${RUNDIR}/input.ampt"
    sed -i "23s/.*/1.602d0\t\t! parton screening mass/" "${RUNDIR}/input.ampt"

    cat > "${RUNDIR}/input.density" <<DENSITY
1.0
2
1.0
${VS}
${MS}
DENSITY

    echo ${SEED} > "${RUNDIR}/nseed_runtime"
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${TAG}.csv" > extract.log 2>&1
    echo "  [DONE] m_scale=${MS} v_scale=${VS} seed=${SEED}"
}

export -f run_job
export BASEDIR

cat jobs_2d.txt | xargs -n 3 -P 12 bash -c 'run_job "$1" "$2" "$3"' _

echo "=== All parallel runs done ==="
