#!/bin/bash
# Parallel m_scale 1D scan
EVENTS=500
MU_VAL="1.602d0"
SEEDS=("12345" "54321" "99887")
MSCALES=("1.00" "0.75" "0.50" "0.25" "0.10" "0.05" "0.00")
VSCALE="0.00"
BASEDIR="$(pwd)"

rm -rf mscale_scan
mkdir -p mscale_scan

# Generate list of jobs
for MS in "${MSCALES[@]}"; do
for SEED in "${SEEDS[@]}"; do
    echo "${MS} ${SEED}"
done
done > jobs.txt

run_job() {
    MS=$1
    SEED=$2
    TAG="m${MS}_s${SEED}"
    RUNDIR="mscale_scan/${TAG}"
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
0.00
${MS}
DENSITY

    echo ${SEED} > "${RUNDIR}/nseed_runtime"
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${TAG}.csv" > extract.log 2>&1
    echo "  [DONE] m_scale=${MS} seed=${SEED}"
}

export -f run_job
export BASEDIR

cat jobs.txt | xargs -n 2 -P 12 bash -c 'run_job "$1" "$2"' _

echo "=== All parallel runs done ==="
