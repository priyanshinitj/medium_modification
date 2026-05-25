#!/bin/bash
# High-statistics 3-point validation: 10k events × 3 seeds × 3 configs
# (A) iqmc=0  — pure baseline, no CQMF
# (B) iqmc=2, m_scale=0.00, v_scale=0.00 — CQMF infrastructure zeroed
# (C) iqmc=2, m_scale=0.25, v_scale=2.00 — best physics point
EVENTS=10000
MU_VAL="1.602d0"
SEEDS=("12345" "54321" "99887")
BASEDIR="$(pwd)"

rm -rf highstat_validation
mkdir -p highstat_validation

# Build job list
> jobs_highstat.txt
# Config: TAG IQMC VSCALE MSCALE
for cfg in \
    "A_baseline 0 0.00 1.00" \
    "B_iqmc2_zero 2 0.00 0.00" \
    "C_physics 2 2.00 0.25"; do
    read -r TAG IQMC VS MS <<< "$cfg"
    for SEED in "${SEEDS[@]}"; do
        RUNDIR="highstat_validation/${TAG}_s${SEED}"
        mkdir -p "${RUNDIR}/ana"
        ln -sf "${BASEDIR}/ampt" "${RUNDIR}/ampt"
        cp "${BASEDIR}/model_data.csv" "${RUNDIR}/"
        cp "${BASEDIR}/extract_pheno_v2.py" "${RUNDIR}/"
        cp "${BASEDIR}/input.ampt" "${RUNDIR}/"

        # Fix NEVNT on line 9 — use awk to be safe with the number
        awk -v n="${EVENTS}" 'NR==9{$1=n}1' "${RUNDIR}/input.ampt" > "${RUNDIR}/input.ampt.tmp"
        mv "${RUNDIR}/input.ampt.tmp" "${RUNDIR}/input.ampt"

        # Fix screening mass on line 23
        awk 'NR==23{$1="1.602d0"}1' "${RUNDIR}/input.ampt" > "${RUNDIR}/input.ampt.tmp"
        mv "${RUNDIR}/input.ampt.tmp" "${RUNDIR}/input.ampt"

        cat > "${RUNDIR}/input.density" <<DENSITY
1.0
${IQMC}
1.0
${VS}
${MS}
DENSITY
        echo ${SEED} > "${RUNDIR}/nseed_runtime"
        echo "${RUNDIR} ${TAG} ${SEED}" >> jobs_highstat.txt
    done
done

run_one() {
    RUNDIR=$1; TAG=$2; SEED=$3
    cd "${RUNDIR}"
    ./ampt < nseed_runtime > stdout.log 2>&1
    NEVT=$(grep -c 'satisfied' stdout.log)
    python3 extract_pheno_v2.py ana/ampt.dat "pheno_${TAG}_s${SEED}.csv" > extract.log 2>&1
    echo "  [DONE] ${TAG} seed=${SEED} events=${NEVT}"
}
export -f run_one

echo "=== Starting 9 high-stat validation runs (10k events each) ==="
echo "=== $(date) ==="
cat jobs_highstat.txt | xargs -n 3 -P 9 bash -c 'run_one "$1" "$2" "$3"' _
echo "=== All high-stat runs done ==="
echo "=== $(date) ==="
