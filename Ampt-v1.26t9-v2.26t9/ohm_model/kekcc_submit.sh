#!/bin/bash
# OHM Model Pilot Submission Script for KEKCC
# Submits 50 jobs × 10 events = 500 events pilot run

mkdir -p logs output

echo "Submitting OHM pilot array..."
bsub -q s -J "ohm_pilot[1-50]%15" -o logs/out_%I.log -e logs/err_%I.log ./kekcc_run.sh 10

echo "Submission complete. Monitor with 'bjobs'."
