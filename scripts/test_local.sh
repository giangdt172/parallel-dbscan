#!/usr/bin/env bash
set -euo pipefail

EPS="${1:-0.5}"
MIN_PTS="${2:-5}"
NPROCS="${3:-3}"

mkdir -p output /tmp/parallel-dbscan-test

echo "[test] generating data"
python3 data/generate_data.py

echo "[test] building"
make

echo "[test] running single-rank baseline"
mpirun -np 1 ./parallel_dbscan data/dataset.csv "$EPS" "$MIN_PTS"
cp output/output.csv /tmp/parallel-dbscan-test/output_np1.csv

echo "[test] running local ${NPROCS}-rank MPI job"
mpirun -np "$NPROCS" --hostfile hostfile ./parallel_dbscan data/dataset.csv "$EPS" "$MIN_PTS"
cp output/output.csv /tmp/parallel-dbscan-test/output_np${NPROCS}.csv

echo "[test] comparing baseline and local parallel result"
python3 scripts/compare_clusters.py \
  /tmp/parallel-dbscan-test/output_np1.csv \
  /tmp/parallel-dbscan-test/output_np${NPROCS}.csv

echo "[test] rendering plot with headless Matplotlib backend"
MPLBACKEND=Agg MPLCONFIGDIR=/tmp/parallel-dbscan-test/mpl \
  python3 visualize/plot_clusters.py output/output.csv

echo "[test] local test passed"
