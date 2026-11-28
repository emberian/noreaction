#!/usr/bin/env bash
# Run from a source checkout. REMOTE_DIR is a dedicated, writable build directory.
# Every build and Cauchy evolution runs on the supplied host, inside the capped scope.
set -euo pipefail
: "${REMOTE_HOST:?set REMOTE_HOST}" "${REMOTE_DIR:?set REMOTE_DIR}" "${REMOTE_PYTHON:?set REMOTE_PYTHON}"
# The remote command is executed by the login shell. Restrict the interpolated
# values to simple path arguments and pass the numerical parameters positionally.
[[ $REMOTE_DIR =~ ^/[a-zA-Z0-9_./-]+$ && $REMOTE_PYTHON =~ ^/[a-zA-Z0-9_./-]+$ ]]
[[ $REMOTE_HOST != -* && $REMOTE_HOST =~ ^[a-zA-Z0-9_.@-]+$ ]]
src=$(cd "$(dirname "$0")/.." && pwd)
ssh "$REMOTE_HOST" "mkdir -p '$REMOTE_DIR/warp_nr'"
rsync -a "$src/dynamical_warp.py" "$REMOTE_HOST:$REMOTE_DIR/"
rsync -a "$src"/warp_nr/{codegen.py,release.py,initial.py,evolve.py,worldtube.py,check_wave.py,radiation.py,cartoon.c} "$REMOTE_HOST:$REMOTE_DIR/warp_nr/"
ssh "$REMOTE_HOST" "cd '$REMOTE_DIR' && bash -s -- '$REMOTE_PYTHON'" <<'REMOTE'
set -euo pipefail
python=$1
run() {
    SWARM_MEM_MAX=24G "$HOME/.local/bin/swarm-build" env OPENBLAS_NUM_THREADS=1 \
        OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE "$python" dynamical_warp.py "$@"
}
run build
run verify
for setup in positive screened pulse; do
    for nr in 128 160 200; do
        run run --case "$setup" --nr "$nr" --length 32 --end 14.5 --radii 6 8 10 \
            --output "runs/$setup-$nr-shock.csv"
    done
done
run run --case positive --nr 160 --length 32 --end 14.5 --radii 6 8 10 \
    --gauge log --output runs/positive-160-log.csv
run run --case positive --nr 240 --length 48 --end 20.5 --radii 6 8 10 12 14 16 \
    --output runs/positive-240-wide.csv
SWARM_MEM_MAX=24G "$HOME/.local/bin/swarm-build" env OPENBLAS_NUM_THREADS=1 \
    "$python" warp_nr/radiation.py collect runs series.csv.gz
REMOTE
result_dir=${RESULT_DIR:-warp-results}
mkdir -p "$result_dir"
rsync -a "$REMOTE_HOST:$REMOTE_DIR/series.csv.gz" "$result_dir/"
python3 "$src/warp_nr/radiation.py" tables "$result_dir/series.csv.gz" "$result_dir"
python3 "$src/warp_nr/radiation.py" figure "$result_dir/series.csv.gz" "$result_dir"
