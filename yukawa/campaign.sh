#!/usr/bin/env bash
# Sequential physical runs. Execute in the compute directory containing calibration/.
set -eu
scripts=$(cd -- "$(dirname -- "$0")" && pwd)
runs=$PWD
python_bin=${PYTHON_BIN:-python3}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=6 OMP_WAIT_POLICY=PASSIVE
calibration=${YUKAWA_CALIBRATION:-$runs/calibration}
test -f "$calibration/calibrated.ok"
run_case() (
    local name=$1
    shift
    if [[ -n ${YUKAWA_CASE_LOCK:-} ]]; then
        exec 9>"$YUKAWA_CASE_LOCK"
        flock 9
    fi
    if [[ -f "$name/finished" ]]; then return; fi
    if [[ -e "$name" ]]; then
        echo "Inspect incomplete case $name before resuming this campaign." >&2
        return 1
    fi
    mkdir "$name"
    (cd "$name" && "$python_bin" "$scripts/experiment.py" "$@" \
        --calibration "$calibration" >experiment.log 2>&1 && touch finished)
)

run_case crossed-loops junction --junction loops
run_case crossed-lines junction --junction lines
run_case screw-scan screw
run_case edge-scan edge
run_case shear-cold shear --eta .02
run_case prismatic-cold prismatic --eta .02
# The short trajectories resolve early relaxation. Compare matched temperatures
# before changing the imposed biaxial strain or the periodic image spacing.
for ratio in 1.1 3.0 1.5; do
    for kind in shear prismatic; do
        run_case "$kind-g$ratio" "$kind" --ensemble thermal --ratio "$ratio" --eta .02
    done
done
for ratio in 1.1 3.0; do
    run_case "perfect-g$ratio" perfect --ensemble thermal --ratio "$ratio" --eta .02
    for eta in .01 .04; do
        for kind in shear prismatic; do
            run_case "$kind-g$ratio-e$eta" "$kind" --ensemble thermal --ratio "$ratio" --eta "$eta"
        done
    done
    for kind in shear prismatic; do
        run_case "$kind-wide-g$ratio" "$kind" --repeats 40 40 40 --ensemble thermal \
            --radius 10 --ratio "$ratio" --eta .02
    done
done
for ratio in 1.1 1.5 3.0; do
    for kind in screw edge junction; do
        run_case "$kind-g$ratio" "$kind" --ensemble thermal --ratio "$ratio"
    done
done
