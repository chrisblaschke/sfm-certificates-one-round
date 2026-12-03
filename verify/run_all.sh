#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."

mode=${1:---quick}
if [[ $# -gt 1 || ( $mode != --quick && $mode != --full ) ]]; then
    printf 'Usage: bash verify/run_all.sh [--quick|--full]\n' >&2
    exit 2
fi

export CUDA_VISIBLE_DEVICES="" HIP_VISIBLE_DEVICES="" ROCR_VISIBLE_DEVICES=""
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
unset PYTHONOPTIMIZE
SECONDS=0
passed=0
failed=0
python=(uv run --no-project --python 3.12 --with pycddlib==3.0.2 --with networkx==3.7 --with numpy==2.4.4 python)

run() {
    local start=$SECONDS
    printf '\n== %s ==\n' "$*"
    if "${python[@]}" "verify/$1" "${@:2}"; then
        printf 'PASS: %s (%ss)\n' "$*" "$((SECONDS - start))"
        passed=$((passed + 1))
    else
        local code=$?
        printf 'FAIL: %s (exit %s, %ss)\n' "$*" "$code" "$((SECONDS - start))" >&2
        failed=$((failed + 1))
    fi
}

if [[ $mode == --quick ]]; then
    run 61/run_cert.py 1 4 150
    run 61/run_cert.py 5 5 50
    run 61/run7.py 11 base 1
    run 61/run7.py 12 sym 3
else
    run 61/run_cert.py 1 4 27311
    run 61/run_cert.py 2 5 5074
    run 61/run_cert.py 3 6 1114
    run 61/run_cert.py 5 6 1182
    run 61/run7.py 11 base 8
    run 61/run7.py 12 sym 157
    run 61/run7.py 22 basehard 1
fi
for part in poly L unres even odd odd4; do
    run 61/gadgets.py "$part"
done

printf '\nSummary (%s): %s PASS, %s FAIL, %ss\n' "$mode" "$passed" "$failed" "$SECONDS"
(( failed == 0 ))
