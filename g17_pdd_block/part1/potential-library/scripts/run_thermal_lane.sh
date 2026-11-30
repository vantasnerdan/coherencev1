#!/usr/bin/env bash
# Usage: bash run_thermal_lane.sh PYTHON PAW INPUT OUTPUT CORES EXIT_LOG MESH:FRAME_ID...
set -euo pipefail
python=$1 paw=$2 input=$3 output=$4 cores=$5 receipts=$6
shift 6
source_dir=$(cd "$(dirname "$0")" && pwd -P)
IFS=, read -ra ranks <<< "$cores"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export GPAW_MPI_BACKEND=cgpaw PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
export PYTHONPATH="$source_dir${PYTHONPATH:+:$PYTHONPATH}"
for item in "$@"; do
    mesh=${item%%:*} id=${item#*:}
    read -r rel hash < <(jq -er --arg id "$id" '.frames[] | select(.id == $id) | [.file, .sha256] | @tsv' "$input/index.json")
    case "$rel" in /*|*..*) exit 64 ;; esac
    limit=65m
    if [[ $mesh == 5 ]]; then limit=90m; fi
    argv=(/usr/bin/timeout -k 30s "$limit" /usr/bin/time -f 'wall=%e sec peakrss=%M KiB' /usr/bin/taskset -c "$cores"
          mpiexec --bind-to none -n "${#ranks[@]}" "$python" -u -m gpaw python -- "$source_dir/thermal_native.py" gpaw
          --mesh "$mesh" --cores "$cores" --paw "$paw" --frame "$input/$rel" --frame-id "$id"
          --frame-sha256 "$hash" --output "$output/k$mesh/$id")
    log="$receipts/k$mesh-$id.log"
    (set -o noclobber; : > "$log")
    printf '%q ' "${argv[@]}" >> "$log"; printf '\n' >> "$log"
    set +e
    "${argv[@]}" 2>&1 | tee -a "$log"
    rc=${PIPESTATUS[0]}
    set -e
    printf 'G17_POINT_EXIT %s k%s rc=%s\n' "$id" "$mesh" "$rc" | tee -a "$log"
    (( rc == 0 )) || exit "$rc"
done
