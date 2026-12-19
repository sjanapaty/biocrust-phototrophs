#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"

TABLES=(
  "I0p001         0.001  0.03  500   100    grid               50  Figs 1D-E, 2A, 3"
  "I0p01          0.01   0.03  500   100    grid               50  Fig 2B"
  "I0p001_m0p02   0.001  0.02  500   100    grid               50  Fig 2C"
  "I0p001_m0p05   0.001  0.05  500   100    grid               50  Fig 2D"
  "I0p001_y50     0.001  0.03  500   50     grid+snapshot      50  Fig 1C (state at 25 yr)"
  "I0p001_edges   0.001  0.03  500   100    map_edge_points    9   Fig 3 (map cells outside the grid)"
  "I0p001_P250    0.001  0.03  250   100    precip_check       3   rainfall check (Methods)"
  "I0p001_P1000   0.001  0.03  1000  100    precip_check       3   rainfall check (Methods)"
)

usage() {
  cat <<'USAGE'
./run_all.sh list                 the tables, their settings and cost
./run_all.sh <table>              run one table on this machine, then merge
./run_all.sh <table> slurm        submit it as a Slurm array job
./run_all.sh <table> merge        merge a finished Slurm run
./run_all.sh <table> test         a few points for one year, to check the setup
USAGE
  exit 1
}
[ $# -ge 1 ] || usage

if [ "$1" = list ]; then
  printf "%-14s %-6s %-5s %-5s %-6s %s\n" table I m0 rain years "points and use"
  for t in "${TABLES[@]}"; do
    read -r name I M0 MM YRS PTS NC USE <<< "$t"
    printf "%-14s %-6s %-5s %-5s %-6s %s; %s\n" "$name" "$I" "$M0" "$MM" "$YRS" "$PTS" "$USE"
  done
  exit 0
fi

NAME=$1; ACTION=${2:-local}
ROW=""
for t in "${TABLES[@]}"; do [ "${t%% *}" = "$NAME" ] && ROW=$t; done
[ -n "$ROW" ] || { echo "unknown table: $NAME (./run_all.sh list)" >&2; exit 1; }
read -r _ I M0 MM YRS PTS NC _ <<< "$ROW"

export GRID_N=50 WET_MAX=300 N_ICS=6 D1=5e-4
export I_FIXED=$I M0=$M0 MM=$MM T_MAX=$((YRS * 365)) TAG="_$NAME"
export OUTDIR="${OUTDIR:-results}" POINTS_CSV="" ONLY_INDICES="" SNAP_YEARS=""
case $PTS in
  grid+snapshot)   SNAP_YEARS=25 ;;
  map_edge_points) POINTS_CSV=map_edge_points.csv ;;
  precip_check)    ONLY_INDICES=precip_check_indices.txt ;;
esac
mkdir -p "$OUTDIR"

case $ACTION in
  local)
    export N_CHUNKS=1
    echo "$NAME: I=$I m0=$M0 rain=$MM mm/yr, $YRS yr, on $(python3 -c 'import os; print(os.cpu_count())') cores"
    [ -f "$OUTDIR/phase_gamma_wet${TAG}_chunk001.npz" ] || python3 run_phase_diagram.py 1
    python3 merge_phase_diagram.py ;;
  test)
    export N_CHUNKS=1 T_MAX=365 OUTDIR="$OUTDIR/test"
    rm -rf "$OUTDIR"; mkdir -p "$OUTDIR"
    if [ -n "$POINTS_CSV" ]; then
      head -4 "$POINTS_CSV" > "$OUTDIR/points.csv"; export POINTS_CSV="$OUTDIR/points.csv"
    else
      printf '120\n1234\n2400\n' > "$OUTDIR/indices.txt"; export ONLY_INDICES="$OUTDIR/indices.txt"
    fi
    [ -n "$SNAP_YEARS" ] && export SNAP_YEARS=0.5
    python3 run_phase_diagram.py 1 && python3 merge_phase_diagram.py
    echo "setup OK (results are for 1 yr only and mean nothing)" ;;
  slurm)
    export N_CHUNKS=$NC
    mkdir -p logs
    sbatch --array=1-"$NC" --job-name="phase_$NAME" --nodes=1 --ntasks=1 \
      --cpus-per-task=16 --mem=32G --time=12:00:00 \
      --output="logs/${NAME}_%A_%a.out" --export=ALL \
      --wrap="python3 run_phase_diagram.py"
    echo "when every task has finished:  ./run_all.sh $NAME merge" ;;
  merge)
    export N_CHUNKS=$NC
    python3 merge_phase_diagram.py ;;
  *) usage ;;
esac
