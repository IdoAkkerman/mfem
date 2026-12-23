# Common settings of the shakib run scripts. Source from a run script.
# BUILD: build directory (default: the worktree's build dir); OUT: run dir.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=${BUILD:-$HERE/../../../repro-shakib-build}
EXE=${EXE:-$BUILD/shakib/shakib}
NP=${NP:-4}
OUT=${OUT:-$BUILD/runs}
RES=${RES:-$HERE/../results}
mkdir -p "$OUT" "$RES"
cd "$OUT"
run() { mpirun -np $NP "$EXE" -vs -1 -pe 1000 "$@"; }
