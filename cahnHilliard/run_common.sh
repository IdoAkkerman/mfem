# Shared settings of the run scripts (sourced). Override with environment
# variables: BIN (cahn-hilliard binary), OUT (output root), NPMAX (max ranks),
# WALL (wall-time limit per run in s, 0 = none), EXTRA (extra options).
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN=${BIN:-$HERE/cahn-hilliard}
OUT=${OUT:-$PWD}
NPMAX=${NPMAX:-16}
WALL=${WALL:-7000}
EXTRA=${EXTRA:-}
# run NAME NP options...: one run, log in $OUT/NAME.log, outputs $OUT/NAME_*
run()
{
   local name=$1 np=$2; shift 2
   (( np > NPMAX )) && np=$NPMAX
   mkdir -p "$(dirname "$OUT/$name")"
   echo "== $name: mpirun -np $np $BIN $* -out $OUT/$name -wall $WALL $EXTRA"
   mpirun -np "$np" "$BIN" "$@" -out "$OUT/$name" -wall "$WALL" $EXTRA \
      > "$OUT/$name.log" 2>&1
   tail -5 "$OUT/$name.log"
}
