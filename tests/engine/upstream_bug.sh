#!/bin/bash
# Reproduction of the Tinker-HP 1.3 GPU + PLUMED wrapping bug with UNMODIFIED binaries, and of the fix.
# System: the bundled "watersmall" example (216 AMOEBA waters, 18.643 A cubic box).
#   shift   static test, no dynamics: energy and analytic gradient of the example structure and of physically identical
#           copies in which one water molecule (atoms 100-102) is translated by +1, +2, -2 box lengths along x.
#           Periodic images are the same configuration, so all four must give the same energy and gradient.
#   run     dynamics, one replica, 2 fs RESPA NVT 298 K, frames every 1 ps:
#             A  stock binary, no PLUMED                      (molecules are wrapped: reference)
#             B  stock binary, PLUMED with one harmonic distance restraint (molecules are not wrapped)
#             C  patched binary, same PLUMED input + PLUMED-WRAPMOL
# Usage: upstream_bug.sh shift|run ...   Environment: STOCK_BIN, REX_BIN (run C only), WORK (holds common/), LAUNCH, PYTHON
set -u
: "${STOCK_BIN:?}" "${WORK:?}"
LAUNCH=${LAUNCH:-"srun --mpi=pmix"}; C=$WORK/common; NSTEP=${NSTEP:-500000}
key() { local f=$1; shift; sed -e "s#^parameters .*#parameters               $C/water#" "$C/watersmall.key" > "$f"; for l in "$@"; do echo "$l" >> "$f"; done; }
for stage in "$@"; do
echo "===== $stage $(date)"
case $stage in
shift)
  mkdir -p "$WORK/bug_shift" && cd "$WORK/bug_shift" || exit 1
  for s in 0 1 2 -2; do
    awk -v s=$s -v L=18.643 'NR==1 {print; next} {x=$3; if ($1>=100 && $1<=102) x=$3+s*L; printf "%6d  %-2s %14.6f %14.6f %14.6f %5d", $1, $2, x, $4, $5, $6; for(k=7;k<=NF;k++) printf " %5d", $k; printf "\n"}' "$C/watersmall.xyz" > w_s$s.xyz
    key w_s$s.key
    $LAUNCH -n 1 --output=w_s$s.analyze.log "$STOCK_BIN/analyze_plm.fpa" w_s$s.xyz E; echo "exit $? analyze shift $s"
    $LAUNCH -n 1 --output=w_s$s.testgrad.log "$STOCK_BIN/testgrad_plm.fpa" w_s$s.xyz Y N N; echo "exit $? testgrad shift $s"
    grep -i "Total Potential Energy" w_s$s.analyze.log
  done
  ;;
run)
  for v in A B C; do
    mkdir -p "$WORK/bug_dyn/$v" && cd "$WORK/bug_dyn/$v" || exit 1
    cp "$C/watersmall.xyz" w.xyz; B=$STOCK_BIN/dynamic_plm.fpa
    printf 'd: DISTANCE ATOMS=1,13\nr: RESTRAINT ARG=d AT=0.34 KAPPA=2000\nPRINT ARG=d,r.bias STRIDE=50 FILE=COLVAR\n' > plumed.dat
    case $v in
      A) key w.key;;
      B) key w.key "PLUMED plumed.dat plumed.log";;
      C) key w.key "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL"; B=${REX_BIN:?}/dynamic_plm.fpa;;
    esac
    sha256sum $B | cut -c1-64
    $LAUNCH -n 1 --output=out.log "$B" w.xyz $NSTEP 2.0 1.0 2 298.0; echo "exit $? run $v"
    grep -c . w.arc | awk '{print "arc lines", $1}'; tail -3 out.log | cut -c1-120
  done
  ;;
esac
done
