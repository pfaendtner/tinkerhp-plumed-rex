#!/bin/bash
# Engine tests of the PLUMED-REX patch on the "watersmall" example that ships with Tinker-HP
# (216 AMOEBA waters, 18.643 A cubic box, examples/watersmall.{xyz,key}, params/water.prm).
# The collective variable is the distance d between two tagged water oxygens (atoms 1 and 13, 0.365 nm apart in the
# example structure); every replica holds d with a harmonic PLUMED restraint at its own centre.
#
# Usage:  engine_tests.sh <stage> [<stage> ...]        stages: common prep e0 e1 e1m e3 e2 e4rex (e4rex2) e4ctl e4gr ubug
# Environment (all required unless a default is given):
#   REX_BIN   directory with the patched  dynamic_plm.fpa and testgrad_plm.fpa
#   REF_BIN   directory with the unpatched dynamic_plm.fpa (stage e0 only)
#   THP_GPU   Tinker-HP v1.3/GPU directory holding examples/ and params/ (stage common only)
#   WORK      directory for all test output (created)
#   LAUNCH    MPI launcher that takes "-n <ntasks>", default "srun --mpi=pmix"
#   OUTFLAG   launcher option that splits stdout per MPI task, default "--output=out_%t.log"
# Each stage writes its files to $WORK/<stage>/ and is analysed by analysis/*.py (see PROVENANCE.md).
set -u
: "${REX_BIN:?}" "${WORK:?}"
LAUNCH=${LAUNCH:-"srun --mpi=pmix"}; OUTFLAG=${OUTFLAG:-"--output=out_%t.log"}
DYN=$REX_BIN/dynamic_plm.fpa; TG=$REX_BIN/testgrad_plm.fpa
NREP=8
CENTRES="0.26,0.30,0.34,0.38,0.42,0.46,0.50,0.54"      # nm
KAPPA=2000                                              # kJ/mol/nm^2
C=$WORK/common
mkdir -p "$WORK"

key() {   # key <file> [extra keyword lines ...]: the shipped watersmall.key with an absolute parameter path
  local f=$1; shift
  sed -e "s#^parameters .*#parameters               $C/water#" "$C/watersmall.key" > "$f"
  for l in "$@"; do echo "$l" >> "$f"; done
}
plumed() {   # plumed <file> <print stride> [extra PLUMED lines ...]
  local f=$1 s=$2; shift 2
  { echo "d: DISTANCE ATOMS=1,13"
    echo "r: RESTRAINT ARG=d AT=@replicas:$CENTRES KAPPA=$KAPPA"
    for l in "$@"; do echo "$l"; done
    echo "PRINT ARG=d,r.bias STRIDE=$s FILE=COLVAR FMT=%20.14f"; } > "$f"
}
seed_dyn() { for i in $(seq 0 $((NREP-1))); do cp "$WORK/prep/w_reps00$i.dyn" "w_reps00$i.dyn"; done; }
run() {   # run <ntasks> <dynamic args ...>
  local n=$1; shift
  $LAUNCH -n "$n" $OUTFLAG "$DYN" "$@"; echo "exit $? : $*"
}

e4seg2() {  # second 250 ps of the exchange run, restarted from the first. The replicas share one PLUMED log; if it is
            # left in place all replicas try to back it up at the same moment and PLUMED aborts, so it is renamed first.
  cd "$WORK/e4/rex" || exit 1
  [ -f plumed.log ] && mv plumed.log plumed_seg1.log
  sed -i 's/^PLUMED-REX-SEED .*/PLUMED-REX-SEED 2/' w.key
  run $NREP w.xyz 125000 2.0 10.0 2 298.0
  for i in $(seq 0 $((NREP-1))); do mv COLVAR.$i COLVAR_seg2.$i; done
}

for stage in "$@"; do
echo "===== stage $stage  $(date)"
case $stage in
common)   # the three upstream files used by every stage; nothing else is taken from the Tinker-HP tree
  : "${THP_GPU:?}"; mkdir -p "$C"
  cp "$THP_GPU/examples/watersmall.xyz" "$THP_GPU/examples/watersmall.key" "$C/"; cp "$THP_GPU/params/water.prm" "$C/"
  sha256sum "$C"/*
  ;;
prep)     # 8 replicas, no exchange, 50 ps NVT at 298 K: one equilibrated restart file per window
  mkdir -p "$WORK/prep" && cd "$WORK/prep" || exit 1
  cp "$C/watersmall.xyz" w.xyz; key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL"; plumed plumed.dat 50
  run $NREP w.xyz 25000 2.0 10.0 2 298.0
  ;;
e0)       # the patch is inert when PLUMED-REX is absent: patched and unpatched binaries from the same start
  : "${REF_BIN:?}"; mkdir -p "$WORK/e0" && cd "$WORK/e0" || exit 1
  for v in ref1 ref2 new; do
    mkdir -p $v && cd $v; cp "$C/watersmall.xyz" w.xyz; key w.key "PLUMED plumed.dat plumed.log"
    { echo "d: DISTANCE ATOMS=1,13"; echo "r: RESTRAINT ARG=d AT=0.34 KAPPA=$KAPPA"; echo "PRINT ARG=d,r.bias STRIDE=1 FILE=COLVAR FMT=%20.14f"; } > plumed.dat
    B=$REF_BIN/dynamic_plm.fpa; [ $v = new ] && B=$DYN
    $LAUNCH -n 1 --output=out.log "$B" w.xyz 500 2.0 0.1 2 298.0; echo "exit $? $v"; cd ..
  done
  ;;
e1)       # bookkeeping: 20 ps, exchange every 50 steps, COLVAR every step, dump the state after the first 6 swaps
  mkdir -p "$WORK/e1" && cd "$WORK/e1" || exit 1
  cp "$C/watersmall.xyz" w.xyz; seed_dyn
  key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL" "PLUMED-REX 50" "PLUMED-REX-SEED 20261201" "PLUMED-REX-DEBUG 6"
  plumed plumed.dat 1
  run $NREP w.xyz 10000 2.0 10.0 2 298.0
  ;;
e1m)      # same with a time-dependent bias added (well-tempered metadynamics on a second O-O distance)
  mkdir -p "$WORK/e1m" && cd "$WORK/e1m" || exit 1
  cp "$C/watersmall.xyz" w.xyz; seed_dyn
  key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL" "PLUMED-REX 50" "PLUMED-REX-SEED 20261202"
  { echo "d: DISTANCE ATOMS=1,13"; echo "d2: DISTANCE ATOMS=1,25"
    echo "r: RESTRAINT ARG=d AT=@replicas:$CENTRES KAPPA=$KAPPA"
    echo "m: METAD ARG=d2 SIGMA=0.02 HEIGHT=0.5 PACE=25 BIASFACTOR=5 TEMP=298 FILE=HILLS"
    echo "PRINT ARG=d,d2,r.bias,m.bias STRIDE=1 FILE=COLVAR FMT=%20.14f"; } > plumed.dat
  run $NREP w.xyz 5000 2.0 10.0 2 298.0
  ;;
e2)       # forces after a swap: analytic gradient (testgrad) of every dumped post-swap structure (e1, and the
          # fault-1 negative control of e3; run after e1 and e3)
  mkdir -p "$WORK/e2" && cd "$WORK/e2" || exit 1
  key w.key
  for f in "$WORK"/e1/w_reps00?_rexdump00?.txt "$WORK"/e3/fault1/w_reps00?_rexdump00?.txt; do
    b=$(basename "$(dirname "$f")")_$(basename "$f" .txt)
    ${PYTHON:-python3} "$(dirname "$0")/wrap_dump.py" "$f" "$C/watersmall.xyz" $b.xyz wrap; cp w.key $b.key
    $LAUNCH -n 1 --output=$b.testgrad.log "$TG" $b.xyz Y N N; echo "exit $? testgrad $b"
  done
  ;;
e3)       # energy conservation at 1 fs: exchange every 20 steps, a no-exchange control, and two deliberately wrong
          # negative controls (PLUMED-REX-FAULT 1: stale bias force; 2: stale neighbour lists). Tinker-HP stops a
          # constant-energy run when the total energy of a replica jumps, which a swap legitimately causes, so the
          # runs use the thermostat with a coupling time of 1e9 ps: the dynamics is constant-energy to 1 part in 1e12.
  for v in rex ctl fault1 fault2; do
    mkdir -p "$WORK/e3/$v" && cd "$WORK/e3/$v" || exit 1
    cp "$C/watersmall.xyz" w.xyz; seed_dyn
    x=("tau-temperature 1.0e9"); [ $v != ctl ] && x+=("PLUMED-REX 20" "PLUMED-REX-SEED 20261203")
    [ $v = fault1 ] && x+=("PLUMED-REX-FAULT 1" "PLUMED-REX-DEBUG 3"); [ $v = fault2 ] && x+=("PLUMED-REX-FAULT 2")
    key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL" ${x[@]+"${x[@]}"}
    sed -i 's/^printout .*/printout                 20/' w.key
    plumed plumed.dat 1
    run $NREP w.xyz 20000 1.0 10.0 2 298.0
  done
  ;;
e4rex)    # sampling: 2 x 250 ps with exchange every 100 steps (second segment restarts from the first)
  mkdir -p "$WORK/e4/rex" && cd "$WORK/e4/rex" || exit 1
  cp "$C/watersmall.xyz" w.xyz; seed_dyn; plumed plumed.dat 10
  key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL" "PLUMED-REX 100" "PLUMED-REX-SEED 1"
  run $NREP w.xyz 125000 2.0 10.0 2 298.0
  for i in $(seq 0 $((NREP-1))); do mv COLVAR.$i COLVAR_seg1.$i; done
  e4seg2
  ;;
e4rex2)   # the second segment on its own (after a first segment)
  e4seg2
  ;;
e4ctl)    # the same 500 ps without exchange
  mkdir -p "$WORK/e4/ctl" && cd "$WORK/e4/ctl" || exit 1
  cp "$C/watersmall.xyz" w.xyz; seed_dyn; plumed plumed.dat 10
  key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log" "PLUMED-WRAPMOL"
  run $NREP w.xyz 250000 2.0 10.0 2 298.0
  ;;
ubug)     # upstream behaviour without PLUMED-WRAPMOL: 8 replicas, no exchange, nothing wrapped while PLUMED is active
          # (expected to fail once a water is more than one box length outside the box; documents why the keyword exists)
  mkdir -p "$WORK/ubug" && cd "$WORK/ubug" || exit 1
  cp "$C/watersmall.xyz" w.xyz; key w.key "REPLICAS $NREP" "PLUMED plumed.dat plumed.log"; plumed plumed.dat 50
  run $NREP w.xyz 100000 2.0 10.0 2 298.0
  ;;
e4gr)     # unbiased 1 ns of the same box for the O-O radial distribution function (frames every 0.5 ps)
  mkdir -p "$WORK/e4/gr" && cd "$WORK/e4/gr" || exit 1
  cp "$C/watersmall.xyz" w.xyz; key w.key
  $LAUNCH -n 1 --output=out.log "$DYN" w.xyz 500000 2.0 0.5 2 298.0; echo "exit $? gr"
  ;;
*) echo "unknown stage $stage"; exit 1;;
esac
done
