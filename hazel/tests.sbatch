#!/bin/bash
#SBATCH --account=pfaendtnergroup_gpu --partition=gpu_partners --qos=scavenger_gpu --gres=gpu:l40s:1
#SBATCH --exclude=gpu18,gpu19
#SBATCH --nodes=1 --ntasks=8 --cpus-per-task=2 --mem=32G --time=04:00:00 --output=tests_%j.out
# Engine tests of the PLUMED-REX build on one L40S (all replicas share the GPU). Usage: STAGES="common prep e0 ..." sbatch tests.sbatch
# Site wrapper around tests/engine/engine_tests.sh: toolchain modules, the bundled PLUMED 2.7.0-dev kernel of the original
# build, and the three upstream input files, which are read from the source tar on node-local /tmp (stage "common").
H=$SLURM_SUBMIT_DIR; C1=$H/..
module purge; module load nvhpc-hpcx-cuda12/26.1
PL=$C1/src/tinker-hp/v1.3/GPU/plumed2/plumed/Portland
export LD_LIBRARY_PATH=$PL/lib:$LD_LIBRARY_PATH PLUMED_KERNEL=$PL/lib/libplumedKernel.so
export REX_BIN=${REX_BIN:-$H/bin} REF_BIN=$C1/src/tinker-hp/v1.3/GPU/build/gpu-fpa-plumed-make/bin WORK=${WORK:-$H/tests} PYTHON=/usr/bin/python3
hostname; date; nvidia-smi -L; sha256sum $REX_BIN/dynamic_plm.fpa $REF_BIN/dynamic_plm.fpa
if [[ " $STAGES " == *" common "* ]]; then
  T=/tmp/${USER}_up_$SLURM_JOB_ID; mkdir -p $T; trap 'rm -rf $T' EXIT
  G=tinker-hp/v1.3/GPU; tar xf $C1/src/tinker-hp.tar -C $T $G/examples/watersmall.xyz $G/examples/watersmall.key $G/params/water.prm
  export THP_GPU=$T/$G
fi
bash $H/engine_tests.sh $STAGES
date
