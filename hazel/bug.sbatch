#!/bin/bash
#SBATCH --account=pfaendtnergroup_gpu --partition=gpu_partners --qos=scavenger_gpu --gres=gpu:l40s:1
#SBATCH --exclude=gpu18,gpu19
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=16G --time=03:00:00 --output=bug_%j.out
# Site wrapper for tests/engine/upstream_bug.sh (needs tests_v1/common from the engine tests). Usage: STAGES="shift run" sbatch bug.sbatch
H=$SLURM_SUBMIT_DIR; C1=$H/..; module purge; module load nvhpc-hpcx-cuda12/26.1
PL=$C1/src/tinker-hp/v1.3/GPU/plumed2/plumed/Portland; export LD_LIBRARY_PATH=$PL/lib:$LD_LIBRARY_PATH PLUMED_KERNEL=$PL/lib/libplumedKernel.so
export STOCK_BIN=$C1/src/tinker-hp/v1.3/GPU/build/gpu-fpa-plumed-make/bin REX_BIN=$H/bin WORK=$H/tests_v1
hostname; date; nvidia-smi -L; sha256sum $STOCK_BIN/dynamic_plm.fpa $STOCK_BIN/testgrad_plm.fpa $STOCK_BIN/analyze_plm.fpa $REX_BIN/dynamic_plm.fpa
bash $H/upstream_bug.sh $STAGES; date
