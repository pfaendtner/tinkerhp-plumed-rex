#!/bin/bash
#SBATCH --account=pfaendtnergroup_gpu --partition=gpu_partners --qos=scavenger_gpu --gres=gpu:l40s:1
#SBATCH --exclude=gpu18,gpu19
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=16G --time=00:30:00 --output=wraptest_%j.out
# Does testgrad give the same gradient for a structure and for the same structure with every water wrapped into the box?
H=$SLURM_SUBMIT_DIR; C1=$H/..; module purge; module load nvhpc-hpcx-cuda12/26.1
PL=$C1/src/tinker-hp/v1.3/GPU/plumed2/plumed/Portland; export LD_LIBRARY_PATH=$PL/lib:$LD_LIBRARY_PATH PLUMED_KERNEL=$PL/lib/libplumedKernel.so
W=$H/tests/e2w; mkdir -p $W && cd $W; sed -e "s#^parameters .*#parameters               $H/tests/common/water#" $H/tests/common/watersmall.key > w.key
for b in ${DUMPS}; do
  for m in raw wrap; do
    /usr/bin/python3 $H/wrap_dump.py $H/tests/e1/$b.txt $H/tests/common/watersmall.xyz ${b}_$m.xyz $([ $m = wrap ] && echo wrap)
    cp w.key ${b}_$m.key
    srun --mpi=pmix -n 1 --output=${b}_$m.testgrad.log ${BIN:-$H/bin}/testgrad_plm.fpa ${b}_$m.xyz Y N N; echo "exit $? $b $m"
  done
done
