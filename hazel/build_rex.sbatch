#!/bin/bash
#SBATCH --account=pfaendtnergroup_cpu --partition=compute_partners --qos=short
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=48G --time=02:00:00 --output=build_rex_%j.out
# Build Tinker-HP 1.3 GPU (commit 505c87bd, preset gpu-fpa-plumed-make) with the PLUMED-REX patch.
# The source tree (kept as a tar to save file quota) is unpacked on node-local /tmp, patched and rebuilt there; only the
# binaries come back to bin/. Attempt A relocates the existing build directory (incremental, minutes); attempt B is a
# fresh configure + full build in a new binary directory. Toolchain = the original build (c1_amoeba/thp/build_thp.sbatch).
module purge; module load nvhpc-hpcx-cuda12/26.1 cmake/4.1.1
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader OMPI_MCA_coll_hcoll_enable=0 OMPI_MCA_osc=pt2pt UCX_TLS=self,sm OMPI_MCA_plm=isolated OMPI_MCA_ras=simulator
export NVHPC_CUDA_HOME=/usr/local/apps/nvidia/hpc_sdk/Linux_x86_64/26.1/cuda/12.9; export PATH=$NVHPC_CUDA_HOME/bin:$PATH
H=$SLURM_SUBMIT_DIR; C1=$H/..; T=/tmp/${USER}_rex_$SLURM_JOB_ID
mkdir -p $T $H/bin && cd $T || exit 1
trap 'cd /; rm -rf $T' EXIT
hostname; date; df -h /tmp | tail -1; nvfortran --version | head -2; mpif90 --version | head -2; cmake --version | head -1
sha256sum $H/tinker-hp-1.3-gpu-plumed-rex.patch $H/plumed_rex_core.inc.f90
time tar xf $C1/src/tinker-hp.tar || exit 1
cd $T/tinker-hp
for f in MOD_plumed.f90 plumed.f90 dynamic.f90; do echo "base $f $(git hash-object v1.3/GPU/source/$f 2>/dev/null || sha1sum v1.3/GPU/source/$f)"; done
patch -p1 --dry-run < $H/tinker-hp-1.3-gpu-plumed-rex.patch || { echo "PATCH DOES NOT APPLY"; exit 1; }
patch -p1 < $H/tinker-hp-1.3-gpu-plumed-rex.patch
cp $H/plumed_rex_core.inc.f90 v1.3/GPU/source/
S=$T/tinker-hp/v1.3/GPU; cd $S
BD=build/gpu-fpa-plumed-make
OLD1=$(grep -m1 '^CMAKE_HOME_DIRECTORY' $BD/CMakeCache.txt | cut -d= -f2); echo "old source dir: $OLD1"
ok=1
if [ -n "$OLD1" ] && [ "${MODE:-A}" = A ]; then
  echo "== attempt A: relocate build dir $OLD1 -> $S"
  OLD2=$(echo $OLD1 | sed 's#^/gpfs_common/share03#/share#'); OLD3=$(echo $OLD1 | sed 's#^/share/#/gpfs_common/share03/#')
  for O in $OLD1 $OLD2 $OLD3; do grep -rlI --null "$O" $BD cmake_*.log 2>/dev/null | xargs -0 -r sed -i "s#$O#$S#g"; done
  grep -rlI "polarization_model_comparison" $BD | head -3
  ( timeout 60m srun -n1 --mpi=pmix --cpus-per-task=16 cmake --build --preset gpu-fpa-plumed-make -j 16 > $H/cmake_build_rex_A.log 2>&1 ); ok=$?
  echo "attempt A exit $ok"; grep -i -m 10 "error" $H/cmake_build_rex_A.log; tail -5 $H/cmake_build_rex_A.log
  grep -c "Building Fortran object" $H/cmake_build_rex_A.log
fi
if [ $ok -ne 0 ]; then
  echo "== attempt B: fresh configure and full build"
  BD=build/rex; ARCH="89;90;120"; L=/usr/local/apps/nvidia/hpc_sdk/Linux_x86_64/26.1/compilers/lib
  timeout 30m srun -n1 --mpi=pmix --cpus-per-task=16 cmake --preset gpu-fpa-plumed-make -B $BD -DTINKERHP_GPU_ARCHITECTURES="$ARCH" -DBLAS_LIBRARIES=$L/libblas.so -DLAPACK_LIBRARIES="$L/liblapack.so;$L/libblas.so" -DCMAKE_CUDA_COMPILER=$NVHPC_CUDA_HOME/bin/nvcc > $H/cmake_configure_rex_B.log 2>&1; echo "configure exit $?"; tail -5 $H/cmake_configure_rex_B.log
  cmake --build $BD -j 16 > $H/cmake_build_rex_B.log 2>&1; ok=$?; echo "attempt B exit $ok"; grep -i -m 20 "error" $H/cmake_build_rex_B.log; tail -8 $H/cmake_build_rex_B.log
fi
ls -la $BD/bin 2>/dev/null
if [ $ok -eq 0 ]; then
  for b in dynamic analyze testgrad minimize; do cp -p $BD/bin/${b}_plm.fpa $H/bin/; done
  strings $H/bin/dynamic_plm.fpa | grep -c "PLUMED-REX"; sha256sum $H/bin/*; echo BUILD_OK
fi
date
