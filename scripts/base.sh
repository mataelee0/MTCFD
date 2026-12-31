source scripts/env.sh
unset MAKEFLAGS MFLAGS WM_CONTINUE_ON_ERROR
export WM_NCOMPPROCS=${1:-6}
cd "$WM_PROJECT_DIR"
make -C wmake/src
./src/Allwmake
for item in mesh/generation/blockMesh parallelProcessing/{decomposePar,reconstructPar} preProcessing/setFields; do
 wmake "applications/utilities/$item"
done
