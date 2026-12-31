source scripts/env.sh
export WM_NCOMPPROCS=${1:-6}
unset MAKEFLAGS MFLAGS
tree=${2:-src}
if [[ $tree == reference ]]; then
    export FOAM_USER_APPBIN="$root/reference/bin" FOAM_USER_LIBBIN="$root/reference/lib"
    export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN:$LD_LIBRARY_PATH"
fi
mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"
models="$tree/transportModels"
if [[ $tree == reference ]]; then models="$tree/solver"; fi
wmake libso "$tree/laser"
wmake libso "$models/temperatureDependentViscosity"
wmake libso "$models/incompressibleInterPhaseTransportModel"
wmake "$tree/solver"
