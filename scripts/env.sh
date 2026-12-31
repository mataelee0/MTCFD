set +e
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P) || exit 1
load_project() { source "$root/src/OpenFOAM-10/etc/bashrc"; }
load_project
set -eo pipefail
test "$WM_PROJECT_DIR" = "$root/src/OpenFOAM-10"
export FOAM_USER_APPBIN="$root/bin" FOAM_USER_LIBBIN="$root/lib"
export PATH="$root/bin:$FOAM_APPBIN:$WM_PROJECT_DIR/wmake:$PATH"
export LD_LIBRARY_PATH="$root/lib:$FOAM_LIBBIN/$FOAM_MPI:$FOAM_LIBBIN:$FOAM_LIBBIN/dummy"
