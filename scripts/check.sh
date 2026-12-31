#!/usr/bin/env bash
set -eu
[[ $(uname -s) = Linux && $(uname -m) = x86_64 ]] || { echo "Linux x86_64 required"; exit 1; }
[[ $PWD != *[[:space:]]* ]] || { echo "Use a project path without spaces"; exit 1; }
for cmd in make gcc g++ flex bison mpicc mpirun python3; do command -v "$cmd"; done
mpicc --showme:version
if [[ ! -r /usr/include/FlexLexer.h ]]; then
    echo "Missing FlexLexer.h. On Ubuntu, run sudo apt install libfl-dev" >&2
    exit 1
fi
for h in scotch/scotch.h scotch/ptscotch.h zlib.h; do test -r "/usr/include/$h" || { echo "Missing $h"; exit 1; }; done
test -x src/OpenFOAM-10/wmake/wmake
a=src/OpenFOAM-10/src/OpenFOAM/matrices
[[ -f "$a/LduMatrix/LduMatrix/LduMatrix.H" && -f "$a/lduMatrix/lduMatrix/lduMatrix.H" && ! "$a/LduMatrix/LduMatrix/LduMatrix.H" -ef "$a/lduMatrix/lduMatrix/lduMatrix.H" ]] || { echo "Re-extract on a case-sensitive filesystem"; exit 1; }
echo "Build prerequisites OK"
