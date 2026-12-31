#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
source scripts/env.sh
mode=$1
np=$2
steps=${3:-3}
[[ "$np" =~ ^[1-9][0-9]*$ && "$np" -gt 1 && "$steps" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$mode" in
    test|production) ;;
    *) exit 2 ;;
esac
if [[ -e "$mode" ]]; then mode="$mode-$(date +%Y%m%d-%H%M%S)"; fi
mkdir "$mode"
cp -a case/{0,constant,system} "$mode/"
cd "$mode"
echo "Working directory: $PWD"
trap 'echo "Failure in $PWD. Inspect log.*" >&2' ERR
sed -i -E "s/^numberOfSubdomains[[:space:]]+[^;]+;/numberOfSubdomains $np;/" system/decomposeParDict
if [[ $1 == test ]]; then
    python3 - "$steps" <<'PY'
import sys,re
from decimal import Decimal
from pathlib import Path
p=Path('system/controlDict')
s=p.read_text()
n=int(sys.argv[1])
dt=Decimal(re.search(r'(?m)^deltaT\s+([^;]+);',s)[1])
for k,v in dict(endTime=dt*n,adjustTimeStep='no',writeControl='timeStep',writeInterval=n,writeFormat='binary').items():
    s,c=re.subn('(?m)^'+k+r'\s+[^;]+;',f'{k} {v};',s)
    assert c==1,k
p.write_text(s)
PY
fi
echo "Creating mesh; keeping 0/alpha.metal"
"$FOAM_APPBIN/blockMesh" > log.mesh 2>&1
cells=$(awk '/^internalField.*nonuniform/{getline;print $1;exit}' 0/alpha.metal | tr -d '\r')
[[ "$cells" =~ ^[0-9]+$ ]] && grep -Eq "nCells: *$cells " constant/polyMesh/owner || { echo "Field/mesh mismatch"; exit 1; }
echo "Decomposing $cells cells into $np subdomains"
"$FOAM_APPBIN/decomposePar" > log.decompose 2>&1
for ((i=0;i<np;i++)); do test -s "processor$i/0/alpha.metal"; done
source "$root/scripts/solve.sh"
