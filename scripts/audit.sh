#!/usr/bin/env bash
source scripts/env.sh
mkdir -p logs
report=logs/libraries.txt
: > "$report"
for f in "$root/bin/MTCFD" "$FOAM_APPBIN"/{blockMesh,decomposePar,reconstructPar,setFields} "$FOAM_LIBBIN/libscotchDecomp.so" "$FOAM_LIBBIN/$FOAM_MPI/libPstream.so"; do
    echo "$f" >> "$report"
    ldd "$f" >> "$report"
done
python3 - <<'PY'
from pathlib import Path
import re
root=Path.cwd()
data=Path('logs/libraries.txt').read_text()
if "not found" in data: raise SystemExit('Unresolved library, inspect logs/libraries.txt')
libs={p.name for d in ('lib','src/OpenFOAM-10/platforms') for p in Path(d).rglob('*.so')}
for name,path in re.findall(r'(\S+) => (/\S+)',data):
    if (name in libs or 'OpenFOAM' in path) and root not in Path(path).resolve().parents:
        raise SystemExit('External library: '+path)
print('Local library paths verified. See logs/libraries.txt')
PY
"$root/bin/MTCFD" -help > logs/help.txt 2>&1
