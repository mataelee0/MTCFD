"""Check a decomposed binary write against the corrected, unrefactored solver."""
from pathlib import Path
from hashlib import sha256
import sys, re, json, csv
from decimal import Decimal

def read_case(base):
    log=(base/'log.solve').read_text()
    assert re.search(r'^End\s*$',log,re.M) and 'FOAM FATAL' not in log
    times=re.findall(r'^Time = (\S+)',log,re.M)
    assert times
    ranks=int(re.search(r'nProcs\s*:\s*(\d+)',log)[1])
    table = base/'postProcessing/MTCFD.csv'
    if table.exists():
        with table.open(newline='') as stream:
            rows = list(csv.DictReader(stream))
        rows = [r for r in rows if r['segment']==rows[-1]['segment']]
        assert len(rows)==len(times)
        # Historic log.solve stored ten significant digits.
        power=[float(format(float(r['absorbedPower_W']), '.10g')) for r in rows]
    else:
        power=[float(x) for x in re.findall(r'Total Q deposited this timestep:\s*(\S+)',log)]
    assert len(power)==len(times) and min(power)>=0
    files={}
    for rank in range(ranks):
        path=base/f'processor{rank}'/times[-1].removesuffix('s')
        names={f.name for f in path.iterdir() if f.is_file()}
        assert {'U','p_rgh','T','alpha.metal'}<=names,(path,names)
        for name in sorted(names):
            raw=(path/name).read_bytes()
            files[f'{rank}/{name}']=sha256(raw).hexdigest()
    return {'ranks':ranks,'times':times,'laser_W':power,'fields_per_rank':len(files)//ranks},files

a,b=map(Path,sys.argv[1:])
stats,u=read_case(a)
other,v=read_case(b)
diff=[k for k in sorted(u.keys()|v.keys()) if u.get(k)!=v.get(k)]
print(json.dumps(dict(test=stats,reference=other,files=len(u),changed=len(diff),examples=diff[:15]),indent=2))
sys.exit(bool(diff or stats!=other))
