"""Check one MTCFD.csv for step accounting, including restarts."""
import csv
import math
import sys

def close(a, b):
    assert math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-19), (a, b)

with open(sys.argv[1], newline="") as stream:
    rows = csv.DictReader(stream)
    keys = rows.fieldnames
    assert keys and len(set(keys)) == len(keys)
    names = [k[:-8] for k in keys if k.endswith("_mass_kg")]
    assert "total" in names and len(names)>1
    prev = {}
    count = 0
    for row in rows:
        assert None not in row and None not in row.values()
        r = {k: float(v) for k,v in row.items() if v}
        assert all(map(math.isfinite, r.values()))
        if prev and prev["segment"] != r["segment"]:
            assert prev["segment"]+1 == r["segment"]
            prev = {}
        if prev:
            assert r["step"] == prev["step"]+1
            close(r["time_s"]-prev["time_s"],r["dt_s"])
        for name in names:
            p = name+"_"
            last = prev.get(p+"mass_kg",r[p+"initialMass_kg"])
            close(last-r[p+"mass_kg"],r[p+"massLoss_kg"])
            close(r[p+"initialMass_kg"]-r[p+"mass_kg"],r[p+"massLossCum_kg"])
            close(r[p+"massLoss_kg"]-r[p+"outflow_kg"],r[p+"netLoss_kg"])
            close(r[p+"netLoss_kg"]-r[p+"modelEvap_kg"],r[p+"netMinusModel_kg"])
            close(r[p+"netMinusModel_kg"]+r[p+"correctionGain_kg"],r[p+"transportResidual_kg"])
            for key in ("modelEvap","netLoss"):
                cum = p+key+"Cum_kg"
                close(prev.get(cum,0)+r[p+key+"_kg"],r[cum])
        for region in ["metal","liquid","melted","resolidified"]:
            cols=[k for k in r if k.endswith("_"+region+"_wt_pct")]
            if cols:
                close(sum(r[k] for k in cols),100)
        close(sum(r[n+"_mass_kg"] for n in names if n!="total"),r["total_mass_kg"])
        prev = r
        count += 1
    assert count
    print(count, "rows,", len(keys), "columns verified")
