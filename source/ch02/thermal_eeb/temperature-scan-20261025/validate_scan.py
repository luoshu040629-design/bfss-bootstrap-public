"""Final cross-check of parameter provenance, nesting, MC comparison, and coverage."""
from pathlib import Path
from decimal import Decimal
import csv,json,time
HERE=Path(__file__).resolve().parent
r=json.loads((HERE/'results.json').read_text());assert r['passed_directions']==r['expected_directions']==72
assert len(r['rows'])==12 and all(row['passed_directions']==6 for row in r['rows'])
metrics=['equality_max','stationarity_max','absolute_gap','complementarity','kkt_identity','export_rounding_budget']
maxima={k:Decimal(0) for k in metrics}
for source in r['sources']:
    a=json.loads(Path(source['audit_file']).read_text());assert a['passed']
    for k in metrics:maxima[k]=max(maxima[k],abs(Decimal(a[k])))
assert all(v<=Decimal('1e-7') for v in maxima.values())
groups={}
for row in r['rows']:groups.setdefault(row['temperature'],{})[row['channels']]=row
mc={float(row['temperature']):row for row in csv.DictReader((HERE/'monte-carlo-comparison.csv').open())}
nesting=[];comparison=[]
for t,pair in groups.items():
    for obj in ['bosonic','fermion','energy']:
        lo51,hi51=[Decimal(pair[51][obj+'-'+d]) for d in ['lower','upper']]
        lo139,hi139=[Decimal(pair[139][obj+'-'+d]) for d in ['lower','upper']]
        assert lo51<=hi51 and lo139<=hi139
        nesting.append(dict(temperature=t,objective=obj,nested=lo139>=lo51 and hi139<=hi51,
                            width_reduction_fraction=float(1-(hi139-lo139)/(hi51-lo51))))
        value=Decimal(mc[float(t)][obj])
        comparison.append(dict(temperature=t,objective=obj,mc_central_inside_139=lo139<=value<=hi139))
out=dict(updated=time.strftime('%Y-%m-%d %H:%M:%S'),all_72_source_audits_passed=True,
         worst_metrics={k:str(v) for k,v in maxima.items()},nesting=nesting,mc_comparison=comparison,
         all_139_intervals_inside_51=all(x['nested'] for x in nesting),
         all_mc_central_values_inside_139=all(x['mc_central_inside_139'] for x in comparison))
(HERE/'validation.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:v for k,v in out.items() if k not in ['nesting','mc_comparison']}))
