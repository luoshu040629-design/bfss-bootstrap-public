"""Read the exported decimal source as exact rationals at fixed parameters."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import json

ROOT=Path(__file__).parent
@lru_cache(maxsize=50000)
def rational(s):
    return Q(str(s).replace('D','e').replace('d','e'))

def chunk(data,name,temperature='1/2',radius='3707/9000'):
    obj=json.loads((Path(data)/name).read_text());rows=[{} for _ in range(obj['rows'])]
    beta=1/Q(temperature);rad=Q(radius)
    for kind in ('matrix','constant'):
        for term in obj[kind]:
            fac=beta**term['beta_power']*rad**term['radius_power']
            for pos,v in zip(term['positions'],term['values']):
                i=pos[0]-1;j=pos[1]-1 if kind=='matrix' else -1
                rows[i][j]=rows[i].get(j,Q(0))+rational(v)*fac
    return [{j:v for j,v in row.items() if v} for row in rows]

def encode(row):return {str(j):str(v) for j,v in row.items() if v}
def decode(row):return {int(j):rational(v) for j,v in row.items()}
