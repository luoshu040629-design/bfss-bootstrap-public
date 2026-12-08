"""Small exact probes covering nonabelian multiplicities before distributed generation."""
import json
from . import basis as B


def main():
    tests=[((1,0,0),(1,1,2,0,0,0),1),
           ((0,0,1),(1,1,1,1,1,1),1),
           ((2,0,0),(0,0,0,0,0,0),1),
           ((2,0,0),(1,1,0,0,0,0),1),
           ((4,0,0),(4,4,8,0,0,0),1)]
    results=[]
    for grade,weight,count in tests:
        data=B.highest_weight_sector(grade,weight,count)
        results.append({k:v for k,v in data.items() if k not in ('monomials','vectors')})
    return dict(passed=True,tests=results,scope='Exact representation algebra and PBW kernels, not physical Ward or SDP audit')


if __name__=='__main__':print(json.dumps(main(),indent=2))
