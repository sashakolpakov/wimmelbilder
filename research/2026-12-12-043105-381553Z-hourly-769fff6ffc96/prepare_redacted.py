"""Project the published holdout onto the two declared donors and public targets."""
import hashlib
import json
from pathlib import Path
import sys


def prepare(path):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='e8889d254a12f478dae2def47cb1cb8558b808162594a7fa3469121e102578e8'
    panels={p['N']:p for p in json.loads(raw)['panels']}
    out=[]
    for N,b,v,d in [(10805027,181278274357139,602,9),(2775475883,46564758397525691,332,111)]:
        targets=[]; seed=None
        for lower in panels[N]['lowers']:
            for u in lower['upper']:
                pair={'lower':lower['lower_primes'],'upper':u['upper_primes'],'v':u['v']}
                if (lower['b'],u['v'])==(b,v):
                    x,=[x for x in u['channels']['crossed']['points']
                        if x['a']>0 and x['b']>0 and x['d']==d]
                    seed={**pair,'a':x['a'],'b':x['b'],'d':d}
                else:
                    targets.append(pair)
        assert seed is not None
        out.append({'N':N,'seed':seed,'targets':targets})
    return out


if __name__=='__main__':
    print(json.dumps(prepare(sys.argv[1]),indent=2))
