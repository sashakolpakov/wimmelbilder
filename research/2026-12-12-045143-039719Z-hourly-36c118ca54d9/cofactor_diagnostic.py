"""Retrospective explanation using certificates visible in the locked complements."""
from collections import defaultdict
import itertools
import json
import math
from pathlib import Path
from sympy import sqrt_mod


def analyze(panel):
    M=panel['M']
    acquisition=panel['shear_acquisition']
    labels=set(acquisition['labels'])
    classes=defaultdict(list)
    for row in acquisition['rows']:
        for p,e in row.get('factors',[]):
            if p not in labels or e!=1:
                continue
            c=row['v']//p
            if math.gcd(c,p)!=1:
                continue
            root=int(sqrt_mod(-M,p));root=min(root,p-root)
            branch=1 if -row['t']%p==root else -1
            assert (-row['t']-branch*root)%p==0
            classes[c,row['t']%c].append((p,branch,row['j']))
    certificate={}
    for (c,reduction),members in sorted(classes.items()):
        for (p,sg,k),(q,tg,l) in itertools.combinations(members,2):
            if p==q:continue
            first,second=sorted((p,q))
            key=(first,second,sg*tg)
            certificate.setdefault(key,{'common_cofactor':c,'orientation':reduction,'rows':[k,l]})
    counts=defaultdict(int);used={};outside=[]
    words=panel['shear']['words']
    for pair in panel['shear']['pairs']:
        i,j=pair['indices'];a,b=words[i],words[j]
        if abs(a['exponent'])==abs(b['exponent']) and a['exponent'] and b['exponent']:
            first,second=sorted((a['label'],b['label']))
            sig=1 if a['exponent']*b['exponent']>0 else -1
            cert=certificate.get((first,second,sig))
            if cert is not None:
                assert pair['category']=='equal_class'
                counts['unit_cofactor' if cert['common_cofactor']==1 else 'other_cofactor']+=1
                used[(first,second,sig)]=cert
                continue
        outside.append([i,j,a['label'],a['exponent'],b['label'],b['exponent'],pair['category']])
    return {'index':panel['index'],'N':panel['N'],'explained':dict(counts),
            'supporting_pairs':[[*key,cert] for key,cert in sorted(used.items())],
            'other_records':outside}


if __name__=='__main__':
    root=Path(__file__).resolve().parent
    print(json.dumps([analyze(json.loads((root/f'panel-{i}/search.json').read_text())) for i in range(8)],indent=2))
