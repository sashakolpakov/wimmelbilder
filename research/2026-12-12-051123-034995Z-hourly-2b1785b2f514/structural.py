"""Retrospective integer-span test on the already frozen rows and word banks."""
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path
from sympy import Matrix


def audit(path):
    a = json.loads(path.read_bytes())['analysis']
    rows = Matrix(a['rows'])
    assert a['smith'] == [1] * rows.rows
    kernel = rows.nullspace()
    columns = {p: i for i,p in enumerate(a['prime_columns'])}
    words = a['word_result']['words']
    groups = defaultdict(list)
    for i,word in enumerate(words):
        p,k = word['label'],word['exponent']
        key = tuple(k*n[columns[p]] if k else 0 for n in kernel)
        groups[key].append(i)
    formal = {pair for ids in groups.values() for pair in itertools.combinations(ids,2)}
    found = {tuple(p['indices']) for p in a['word_result']['pairs'] if p['category']=='equal_class'}
    assert formal <= found
    return dict(file=path.name,known=len(found),row_forced=len(formal),
                extra=sorted([list(pair) for pair in found-formal]))


if __name__=='__main__':
    root=Path(sys.argv[1])
    out=[audit(p) for p in sorted(root.glob('*-*.json'))]
    print(json.dumps(out,indent=2))
