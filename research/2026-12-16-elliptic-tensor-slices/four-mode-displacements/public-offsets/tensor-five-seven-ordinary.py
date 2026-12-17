"""Modulus-only solver for the matched ordinary degree-five / degree-seven controls."""
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time, monotonic

HERE = Path(__file__).resolve().parent
engine = run_path(str(HERE / 'tensor-four-cyclotomic.py'))
Algebra = engine['Algebra']
arcs = engine['arcs']


def minors(algebra, matrix, g):
    orders = {}
    for size in range(1, g + 1):
        selectors = tuple(combinations(range(g), size))
        captured = []
        for rows, cols in product(selectors, repeat=2):
            det = algebra.elem()
            for perm in permutations(range(size)):
                inversions = sum(i > j for i, j in combinations(perm, 2))
                term = algebra.elem((-1) ** inversions)
                for i, k in enumerate(perm):
                    term = algebra.mult(term, matrix[g * rows[i] + cols[k]])
                det = algebra.plus(det, term)
            captured.append(gcd(algebra.n, *det))
        orders[str(size)] = {'ideal': gcd(algebra.n, *captured), 'singles': captured}
    rows = [gcd(algebra.n, *(x for entry in matrix[g*i:g*(i+1)] for x in entry))
            for i in range(g)]
    return orders, rows


def section(n, d, params):
    D, c0, c1 = params
    start = process_time()
    ring = Algebra(n, D, False, bool(c1))
    g = (d - 1) // 2
    polynomial = [ring.elem(1)] + [ring.elem(0) for _ in range(d - 1)] + [ring.elem(-1)]
    matrix = ring.solve(polynomial, g, c0, c1)
    coefficient_time = process_time() - start
    orders, rows = minors(ring, matrix, g)
    return {'matrix': matrix, 'orders': orders, 'rows': rows,
            'coefficient_cpu': coefficient_time, 'total_cpu': process_time() - start}


if __name__ == '__main__':
    tsv = HERE / 'tensor-five-seven-ordinary.tsv'
    cert = sha256(tsv.read_bytes()).hexdigest()
    assert cert == 'c1f613e4295c2ad6aa90278b0addfbd80fb64713ad14213510a6e447229409ac'
    with (HERE / 'tensor-five-seven-ordinary.jsonl').open('w') as dest:
        for line in tsv.read_text().splitlines():
            name, value = line.split()
            n = int(value)
            tick = monotonic()
            record = {'name': name, 'n': n, 'panel_hash': cert,
                      'guards': {'5': gcd(n, 2*3*5), '7': gcd(n, 2*3*7*127*1093)}, 'arcs': []}
            for params in arcs(n):
                entry = {'chart': params}
                for d in (5, 7):
                    entry[str(d)] = section(n, d, params)
                record['arcs'].append(entry)
            record['wall'] = monotonic() - tick
            print(json.dumps(record, separators=(',', ':')), file=dest, flush=True)
