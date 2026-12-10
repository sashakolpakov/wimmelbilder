#!/usr/bin/env python3
"""Compare toy schoolbook polynomial blocks with direct trial division."""
import json
from benchmark_hierarchical_factor import PAIRS, trial
from polynomial_block_factor import search


def main():
    report=[]
    for p,q in PAIRS[:3]:
        n=p*q
        direct=trial(n)
        poly=search(n)
        report.append({'N':n,'direct':direct,'schoolbook_polynomial':poly})
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
