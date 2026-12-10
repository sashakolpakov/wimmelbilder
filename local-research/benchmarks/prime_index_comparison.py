#!/usr/bin/env python3
"""Fixed exploratory ordered-prime versus permutation comparison."""
import json
from prime_index_resonance import analyze
from prime_weight_spectrum_comparison import PAIRS


def main():
    report = []
    for length in (128, 512):
        for mode in ('ordered', 'shuffled'):
            seeds = range(5) if mode == 'shuffled' else (0,)
            successes = checks = 0
            for p, q in PAIRS:
                for seed in seeds:
                    r = analyze(p, q, length, 20, mode, seed)
                    successes += bool({f for peak in r['peaks'] for f in peak['verified_factors']})
                    checks += r['candidate_checks']
            report.append({'length': length, 'mode': mode, 'inputs': len(PAIRS),
                           'trials': len(PAIRS)*len(seeds), 'successes': successes,
                           'candidate_checks': checks})
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
