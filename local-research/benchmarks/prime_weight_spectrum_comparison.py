#!/usr/bin/env python3
"""Fixed exploratory comparison; deterministic signals are counted once per input."""
import json
from modular_phase_spectrum import analyze

PAIRS = [(101, 113), (103, 127), (107, 131), (109, 137), (127, 149),
         (131, 151), (137, 157), (139, 163), (149, 167), (151, 173)]


def main():
    report = []
    for length in (1024, 4096):
        for mode in ('prime_quadratic', 'shuffled_quadratic', 'quadratic'):
            seeds = range(5) if mode == 'shuffled_quadratic' else (0,)
            successes = checks = 0
            for p, q in PAIRS:
                for seed in seeds:
                    r = analyze(p, q, length, 100, mode, seed)
                    successes += bool({f for peak in r['peaks'] for f in peak['verified_factors']})
                    checks += r['candidate_divisibility_checks']
            report.append({'length': length, 'mode': mode, 'inputs': len(PAIRS),
                           'trials': len(PAIRS)*len(seeds), 'successes': successes,
                           'candidate_checks': checks})
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
