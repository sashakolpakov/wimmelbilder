# Algebraic-mask supplement

Run `python3 -B check.py` in this directory; standard library only. Two fresh runs produced byte-identical results.

The public routine receives n, rational trigonometric coefficients, public integer polynomials, and a weight on their ordered unit/proper-nonunit/zero statuses. It evaluates the polynomials at the short public Fourier-index list, exits on a proper gcd, and otherwise infers mixed CRT statuses without computing native addresses. Reference components occur only in the grader. Seven fixtures include distinct primes, one repeated component, and two repeated components. P and P^2 provide constant-degree tests.

The separate threshold experiment simulates the unavailable gcd-size oracle from reference components and tests bounded errors of 10^-8. It verifies the decoding logic, not acquisition of that oracle. It recovers full prime-power component sizes, which need not themselves be prime, and verifies every result divides n. The fixed public polynomial 11 independently exercises proper-gcd exits and unit controls.

Public-clear inventory: `protocol.md`, `check.py`, `results.json`, `README.md`, `manifest.json`. The duplicate local `replay.json` need not be archived. The supplement is separate from the frozen main and soft-log suites.
