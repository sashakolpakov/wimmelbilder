# Affine exponent search and clearance checks

This package is self-contained. Both scripts use Python 3 and python-flint. Run from this directory.

    python3 -B first-check.py | cmp - first-results.json
    python3 -B check.py | cmp - results.json

The first preregistration was written for a discussion experiment. Only the module search location changed when adapting that executable for this authorized manuscript package. The unchanged original JSON and a subsequent distinct preregistration are included. The first script has a finite sentinel for exhausted trials. The primary implementation in cross_lists.py distinguishes rigorous clearance from a whole-gcd retry. Its precondition is an odd composite of at least two distinct prime bases and a unit radicand; a caller applies integer-root preprocessing for prime powers. Its decision function uses public lists and bases, and the underlying random interface can take independent system randomness. The first experimental grader knows native primes only to grade after a factor search. The second verifier performs both local grading and full direct cross-pair verification of each certificate. Neither test is a scaling benchmark.

product.py is the verbatim polynomial arithmetic helper in the prior archived quadratic modes suite at commit 706bd51dde364afb81726a3f3ea3c2567434de56. The imported operations include monic FLINT product/remainder trees and binary powering.
