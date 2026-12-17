# Four fixed curves on RSA-250

The 1,024 cross-pair comparisons gave zero matches. The 64 diagonal comparisons on the same coordinates also gave zero. All eight aggregate product gcds were one. Each of the four frozen curves accepted 32 origins and all 128 points had usable coordinates. The curves took 67, 78, 57 and 70 slope proposals. [Frozen scope and seeds](rsa250-fixed-curve-cross-freeze.json) · [Full aggregate receipt](rsa250-fixed-curve-cross-result.json)

The point generator used the public RSA-250 decimal and the frozen seed keys. The comparison used the twist-normalized affine abscissa. PARI independently obtained that coordinate on each of the two published prime fields for every point. All 256 coordinate checks agreed. The two published primes multiplied to the input. [Boudot et al., Appendix B](https://eprint.iacr.org/2020/697.pdf#page=30)

| Phase across four curves | Wall seconds |
| --- | ---: |
| Curve setup and 128 origins | 0.4960 |
| Scalar multiplication and preparation of independent checks | 8.0278 |
| Diagonal products | 0.00714 |
| Cross-pair polynomial construction and evaluation | 0.00346 |
| Direct pair grading | 0.02764 |
| Independent PARI checks | 1.1777 |
| Complete run, excluding interpreter startup | 10.0668 |

The parent used 2.4742 CPU seconds. The verification child used 0.3918 user and 0.00845 system seconds. Parent peak resident memory was 149,946,368 bytes and the child had a separate peak of 9,781,248 bytes. The two product-construction times precede final gcd checks and independent grading. No other modulus was included in this comparison.
