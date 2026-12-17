# Numerical ratio disclosure with two marked three-element lists

For a prime arm of size \(\ell\), write \(N=\ell-1\). Each list contains its genuine nonzero site. Both lists are visible whenever their numerical ratio is disclosed. At the common half-grid cusp, the full slope menu has three different optimal disclosure probabilities.

| Observation and permitted coupling | Asymptotic common mass |
| --- | --- |
| Both numerical sites with independently designed row kernels | \(\Theta((N\log N)^{-2})\) |
| Numerical ratio with independently designed row kernels | \(\Theta(N^{-2})\) |
| Numerical ratio with coordination between the two row kernels, preserving the independent lists and independent native sites | \(\Theta(N^{-1})\) |

For the independently marked experiment the freedom to design each single-row kernel precedes both draws. All displayed masses refer to truthful outputs whose joint distribution with the lists is independent of the common slope. The proofs and definitions appear in [the owning article](../../manuscript/the-divisor-relation-lattice-of-translated-quadratics.pdf).

## Reproduction

Run from this directory with Python 3, NumPy and python-flint (Arb). Each command regenerates its JSON receipt. The fractions in the table of fixed dyadic reserves use exact integer minima; the native small-arm certificate uses rigorous Arb enclosures.

```sh
python3 hidden-pivot-full-menu-index.py
python3 hidden-pivot-ratio-collisions.py
python3 hidden-pivot-independent-kernel-control.py
python3 hidden-pivot-independent-marks-check.py
python3 hidden-pivot-certified-menu-cost.py
python3 hidden-pivot-two-edge-reserve-check.py 1009 --out hidden-pivot-two-edge-reserve-1009.json
```

* **Pair overlap and collisions.** The continued-fraction calculation covers arms through 262,147. The collision census computes the exact probability that two independent uniform lists admit a repeated ratio through arm 1,009.
* **Independent native kernels.** Testing every proper one-row Hall cut with Arb-enclosed ideal masses gives ratio disclosure probabilities at least 0.28600449, 0.09350714, 0.06330526 and 0.03297287 at primes 7, 11, 13 and 17. Each certified lower bound exceeds the exact-pair upper bound at the same arm by a factor between 3.48 and 4.04, to two decimal places.
* **Two-edge reserves.** At primes 67, 127, 257 and 509 the amplified reserve improves the minimum over the same unknown slope at all 342,876 ratio–spacing cells. On the four arms its aggregate lower numerator is respectively 6.6561, 6.8103, 9.3640 and 10.5427 times the ordinary numerator. A common one-row prefactor is squared to turn each numerator into a feasible two-row mass.
* **Written slope menus.** At prime 257, for three menus of 32 slopes, the rigorous direction upper bounds are 0.00489854 for the initial interval, 0.02108732 for the multiplicative subgroup and 0.00621450 for the frozen random set. The script fixes the menu entries and uses pointwise Arb enclosures for the native grid.
* **Coordinated coupling.** At 1,009 the explicit reserve retains 982,154 of 1,015,056 possible spacings across the ratios. Its guaranteed common numerical-ratio mass is 491077/51108069600, compared with the numerical-pair upper bound of 0.00000163474779522.

An independent replay regenerated all six JSON receipts byte-for-byte. These experiments measure disclosure rates on the specified prime arms.
