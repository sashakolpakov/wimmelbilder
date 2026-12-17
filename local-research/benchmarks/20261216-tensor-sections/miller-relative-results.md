# A relative two-isogeny section on three independent input panels

The frozen modulus-only run found **0/28 proper divisors on the hard RSA challenges**, **0/28 on the historical solved controls**, and **0/28 on newly generated size-matched controls**. The historical and generated factor keys were held for a separate post-run grade. Both the curve section and the matched ordinary torus section gave zero on all three panels. On a prespecified small control they both exposed the prime 1,013 at the very first slot and on a signed section.

## Modulus-only results

For each input the Jacobi symbol selects a quadratic algebra split at one native prime and inert at the other. The relative Miller value $u_i=f_i/\bar f_i$ is the quotient of evaluations on conjugate two-isogenies. The two possible signs of its exponent exchange the two branches. We used 24 evaluations on one elliptic curve and one common base point, each at a different ordered pair of multiples. The same-algebra comparison used 24 Cayley units at separately drawn parameters. Both methods use $E=(n+1)\operatorname{lcm}(1,\ldots,64)$.

| Input panel | Curve splits | Cayley splits | Signed sections per source | Curve powering and signed search, CPU s | Cayley powering and signed search, CPU s | Combined including setup, CPU s |
|---|---:|---:|---:|---:|---:|---:|
| Historical solved | 0/28 | 0/28 | 234,881,024 | 9.41 | 9.34 | 22.06 |
| Generated size-matched | 0/28 | 0/28 | 234,881,024 | 29.94 | 29.91 | 71.33 |
| Hard RSA | 0/28 | 0/28 | 234,881,024 | 30.06 | 29.99 | 71.49 |

Each per-source count is $28\cdot 2^{23}$ formal sign vectors after identifying simultaneous reversal. It measures section coverage. The implementation uses batched polynomial evaluation for the two tables of half-products. Every table had 2,048 distinct traces modulo $n$, every powered vector had 24 distinct entries, and there were zero equal full-modulus traces. The batch gcds also found zero proper one-prime trace matches. Setup, each of the 672 single-slot checks per source per cohort, and the signed section checks are recorded separately.

A literal self-tensor on 24 copies of the first powered slot has just twelve nontrivial absolute net exponents $2,4,\ldots,24$. We replayed all twelve gcd checks on each of the 168 saved curve and Cayley streams. The 2,016 checks found zero proper gcds and zero identities at nonzero net exponent. The net-zero section always equals the global identity. This comparison took 0.0981 CPU s after reading the saved first slots.

## Exact positive control

On $n=1{,}022{,}117=1009\cdot1013$, the protocol's sixth base proposal gave $a=90558, b=280182, D=208062, P=(919454,510751)$. An earlier rejected curve proposal already exposed 1013. On the accepted proposal, the first powered slot gave 1013 for both sources. Of 24 single positions, 22 relative Miller slots and all 24 Cayley slots gave a proper factor. The first recorded full-modulus trace intersection with opposite native directions gave 1013 at paired half-mask labels (2175,2239) for Miller and (1887,959) for Cayley.

We exhaustively enumerated all rational base points on the accepted curve at each prime, conditioned on passing the complete 24-slot chart. We independently replayed all 24 original Miller checks on a representative of each point-order/quotient-kernel type to check the eligibility count. The reference comparison enumerated every finite admissible Cayley parameter on the same quadratic algebra.

| Native prime | Torus order | Curve hits / eligible base points | Cayley hits / eligible parameters |
|---|---:|---:|---:|
| 1009, inert | 1010 | 6/648 | 9/1009 |
| 1013, split | 1012 | 624/624 | 1011/1011 |

For independently uniform admissible local points, the exact first-slot proper-gcd rate was $107/108$ on the curve and $1000/1009$ on the finite Cayley chart. The latter exceeds the former by $37/108972$. The smooth order 1012 on the split axis explains the observed success of both methods. These densities condition on this single base curve and on the complete regular chart. The 84-input schedule is deterministic; the two toy densities describe its mechanism on this small example.

## Independent native grade

After sealing the input-only runs, a separate grader reduced all 24 powered coordinates at each of the 112 known prime factors in the solved and size-matched panels. For each of the 224 prime/source combinations, every powered coordinate was distinct and both half-tables had 2,048 distinct traces. The two half-tables had **zero common traces at the native prime**. Consequently no signed word reached the identity even on one native axis. The admissible local image sizes occupied 90–446 bits on the historical panel and 454–1,021 bits on the generated panel. These are sizes of the full group image under the public exponent; individual elements can have smaller order.

On RSA-250, a factor-derived extra power that reduced the inert image to order at most 223 produced 37,621 identity masks for the curve and 37,630 for the Cayley torus. On RSA-896 the same diagnostic gave the following counts.

| RSA-896 local axis | Graded subgroup cap | Curve identity masks | Cayley identity masks |
|---|---:|---:|---:|
| Inert | 71 | 118,208 | 118,124 |
| Inert | 21,157 | 408 | 432 |
| Inert | 93,911 | 87 | 77 |
| Split | 409 | 20,651 | 20,582 |
| Split | 1,451 | 5,747 | 5,779 |

In all twelve source/projection cases across the two named moduli, the first qualifying mask with its factor-derived extra exponent gave a verified proper gcd. This grade checks the arithmetic sections and locates the loss at the full native image size. Its exponents require the grading keys. The native arithmetic grade took 6.54 CPU s. The script and receipt are `miller-relative-native-grade.py` and `miller-relative-native-grade.json`; the latter has SHA-256 `0a0887d1b1fd71c466c1d1c53125c7e6f5b990aacce996534132a4d48d8c8df4`.

## Receipts and replay

`miller-relative-protocol.md` fixes the inputs, curve, slots, exponent, comparison, and section schedule. The machine-readable input-only receipts are `miller-relative-{solved,matched,hard}.jsonl`, with all powered pairs in the matching `-lanes.jsonl` files. `miller-relative-run-seal.json` verifies all 4,032 powered pairs and records the SHA-256 digests, per-source outcomes, and CPU times. Its SHA-256 is `178b1f1c9ce232d30a64ed706d4922428d89e8f7c30e1ed554a3e1e34f722153`. The smaller audit receipts are `miller-relative-self-power.json` and `miller-relative-small-density.json`.

From the research-note directory, use Python with python-flint. Substitute each of `solved`, `matched`, and `hard` for the loop variable.

```sh
for cohort in solved matched hard; do
  python3 miller-relative-tensor.py "$cohort" --lanes "/tmp/miller-relative-$cohort-lanes.jsonl" > "/tmp/miller-relative-$cohort.jsonl"
done
python3 miller-relative-self-power.py > /tmp/miller-relative-self-power.json
python3 miller-relative-small-density.py > /tmp/miller-relative-small-density.json
```

The self-power replay reads the sealed lane files next to the script. Timings in repeated runs may differ. No local group order or grading key enters the modulus-only solver.

