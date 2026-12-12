# Binary-height harmonic importance sampler: exact arithmetic controls

Run with the installed python-flint environment:

```sh
/Users/sasha/.venvs/global/bin/python3 -B check.py > replay.json
cmp results.json replay.json
```

The protocol was saved before fixture construction or sampling. No prime arms, prime-arm table, or model predictions are generated. FLINT primality is used only to construct and verify the deliberately known-factor grading fixtures. The decoder itself receives only the input integer and the two explicitly public monic polynomials.

At X=2^480 the sampler draws each signed nonzero frequency by choosing one of 480 magnitude buckets and a uniform binary offset inside it. Features additionally admit zero. Each coordinate mixes this broad law with a low-mode law, each with probability 1/2. It never enumerates a bucket. For h!=0 its probability is at least 1/(4*480*|h|), and each feature probability is at least 1/(8*480*max(1,|k|)). Thus a tuple has the required harmonic domination with an explicit product of three logarithmic factors. The low-mode mixture costs at most two per coordinate in that bound.

For public m1=floor(sqrt(n)) and m2=ceil(sqrt(2n))-m1, the features have monic defining polynomials (Y-m_i)^2-2. On a sampled (h,k1,k2), the exact integer norm is

```text
((hZ+k1*m1+k2*m2)^2-2(k1+k2)^2)
  * ((hZ+k1*m1+k2*m2)^2-2(k1-k2)^2).
```

Its degree is four even when conjugate roots coincide. The exact root procedure uses only the fact that 2a^2 is an integer square precisely when a=0. Consequently the full integer-root list is empty unless k1=+/-k2 and h divides -(k1*m1+k2*m2); in that case the one distinct candidate is -(k1*m1+k2*m2)/h. Every candidate is checked by exact polynomial evaluation, and accepted only after exact proper-divisor verification against n. The first 32 random tickets per fixture and six forced tickets are separately checked using FLINT factorization of the polynomial. Two forced tickets have |h| larger than both grading primes. The optional degree-one rational branch is reported separately.

The structured fixture is p=498460498419343452338927647605131843, q=2p+1=996920996838686904677855295210263687. The registered fixture search examined 1,314 odd candidates; this is not an arm search. Its 239-bit product already satisfies the elementary public identity ceil(sqrt(2n))=q. Hence the test is intentionally a positive algebraic control, not a new way to factor this family. The ordinary control uses the previously frozen 239-bit pair listed in protocol.md.

Both fixtures use exactly the same 4,096-ticket stream. The quadratic and rational procedures each recover the structured q on 62 tickets, first at zero-based index 26. Neither procedure finds a factor of the ordinary control. All 480 buckets occur; the largest sampled frequency has 480 bits. The maximum norm coefficient lengths are 2,393 and 2,394 bits. There are 3,901 exact probability-domination checks and 76 independent FLINT root checks. The complete ticket-stream digest, first 16 tickets, first 16 successful tickets, forced checks, public polynomial coefficients, and all grading factors are in results.json.

The simple low-mode event h=1,k1=k2=-1 or its sign reversal alone has probability at least 1/72 under this law and supplies the planted integer relation. The broad component preserves coverage of all the other written frequencies. The negative result is only an observation under the registered finite budget.

These tests validate sampling and integer-norm extraction. They do not establish a feature family's prediction bias, test the analytic Weil estimates, show that arbitrary algebraic branches can be evaluated at prime arms, or prove all-input factoring. In particular, a model-elimination theorem conditional on an actually biased public feature family still needs that family to be acquired. Seeded replay is a reproducibility device; live sampling can replace random.Random with an independent unbiased-bit source.
