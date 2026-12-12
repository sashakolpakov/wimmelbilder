# Independent proof and replay receipt

December 12, 2026. Public-clear arithmetic-support review.

Whole mathematical PASS on `two-zero-address-bins-and-the-least-native-prime.md`, 6,531 bytes, SHA-256 `79890fb994eee36c7fd2fb016cc0437505fbc19a59eeebf0d206a61f564b7e32`.

The exact zero-residue law gives two independent prime-denominator numerators with maximum atom at most `1/s`; canonical bin midpoints have the stated circular error, including seam lifts. The rank-three LLL bounds are correct for ordinary 3/4-LLL. Union over the `p-1` wrong denominator residues, rather than over all integer denominators, gives the displayed failure bound. With the stated initial trial range and `B>=512*p^(3/2)`, it is below 0.05. The general square-root-logarithmic dimension argument, continued-fraction case and proper-gcd verification also check.

The final text correctly permits `1/B+1/C<2/B` distance to a rounded internal pad-grid boundary. The earlier literal `1/B` claim had a tiny endpoint exception; the revised statement preserves the always-repair conclusion. The sparse-support argument and the distinction between a supplied fine observation and its acquisition are sound.

The exact replay using the global python-flint environment is byte-identical to `results.json`, SHA-256 `9fa64db203fc2eee8c0636381b066aa5b7f8de9726a69117f538d080b8400cc8`: 639 verified divisors from 640 pairs. As explicitly disclosed, these tests omit initial trial division, use FLINT eta=0.501, and have least primes at most 1009. They test bare finite postprocessing, not the theorem's nontrivial post-trial branch above 1024 or acquisition of the fine observations.

No manuscript or Git state was changed by this review.
