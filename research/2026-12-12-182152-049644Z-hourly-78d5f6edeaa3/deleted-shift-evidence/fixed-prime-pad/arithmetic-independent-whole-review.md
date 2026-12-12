# Independent whole-source and numerical review

Reviewed the complete manuscript `a-fixed-deleted-shift-and-a-single-bit-for-factorization.md`, initially 13,301 bytes, SHA-256 `2052b29ba093d00d4dfc6382438e8a88566ecfade7b49385f936e28dbc71ab9e`. The final 13,299-byte version changes only the Montgomery–Vaughan URL to the accessible author address and PDF page 3. Reverting precisely that one replacement reproduces the initially reviewed hash; the final source pin is recorded below.

Result: mathematical and numerical-scope PASS. No required source correction. The manuscript was left unchanged and no Git action was taken.

The reciprocal involution proves the deleted-shift mean, including both genuine zeros. The fixed-length padding preserves the least prime for arbitrary odd composites, including repeated prime factors. Its exact integer interval forces bitlen(nr)=ell and r>n. Ordinary interval prime density supplies rejection sampling; no prescribed progression lower bound is used. The two-to-one map of prime-pad residues and Brun–Titchmarsh give the conservative 32/ell point-mass cap. I verified Montgomery–Vaughan Theorem 2 using the accessible author PDF at https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf .

The true translate score exceeds 3/4 under the stated amplification, despite the one zero-bias residue. Weighted character Parseval needs only the mass cap, not a uniform residue distribution. An empirical threshold 1/2 and error 1/8 leave true score at least 3/8 for every retained candidate; the list bound 1+32/(3/8)^2 is strictly below 230. Appending -n handles every arm dividing p+1 without locating such arms. A monic degree-230 CRT polynomial and P>n^231 give the required full-modulus small-root bound. Cohn–Heninger Theorem 1.1 was checked directly, including its endpoint exponent.

For the separately labelled public-exclusion law, the signed-mass L1 error is at most twice whole-law TV. The clipping calculation yields the stated 3 eta (2w)/4 signal; the weighted mean, eta K/12 agreeing-arm bound, squared-score bound 2ell/(ell-1), and list cap ceil(40/eta^2) are consistent. The resulting agreement product P^(eta/24) and the written small-root inequality are sufficient. These two receiver contracts remain distinct, as does the open acquisition of a useful native bias.

I whole-read both registered checkers and freshly replayed them with the global Python environment. Both JSON files match byte-for-byte:

- Fixed-one-deletion suite: protocol `1465a7a3a1834a9d8a060f5abcb0d8bb341b2770c1fef5e5a264229504f4ac8e`; checker `e349ed9b1487b397cddd801a0e586ea47dcd9ebe6d71169bfa189c09b1115d4d`; results `5904a28466ceeee648ba38f232591717a8050eb202a50c1774f3727a712fa1b9`.
- Public-exclusion suite at `/tmp/20261212-one-deleted-shift-controls`: protocol `15e58547c7047089f08bbe6baf39f5a1e2ea15564a7a2711c4c8233e19b66d13`; checker `c5445dbb7f31432e494884b60e7bdaaf834d1ae920a6aaffa19c1abede7baa7b`; results `b257aece2bb371ae2083cdaf7bb75d7827366552999a0d3a93338a9f921f3591`.

All reported populations agree: 366,264 small shift/fill atoms, 3,124 deleted fibers, 136 zero-bias deletions, 192,572 Gram entries, and the two 53-arm histogram trials with 31,234 signed cells and 1,307,777,481,248 represented records each. The noisy trial has exactly the two stated wrong arms and verifies the two factors through the separately specified continued-fraction decoder.

The fixed-one suite enumerates 39,253 small prime pads and the separate zero arm. Its 239-bit fixture uses 22,013 odd proposals for 256 exact-primality-verified pads. The two represented sign totals are 1,926,963,200 and 1,958,879,232; winning inverse residues are 276 and 392, with opposite orientations and one zero-bias pad. The decoder only receives the public (t, sign) rows. The known factors are confined to oracle simulation and subsequent grading. The large arms 487 and 491, and the small arms 19 and 23, are arithmetic controls rather than a literal run of the theorem's conservative X>=512 arm selection. The text appropriately stops that experiment at two local residues.

Both large histogram/sign simulators use the disclosed binary64 binomial probabilities and compressed draws. They do not implement an unfactored native supplier or the theorem's general CRT list algorithm. Their numerical qualification and held-out decoding scope are accurate.

Signed: arithmetic_support_structure, 2026-12-12. Public-clear independent review receipt.

Final source SHA-256: `d51ffe7b18d11f68b3a242a6a4c3e86b47149614964bd27716626c276a7a7750`. Mathematical and replay PASS applies unchanged.
