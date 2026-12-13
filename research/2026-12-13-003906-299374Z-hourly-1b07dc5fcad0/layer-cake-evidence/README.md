# Layer-cake angle theorem: independent proof and controls

Run `python3 -B check.py`; standard library only. Two final runs matched byte-for-byte. Results SHA-256: `c6181d96ed44fa33e65f13e9af5e322dff204a73b916f5f265972dcfe848573b`.

For same-origin unit-stride prefixes of lengths H,H', write r=H mod p and r'=H' mod p. Their centered count Gram is exactly min(r,r')-rr'/p, which lies between0 and min(H,H'). Decomposing a nonnegative monotone profile into nested indicators with nonnegative coefficients proves the local row-energy bound by termwise comparison with the physical Gram. Suffixes follow by reversing the unit stride. A negative sign does not change the squared norm.

For M disjoint sign-monotone pieces, Hilbert-space Cauchy gives the bound M times the physical squared norm. On each fixed real polynomial piece of degree d, zeros of the polynomial and its derivative split the interval into at most max(1,2d) sign-monotone parts. Thus K supplied pieces give M<=K max(1,2d), independent of coefficient heights. For a complex profile apply the real operator to real and imaginary parts separately; the maximum of their piece bounds suffices.

For a globally centered f on Z/n, the centered local projection at p has squared norm (p/n) times its centered row-sum energy. Projections for distinct prime bases are orthogonal: their centered row functions have zero cross inner product by CRT, even when n contains repeated prime powers. Consequently total loss is at most M*(sum_(p|n) p/n) times the physical norm. If n has at least two distinct prime bases and every prime exceeds P0>=2, then sum p/n<=2/P0. The tests use prime-base special fibers, not full prime-power row spaces. Replacing bases by pairwise coprime full components gives the analogous bound with those component sizes instead.

Uniformity over a fixed centered polynomial space gives a Loewner Gram inequality. Tensoring these positive-operator inequalities preserves it, so any coefficient tensor, including entangled ones, retains at least the product of the single-factor retention bounds. The regression uses coefficient matrix [[1,2],[3,-1]], determinant -7; it is not a product state.

All49,920 prefix Gram checks,288 monotone-profile checks,96 full-space Loewner inequalities and96 large-height complex profiles passed. Of the96 spaces,67 had a strict loss bound below1. The entangled example has guaranteed retention69419/224939 and measured exact retention16803597297786110/17029801330697247. All local idempotence and cross-orthogonality identities were checked exactly.

Sharpness is explicit. On n=pq, the q singleton indicators of x=0 mod p have row-energy/physical-energy ratio q*(1-1/p). Centering their sum leaves a nonzero function entirely in the p-row space; its projection loss is1 and its canonical partition has2q sign-monotone pieces. Hence dependence on M cannot be uniformly removed. Three exact fixtures grade these formulas.

Scope guard: centering must stay within the stated class. This holds for a partition covering the full domain, as used here, or for functions already centered. Centering a profile supported only on several pieces may introduce additional complementary pieces. The suite constructs native rows using known factors for theorem grading; it does not acquire those projections or claim a factorization runtime.

Public-clear inventory: `protocol.md`, `check.py`, `results.json`, `README.md`, `manifest.json`. The duplicate local replay JSON is unnecessary for the archive.
