# Preregistered finite Boolean common-threshold receiver

Registered on 2026-12-12 before implementing or executing this new panel. This is a finite test of a literal public Boolean source and a verified receiver. It is not a compressed large-level modular-polynomial contractor or a factoring complexity claim.

## Fixed inputs and randomness

Use native prime bases 5, 7, 11, 13. The main modulus panel consists of every product of these bases with exponents in {0,1,2} and total exponent at least two, together with each single-base cube and fourth power. Thus the panel has 84 distinct odd composite moduli and includes distinct semiprimes, prime powers, and nonsquarefree and squarefree products of three or four bases. Factors are grading metadata only.

For each modulus run 60 independent panels using `random.Random(202612122201 + n)`. Each panel draws one uniform unit a modulo n by ordinary rejection (nonunit proposals are discarded, never exposed as factors), followed by eight independent uniform pairs (u_i,v_i) modulo n. Test h=1,4,8 using prefixes of the same eight pairs and the same a. These h experiments have the required marginal laws but are deliberately coupled, not independent repetitions. Separately run one deterministic a=1 panel per modulus, using eight fresh uniform pairs from the continuing seeded stream, to guarantee explicit no-inert-target controls; do not count it as a uniform-unit trial.

## Literal source and reader

Use Sutherland's published integer Phi_l tables for l=2,3,5,7,11,13, copied byte-for-byte from the archived `hom-shell-evidence/public-contraction/coefficients` bundle. Freeze their hashes in `tables.json` before the run. Evaluate at j=u+v sqrt(a), jbar=u-v sqrt(a), with S=j+jbar=2u and P=j*jbar=u^2-a*v^2, using the exact symmetric power-sum recurrence. This is the recurrence in the already published `hecke.py` (SHA-256 17be1c547203463ed93a4cd5fef90e156cf0c3930cf7cc673a49b9e59b3c1008); the new implementation is confined to this evidence directory.

For a cutoff B in 1,...,13, the source returns only the Boolean

    gcd(n, product_{l<=B} Phi_l(j_1,jbar_1), ..., product_{l<=B} Phi_l(j_h,jbar_h)) > 1.

Empty products are one. No product residue, gcd value, factor, native character, or factorization is returned to the reader. The reader receives n and a Boolean callback only. It first queries 13; if true, binary-searches the least true prime level, using the fixed public list and the empty-product baseline. It returns that numerical level only if it is a proper divisor of n, verified by division; otherwise it returns `None`. It does not trial-divide through the level list or use discarded unit-generation gcds. The transcript retains the actual Boolean queries and every final reader output.

## Independent grading and controls

For every panel the separate grader records its supplied native factorization, all Legendre signs of a, and the least inert prime, if any. It independently determines each native prime's first level hit in each row using direct multiplication in F_p[t]/(t^2-a); a common prime hits exactly when every row has hit by B. Compare these native Boolean predictions with every public query and the complete six-cutoff law. Repeated prime powers are tested in the actual source modulo n; the grader only uses the fact that gcd>1 depends on reduction modulo a native prime.

Record every panel and every failure in a deterministic JSON-lines transcript: no inert target, no true threshold within the cap, an early nondivisor threshold, and a verified divisor different from the least inert target are distinct outcomes. Also record successful equality with the least inert target and successful incidental divisors. Verify that every returned number is a proper divisor and every h-prefix threshold is nondecreasing as h increases. For an inert prime p the literal level-p identity must vanish on every row, so any inert target in this panel guarantees a true cutoff by 13; failure to return a divisor can still occur because of earlier incidental levels.

Before the large panel, exhaustively compare the scalar symmetric recurrence with the independent quadratic-algebra evaluator for every unit a and every pair (u,v) over p=5,7, at all six levels. These are known-field forward controls only. Main production branches receive bare n, public a and pairs, and public tables; supplied factors occur only in the grader.

## Output and scope

`check.py` prints deterministic aggregate JSON and, when given `--transcript PATH`, writes all individual records there. Freeze `results.json`, `trials.jsonl`, and a file-by-file manifest after two byte-identical replays. Preserve unsuccessful outcomes. The finite cutoff is B<=13; the listed tables and their explicit numerical cost are paid. None of these tests demonstrates a large-level oracle, a new asymptotic factoring bound, or independent sampling across the three h prefixes.
