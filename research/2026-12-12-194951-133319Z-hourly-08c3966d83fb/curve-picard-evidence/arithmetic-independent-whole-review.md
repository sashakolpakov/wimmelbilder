# Independent whole-file and finite verification

Reviewer: arithmetic_support_structure. Date: 2026-12-12.

Bound source: `divisor-relations-and-modes-of-shifted-tensor-powers.md`,
10,346 bytes, SHA-256
`fcf8af53d0c6644dd678363037684bdb0707d148b7966920ca439adf9709b2ee`.
I read the whole source and independently checked its mathematical statements.
Outcome: PASS. No mathematical correction requested.

The function relation lattice correctly requires a principal half-divisor,
not just even valuations. The remaining constant separates geometric square
relations from arithmetic square relations. On the stated full 2-torsion
elliptic curve, the three half-divisor classes have rank two and the translated
extended Kummer signs obey the group character identity. This is a genuine
collapse of the modes, but its numerical native translation constants are not
obtained simply by constructing the curve over the composite.

The point relation lattice is a distinct, appropriate factor-verifiable
object: a supplied binary vector belonging to exactly one native relation
lattice causes an asymmetric zero or nonunit chart test. The collision
identity `c_p+c_q-2*c_pq` accounts for correlation between native components
and correctly removes collisions occurring at both primes. Its stated
expected-cost implication requires an actual vector sampler and a lower
bound on this difference, neither of which the discussion claims to have.

I also whole-read the final insertion on Haar-product weighting. Translated
descent characters are constant on doubling cosets. Any nonnegative weight
of positive mean built from them leaves the law uniform inside each product
coset, even when the weight couples the sites. If the marginal coset masses
are w_j, its collision probability is sum(w_j^2)/|2E| <= 1/|2E|.
The stated upper bound and its restriction to the Haar starting law and
these observables therefore follow exactly. This does not bound samplers
that are already concentrated inside a coset.

The native quadratic Frobenius and tensor-shell discussion is correct. A
public matrix with the specified native rank difference would give a proper
pivot gcd. Merely building the tensor multiplication algebra, or using a
composite exponent in place of the native Frobenius, does not produce that
matrix. This distinction is witnessed by the 77 example.

I checked the cited elliptic divisor-to-group correspondence against
[Silverman, Chapter III, Corollary 3.5](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=81)
and the full 2-torsion halving reference
[Bekker and Zarhin](https://arxiv.org/abs/1702.02255).
The elementary squarefree character estimate used for the line is the usual
Weil bound; the specific Chicago PDF could not be retrieved by the review's
browser, so this receipt does not certify that PDF's page numbering.

## Registered exact controls

`protocol.md` was saved and hashed before implementing or running `check.py`.
Its SHA-256 is
`c4442b34b796e9fd6895b1e1e1acb342e9aade647bebac85b349c4a7fc0a937c`.
The checker is 8,180 bytes, SHA-256
`b137ecee19ca859810be702cfb10ab2635eacef2ac2051cf96910c20867640b9`.
Its output is 10,278 bytes, SHA-256
`fdc2c30293b2df8da17b0445318dacddda2a48cb28e3cf121f254b4948e2d3ca`.
A fresh standard-library replay was byte-identical.

Over 59 and 79, all 30,000 translated sign entries pass, including every
translation by a 2-torsion point. All 728,000 associativity triples pass.
Each of the six sign matrices is a nonzero outer product and hence has rank
one over the rationals. The three-coordinate images have rank two, their
four classes have sizes 15 and 20 respectively, and the common kernel is
exactly the doubles subgroup. The output retains deterministic failures of
the unextended ordinary-zero convention instead of concealing them.

For the quadratic algebra with `n=77,a=2`, the reference native coefficient
is 43, whose two signed gcds are 7 and 11. The ordinary coefficient 25 has
square 9 modulo 77 and both signed gcds equal one. All 170 native algebra
elements satisfy the local Frobenius formula; direct pair arithmetic also
checks the displayed composite nonadditivity. The nine symmetric-power
dimension checks distinguish full rank-two symmetric powers, the specified
involution-fixed subspaces, and rank-one symmetric powers.

These are small exact algebraic controls. The prime factors in the Frobenius
comparison are reference inputs, not hidden data recovered by the checker.
No large tensor algebra, factoring performance, or new native-character
supplier is benchmarked. The listed source and evidence are public-clear
for the parent-authorized discussion checkpoint. No source or Git edits
were made by this reviewer.
