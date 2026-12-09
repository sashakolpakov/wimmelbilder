# Public multipliers do not supply the missing coarse character

This tests one proposed way to extend the exact modulo-four sampler:
replace the input by a public multiple and use the known multiplier to
make the character classes balance. The objective remains complete
expected `L_N[1/4,O(1)]` factoring. The test below acquires no new factor
bit. It gives exact reasons to reject this particular extension, without
making a complexity lower-bound claim.

The starting theorem is
[the two-prime modulo-four sampler](two-prime-angular-readings-modulo-four.md).
It assumes an input with exactly two distinct odd prime factors. The next
bit tested here is the even order-four character modulo sixteen from
[the even-character acquisition note](even-character-acquisition-at-the-half-input-shift.md).

## A changed input with a retained factor

Let `N=pq`, with distinct primes. Suppose a public positive integer `M`
retains `p` as a factor. Computing `gcd(M,N)` either already returns a
proper factor, or gives `N`. In the latter case `N` divides `M`. If `M`
is itself a product of two distinct primes, this forces `M=N`.

Consequently a nontrivial factor-preserving input change cannot invoke
the same semiprime theorem without either already finding a factor or
leaving its input promise. In particular `M=uN`, for a nontrivial known
squarefree `u` coprime to `N`, needs a separate sampling theorem. This
observation does not apply to transformations that do not retain either
original prime; no useful such transformation is constructed here.

## What public multipliers do to the proposed character coefficient

Let `chi` be any multiplicative character, and define

    A_chi(m) = sum_{d|m} chi(d).

For a known factored `u` coprime to `N`, the unique decomposition
`d=a*b`, with `a|N` and `b|u`, proves

    A_chi(N*u) = A_chi(N) A_chi(u).                    (1)

This identity also resolves every known-factor slice. For `b|u`,

    sum_{d|Nu, gcd(d,u)=b} chi(d) = chi(b) A_chi(N).   (2)

Here `u` is squarefree; the hypothesis ensures `gcd(ab,u)=b`.
Any linear combination of these slices with public weights is a known
scalar times the original unknown coefficient. A zero scalar erases
the coefficient. A nonzero scalar permits recovery of the old
coefficient from a supplied new one, but does not evaluate either.

The coefficients in (1)--(2) are algebraic divisor sums. They are not
asserted to be Fourier moments of an enlarged composite-row bank:
that assertion would also require the actual row masses and normalized
angular laws. Thus (1) is a valid test of the proposed coefficient route,
not an imported composite-input sampling theorem.

## Exact behavior at the next modulus-sixteen bit

Define `xi(-1)=1` and `xi(3)=i` on the units modulo sixteen. Then
`xi^2=chi_2`, where `chi_2(a)=(2/a)`. Suppose `chi_2(N)=-1`, let `r`
be the unique prime factor with `chi_2(r)=+1`, and write

    epsilon=xi(r) in {+1,-1},   z=xi(N) in {i,-i}.

The unknown bit is `epsilon`. The divisor coefficient is exactly

    A_xi(N) = (1+z)(1+epsilon).                       (3)

For squarefree factored `u`, its known multiplier in (1) is

    A_xi(u) = product_{ell|u} (1+xi(ell)).             (4)

If one `ell` has `xi(ell)=-1`, the multiplier vanishes: the lifted
coefficient contains no `epsilon`. Otherwise it is nonzero, and the
lifted coefficient retains precisely the same unknown bit as (3).
In particular a known factor with `chi_2(ell)=-1` has `xi(ell)=+i`
or `-i`, so its multiplier is nonzero. Balancing the quadratic classes
does not eliminate the order-four acquisition requirement.

For example `323=17*19` and `851=23*37` both equal 3 modulo sixteen.
Their selected primes have `epsilon=+1` and `-1`, respectively.
The corresponding coefficients are `2+2i` and zero. Multiplication
by 3 changes them to `4i` and zero; multiplication by 7 makes both
zero. These identities were checked by direct divisor enumeration as
a finite sanity check; (1)--(4) prove the general statement.

## Why a multiplier label cannot be restored for free

There is a simple exact version of the information loss. Let an
unknown sign be `epsilon`, draw a public random multiplier label `b`
with known weights `w_b`, and output

    Y = epsilon chi_2(b).

If the multiplier signs have equal total weight, the unlabelled `Y`
is uniform and can be simulated without `epsilon`. The *joint* output
`(b,Y)` instead determines `epsilon=Y chi_2(b)` on every draw. Its
two laws for the two signs have disjoint support. Individually
available samplers of `b` and of `Y` therefore do not supply the
required joint sampler. Restricting to a known-factor slice in (2)
has the same arithmetic issue. This finite sign model illustrates
the cancellation exactly; it is not a claim that the complete angular
law equals the model without its alias and finite-prime corrections.

Computing the displayed multipliers and gcd tests costs polynomial
work in the written factorizations and integer bit lengths. No
target-cost evaluator for the informative coefficient or sampler for
the informative joint law was found. The tested multiplier extension
does not improve the factoring bound.
