# Dyadic descent with an acquired fresh-support budget

This combines the final [dyadic descent](fixed-palette-dyadic-descent.md),
SHA be8a7280054f4e28b5878943a4b474aadac5c71f2a2fb5f3f898229f46859d12,
with the independently checked
[birth accounting](birth-sensitive-gcd-free-amortization.md).
The source is the acquired full-word positive reset. This is an ordinary
proof, not a Lean formalization of its arithmetic or probability.

## Fixed input and algorithm

Use the source's actual field and norm hypotheses: D=cN is squarefree,
D=1 mod 8, the maximal order is explicit, and Y=8sqrt(D)<N. Initial
HNFs, columns and cochains are written. The standalone case starts with
the known ideal above 2 and no columns; the existing trial-division guard
handles small N. Native historical columns have coefficient bound
B=L(1+2e)=O(n^2), including after refinement. Extra input rows require
their separately paid bound. Let B0 be the sum of the ceiling binary
logarithms of initial atom norms. Fix an integer support cap H>=1.

Run dyadic descent within each unchanged basis. On each source call:

1. Perform the actual norm gcd gate. A proper factor is a success.
2. Remove the known ramified part of the primitive norm m. With old
   norm product S and remaining m0, compute

       r = m0 / gcd(m0, S^ceil(log2(m0)) mod m0),

   with r=1 when m0=1. This removes every old-supported prime power.
3. If r>1 and adding ceil(log2 r) would exceed H, return the previously
   inserted birth integers together with this last norm record. Do not
   insert it. Otherwise refine the old-supported part and insert r once.
4. Keep all historical columns and cochains. Restart dyadic descent only
   on a genuine basis change. On an unchanged basis use its exact rounded
   line update. At its threshold solve the explicit acquired-table LP.

The resulting nonzero nonnegative word has strictly positive phase and
trivial full divisor, hence gives a nontrivial totally positive unit.
Its compact exponent heights and the bit length of its phase bound are
polynomial in the paid data. The [phase-halving unit reader](compact-quadratic-unit-phase-readout.md) applies on a good
helper field; a unit for an arbitrary helper is only the field-level
outcome. This algorithm uses no factorization of a residual or birth.

## Completed work bound

Let A_ins be the sum of ceil(log2 r) over inserted births. It stays at
most H. Saturation-before-insertion and the potential

    Phi = sum_old_atoms (log2 a - 1)

give at most B0+A_ins genuine basis changes and at most B0+A_ins current
coordinates. Every proper old replacement decreases Phi by at least
one; only a newly disjoint integer r increases it. Temporary gcd-list
duplicates, exponent updates and uniform conjugation do not replenish
this potential or trigger a restart.

Put Rmax=B0+H+1. In a palette of size r<=Rmax the dyadic theorem gives

    T(r,B) = 16(rB)^2 (h+1),
    2^h >= (rB)/d0,  d0 = 1/(2r(rB)^r),

where h is the least adequate nonnegative integer. Therefore

    T(r,B) = O(r^3 B^2 log(2+rB)).

Including initialization and a call that first changes the basis or
crosses the cap, a conservative total bound is

    2 + (Rmax+1)(T(Rmax,B)+1).

For native B=O(n^2) this is polynomial in n,B0,H. Dyadic rounding bounds
query and convex-weight bit lengths polynomially in this call count.
Each expanded source word has log norm O(n(B0+H)); exact gcds, HNFs,
refinement substitutions, stored rows, compact cochains and the final
rational LP consequently have polynomial bit cost in n,H and the entire
written initial input. The cap-crossing call is paid at the preceding
bounded table size. This removes a separate assumption on the number
of resets or genuine refinements.

The worker returns one of these certified outputs within that bound:

* a proper factor of N;
* a compact nontrivial totally positive unit; or
* acquired pairwise coprime fresh integers r_i>1, also coprime to initial
  unramified support, satisfying

      A_cert = sum_i ceil(log2 r_i) > H,
      log2(product_i r_i) > H/2.

Here A_cert includes the last, uninserted cap-crossing integer. Its
increment is O(n); A_ins for the committed prefix remains <=H. This
third output is a support certificate, not a factorization.

## The exact quarter-exponent target

Let q(n)=n^(1/4)(log(2+n))^(3/4) and H=ceil(exp(C q(n))). For polynomial
written initialization, this entire capped worker costs exp(O(q(n))).
The acquired helper supplier is charged under its own pinned arithmetic
premise. Define p_N(H) for THIS query policy to be the probability of
a proper factor, or a good-helper unit converted by the paid reader,
before the support cap. A uniform bound

    p_N(H) >= exp(-C' q(n))

would give the full expected L_N[1/4,O(1)] bound by fresh independent
attempts, charging all failed caps. This is a joint event, not a product
of separately estimated helper and support marginals. No such lower
bound is proved here. In particular no sign-only, uniform-phase, or
ellipsoid-policy distribution is transferred to the dyadic query rule.

The new proved result is the complete polynomial-in-H worker and its
explicit terminal alternatives. The remaining arithmetic question is
the actual incidence of its cap alternative on good helpers.
