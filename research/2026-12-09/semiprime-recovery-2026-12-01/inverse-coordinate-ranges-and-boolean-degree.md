# Exact factor rectangles and the degree of binary inverse coordinates

The odd inverse map gives an explicit description of the remaining range test after solving the multiplication congruence. The description and each addressed evaluation are affordable. This note proves two precise degree statements about that description, and isolates the additional interval operation that would imply the required classical `L_N[1/4,O(1)]` bound. That operation is not established here. Neither polynomial degree below is a lower bound for circuit width, an alternative representation, or factorization.

## Rectangles suffice for the integer lift

Let `N>1` be odd, `L=ceil(log2(N+1))`, and `R=2^L`, so `N<R`. Partition `2<=c<=floor(sqrt(N))` into the nonempty dyadic integer intervals `I=[a,b]` obtained by intersecting that range with `[2^t,2^(t+1)-1]`. There are `O(L)` intervals and `b<2a`. For each put

`J=[ceil(N/b),floor(N/a)] intersect [2,N-1]`.

Every proper divisor pair with its smaller member in `I` lies in `I x J`. Conversely every pair in that rectangle has `0<cq<2N<N+R`. The only positive integer congruent to `N mod R` in this range is `N`: the preceding lift `N-R` is negative and the next lift `N+R` is too large. Thus

`(c,q) in I x J and cq=N mod R` if and only if `(c,q) in I x J and cq=N`.

Restricting to odd `c`, its congruence partner is uniquely `q=[N c^(-1)]_R`, where brackets mean the canonical residue. There is no moving output boundary on an individual rectangle, and the modulus needs only `L` bits. The nonlinear inverse graph and its intersection with the two written intervals still have to be processed.

## An explicit polynomial on each low-bit cell

Choose `1<=s<L`, put `h=2^s`, and fix an odd `c0` with `1<=c0<h`. Write `c=c0+h u`, and let `d=[c0^(-1)]_R`. Set

`K=floor((L-1)/s)`, and `A_j=[N (-1)^j h^j d^(j+1)]_R`, for `0<=j<=K`.

The geometric series for `(c0+h u)^(-1)` terminates modulo `R` after this degree, uniformly for every integer `u`, since the omitted term contains `h^(K+1)`. Consequently

`q=[sum_(j=0)^K A_j u^j]_R`.

Let `r=[Nd]_h`, `M=2^(L-s)`, and

`G(u)=(A_0-r)/h + sum_(j=1)^K (A_j/h)u^j`.

All these coefficients are integers, since `h` divides `A_j` for `j>=1`. Then exactly

`q=r+h [G(u)]_M`.

Every coefficient of `G` has at most `L-s` bits. The written coefficient list has `O(KL)` bits and can be constructed in polynomial bit work in `L`. A supplied address `u` of at most `L` bits is evaluable in polynomial bit work. Even unreduced polynomial evaluation has only `O(L+KL)` intermediate bit length.

The same cell also has a short fractional-linear description. Set `k=(N-c0 r)/h`, an integer. Expanding `(c0+h u)(r+h v)=N mod R` gives

`c0 v+r u+h u v=k mod M`, or `v=(k-r u)/(c0+h u) mod M`.                         (1a)

Its denominator is always odd. This description has polynomial bit length independently of `K`. In particular, a high polynomial degree does not imply a long description. The bilinear term in (1a) is exactly the term absent from an affine congruence rectangle count.

The rectangle in the preceding section becomes precisely

`exists u in U such that [G(u)]_M belongs to V`,                                      (1)

where `U={u:c0+h u in I}` and `V={v:r+h v in J}`, intersected with `0<=u,v<M`. Both are explicit integer intervals, computed by ceiling and floor division. Empty intervals are rejected immediately. If `V=[v0,v1]`, its exact count is the scalar

`sum_(u in U) ( floor((G(u)-v0)/M)-floor((G(u)-v1-1)/M) )`.                        (1b)

This is an identity, not an efficient evaluation algorithm. On the full canonical range `0<=u<M`, the map `[G(u)]_M` is a permutation: scaled inversion `c -> N c^(-1)` bijects the odd residue class `c0 mod h` with the class `r mod h`. Thus the full-range count is simply `|V|`. It is the simultaneous restriction to `U` and `V` that remains unpriced.

## The exact Newton degree

There is a sharper degree bound in the integer-valued polynomial basis. Interpret `F(u)=N/(c0+h u)` in the 2-adic integers. Its forward differences satisfy

`Delta^j F(v)=N (-h)^j j! / product_(i=0)^j (c0+h(v+i))`,                            (2)

for every integer starting point `v`. Induction proves (2): subtract the two consecutive products of reciprocals and cancel their shared factors; the difference of the unmatched denominator terms is `-h(j+1)`. Since `N` and every denominator are odd,

`v_2(Delta^j F(v))=s j+v_2(j!)`.

Let `J*=min{j:s j+v_2(j!)>=L}` and `D=J*-1`. The Newton expansion

`F(u)=sum_(j=0)^D Delta^j F(0) binom(u,j) mod R`                                   (3)

holds for all nonnegative integers `u`: the ordinary finite Newton identity at each integer has only finitely many terms, and all terms with `j>=J*` vanish modulo `R`. The coefficients in (3) can be constructed using odd modular denominators in polynomial bit work and stored in `O(DL)` bits. Exact binomial evaluation at an `L`-bit nonnegative address also has polynomial bit cost. Subtracting `r` and dividing by `h` gives the analogous degree-`D` representation of the high-coordinate reading modulo `M`.

This degree cannot be lowered by another integer-valued polynomial representing the whole reading on a consecutive interval of at least `J*` addresses. Its `D`th forward difference at the start of that interval is nonzero modulo `R` by (2), whereas every polynomial of degree below `D` has zero `D`th difference. The same argument after division by `h` applies to the high-coordinate reading modulo `M`. This assertion is about the complete residue value, not the Boolean predicate in (1).

The identity `v_2(j!)=j-popcount(j)` follows by summing `floor(j/2^e)` over `e>=1`. It gives

`J*=L/(s+1)+O(1+log(L+1)/(s+1))`.                                                (4)

For example, `j>=ceil(L/(s+1))` is necessary; adding `O(1+log(L+1)/(s+1))` suffices to absorb `popcount(j)`. Factorial divisibility therefore improves the geometric degree but does not make the degree small when only a short low-bit prefix has been fixed.

## Direct Boolean expressions do not stay low-degree

For this section alone, fix any odd `N` and consider the full unrestricted odd input cube modulo `2^(j+1)`. All additions of individual bit expressions in this section are over `F2`. Write `c0=q0=N0=1`. Toggling `c_j` changes its inverse partner by `2^j` modulo `2^(j+1)`, so

`q_j=c_j+g_j(c_1,...,c_(j-1))`.

For `j>=3`, start at `c_(j-1)=0` and toggle that bit. Expansion of the inverse gives

`q(c+2^(j-1))=q(c)-2^(j-1) N c^(-2) mod 2^(j+1)`.

The next expansion term vanishes because `2j-2>=j+1`. An odd square is one modulo four, hence the subtracted two-bit quantity is `2^(j-1)(1+2N1)`. Subtracting `2^(j-1)` toggles bit `j` precisely when bit `j-1` of the baseline inverse is zero. At this baseline that bit is `g_(j-1)`. Consequently, for some function `h_j` of the first `j-2` variable bits,

`g_j=h_j+c_(j-1)(1+N1+g_(j-1))`.                                                (5)

Once `g_s` has degree at least one, (5) increases the lower bound on degree by one at every step. The monomials containing the new variable cannot cancel with `h_j`.

The needed base cases cover every odd `N`. Put `(x,y,z,u,v)=(c1,c2,c3,c4,c5)` and `(A,B,C,D0,E)=(N1,N2,N3,N4,N5)`. Direct bit identities give

* If `A=B`, then `g3=C+x+y`.
* If `A!=B` and `C=A`, then `g4=D0+x+z`.
* If `A!=B` and `C!=A`, then `g5=E+y+z+(1+A+D0)(x+u)`.

Here is a finite algebraic derivation of the later bases, independent of a multiplication-gate layout. The unique representation `c=(-1)^x 5^T mod 64`, with `T mod 16`, has exponent bits

`T0=x+y`, `T1=x+z`, `T2=z+u`, `T3=v+u+(x+z)(y+u)`.

These follow by multiplying the four factors with powers `5,25,49,33 mod 64` and the sign. Use the same formulas for `N`; the inverse quotient has sign bit `A+x` and exponent `T_N-T_c mod 16`. The ordinary subtraction borrows give

`q4=u+D0+(A+C)y+(1+A+C)z+xy+xz+yz` when `A=B`,

`q4=u+D0+(1+A+C)(x+z)` when `A!=B`.

In the latter case they give

`q5=v+E+(A+D0)z+(1+A+D0)u+xz+xu+zu` when `C=A`,

`q5=v+E+y+z+(1+A+D0)(x+u)` when `C!=A`.

The earlier identity is `q3=c3+N3+(1+N1+N2)(c1+c2)`. Thus each stated base is nonconstant, and (5) proves `deg g_j>=j-4` for `j>=5`.

There is a common upper bound. Set `c_j=0` and replace the odd representative `c` by `c*=2^j-c`. This complements all `j-1` lower variable bits, and

`q(c*)=-q(c)-2^j mod 2^(j+1)`.

Indeed expansion about `-c` gives the correction `-2^j N c^(-2)`, whose coefficient is odd. Negating an odd number complements its bit `j` for `j>=1`; the additional `2^j` complements that bit again. Thus `g_j` is invariant under complementing all its arguments. For `j>=2` this nonzero translation removes one variable after an invertible linear change of coordinates, so `deg g_j<=j-2`. Combining the bounds,

`j-4 <= deg g_j <= j-2` for every odd `N` and `j>=5`.                              (6)

When `N1=N2`, the first base and (5) sharpen this to `deg g_j=j-2` for every `j>=3`. These statements apply to direct algebraic normal forms on the full odd cube. Auxiliary variables, restrictions to genuine divisors, inference, another ordering, and representations with small state spaces are not covered by this degree limitation.

## What theorem would pay the required search

Let `Q_L=L^(1/4)(log(L+2))^(3/4)`. Explicitly visiting every low-bit cell costs `2^(s-1)` per dyadic rectangle, or fewer if some cells are unpopulated. In the unrestricted balanced-range case a quarter budget therefore permits `s=O(Q_L)`. Equation (4) then leaves `D=Omega(L/Q_L)`, much larger than `Q_L`. Requiring `D=O(Q_L)` instead forces `s=Omega(L/Q_L)`. This explains why the template that both enumerates the cells and pays exponential work in `D` does not meet the target. It is not a lower bound for evaluating (1).

A concrete sufficient missing theorem is the following: for the special inverse-derived coefficient lists in (1), decide interval nonemptiness exactly, uniformly over all odd `N`, cells, and supplied subintervals, in

`exp(O(D^(1/3) log(L+2))) poly(L)`                                                (7)

bit work, including the canonical modular comparison. A deterministic bound or an always-correct expected bound uniform on these inputs suffices. Choosing `s=Theta(Q_L)` makes both the cell enumeration and (7) cost `exp(O(Q_L))`. There are only `O(L)` initial rectangles. On a successful cell, `O(L)` interval bisections recover an address, and integer division verifies its divisor. Recursing on proper factors costs only a further polynomial factor in `L`; even factors are removed directly, and absence of any proper divisor is certified by the exact searches. Thus (7), if proved, would imply the requested all-input classical expected factorization bound. The degree calculation does not prove (7).

The [nilpotent-stride interval-product algorithm](nilpotent-stride-interval-products-and-modulus-transfer.md) multiplies a supplied polynomial or arithmetic circuit over a long interval modulo a stride power. It does not supply the canonical residue-range predicate in (1). The earlier [Witt section analysis](witt-digit-sections-and-inverse-carry-counts.md) likewise distinguishes an inexpensive inverse entry from its intersection with the actual integer sections. Exact affine congruence rectangle algorithms address the special case of an affine graph; they do not supply a bound on the number of cells needed to make this nonlinear graph affine. No arithmetic target runs or factoring fixtures were used for the claims in this note.
