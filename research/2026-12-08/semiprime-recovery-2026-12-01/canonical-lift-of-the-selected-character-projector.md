# Canonical lifting of the selected character projector

A selected quadratic character has a publicly queryable reduction modulo two. Its unique idempotent lift has a constant coefficient that determines a factor residue, but all of its unit-address coefficients are public constants. The precision-doubling formula is exact; computing a coefficient of its cyclic convolutions from the implicit input remains an acquisition problem.

Let \(N=sq\) be an odd squarefree semiprime, with a good fixed quadratic table and tag selecting \(s\). Work in
\[
 R_k=(\mathbb Z/2^k\mathbb Z)[X]/(X^N-1),\qquad
 C=\sum_{x\bmod N}\chi_s(x)X^x,
\]
or in its inverse limit over \(k\). Write
\[
 H=\sum_{j=0}^{q-1}X^{sj},\qquad J=\sum_{x=0}^{N-1}X^x.
\]
These are definitions using the factors for the proof, not supplied lists. The coefficient vector of \(C\bmod2\) is \(J-H\): it is one exactly when \(s\nmid x\). Each coefficient can be evaluated in polynomial bit work from its ordinary address. At a unit address it is one; at zero it is zero. A remaining address has a proper gcd with \(N\), which supplies the split and lets the table identify the selected factor. This coefficient-query procedure does not enumerate the vector or evaluate a convolution of it.

## The unique lift and its two kinds of coefficients

The identities \(H^2=qH\), \(J^2=NJ\), and \(HJ=qJ\) give the idempotent
\[
                        E=H/q-J/N.                       \tag{1}
\]
Both denominators are odd, so this expression is defined in every \(R_k\). Its reduction modulo two is \(J-H\). Idempotent lifts are unique: if \(e,f\) are idempotents with the same reduction, then
\[
                    (e-f)(1-e-f)=0.
\]
The second factor is one modulo two and hence a unit. Therefore \(e=f\). The argument does not require an explicit decomposition of \(X^N-1\).

For every unit address \(a\bmod N\), equation (1) gives
\[
             [X^a]E=-N^{-1},\qquad [X^0]E=(s-1)N^{-1}.    \tag{2}
\]
Consequently a supplied constant coefficient modulo \(2^k\) determines \(s\bmod2^k\) by \(s=1+N[X^0]E\). The divisor-height receiver in the [finite-count note](modular-unit-quadric-count-receivers.md) then applies to this single residue branch. The unit coefficients, by contrast, are already public. More generally, for a scalar polynomial \(f\) with public coefficients,
\[
 f(E)=f(0)(1-E)+f(1)E,
 \qquad [X^a]f(E)=-(f(1)-f(0))/N
\]
at every unit address. Unit substitutions \(X\mapsto X^u\) leave \(H,J,E\) unchanged. These observations describe those particular operations. The informative constant coefficient in (2) prevents any claim that the whole projector carries no factor information.

## Relation to the actual quadratic sums

Let \(P_1=\sum_{y\bmod N}X^{y^2}\). There is an exact identity
\[
                            C=P_1E.                       \tag{3}
\]
Indeed, the coefficient of \(P_1H\) at \(x\) counts all \(y\bmod N\) with \(y^2=x\bmod s\), since for each such \(y\) exactly one of the \(q\) shifts contributes. It is \(q(1+\chi_s(x))\). The coefficient of \(P_1J\) is \(N\). Subtracting the two normalized counts proves (3), including the addresses divisible by \(s\).

The usual prime-field quadratic correlation, or the binary norm count, also gives
\[
                         C^2=\chi_s(-1)NqE.              \tag{4}
\]
In coefficient form, the convolution is \(q\chi_s(-1)(s\mathbf1_{s\mid x}-1)\). This follows by reducing the convolution modulo \(s\), where its value is \(\chi_s(-1)(s-1)\) at zero and \(-\chi_s(-1)\) elsewhere. Thus the canonical idempotent lift is not the integer character polynomial itself.

This distinction is visible in its first correction. Since \(C\equiv E\bmod2\), put \(U=(C-E)/2\bmod2\). At a unit address,
\[
                   2[X^a]U=\chi_s(a)+N^{-1}\pmod4.       \tag{5}
\]
The two possible character signs give different bits. Evaluating this correction at an arbitrary unit address is therefore equivalent to evaluating the selected local character, given the good table. On Jacobi-positive inputs it is the quadratic-residuosity decision described in the [divided-count analysis](finite-fiber-divided-counts-and-torus-orbits.md). Uniqueness of the lift in (1) does not supply this different correction.

## Exact Newton recurrence and its invoice

Choose the zero-one coefficient representative \(A_1=J-H\) of the initial idempotent. If \(A^2-A\) is divisible by \(2^m\), set
\[
                  A'=3A^2-2A^3\pmod {2^{2m}}.
\]
For \(\delta=A^2-A\), direct expansion gives
\[
                         A'^2-A'=\delta^2(4\delta-3).
\]
The new element has the same reduction modulo two and doubles the known precision. Truncating the final step gives \(E\bmod2^k\) after \(O(\log k)\) iterations. All multiplications here are cyclic convolutions of \(N\) coefficients, not products of two coefficients at the requested address.

For a dense implementation, writing the initial vector already requires \(N\) coefficient positions. If \(\mathsf M_{\rm cyc}(N,k)\) is the bit cost of a chosen dense cyclic-convolution routine at precision \(k\), the iteration costs \(O(\mathsf M_{\rm cyc}(N,k)\log k)\), in addition to initialization, and uses \(O(Nk)\) bits for coefficient arrays. Elementary multiplication is one valid polynomial-in-\(N,k\) implementation. Even the output-size cost of this dense representation is beyond the quarter-L budget. This does not impose a lower bound on computing only the constant coefficient by a different compressed method.

The [single-word involution recurrence](dyadic-group-ring-involutions-and-coefficient-cost.md) gives another canonical idempotent, with a different spectral support and constant coefficient \(1-1/p\). Both formulations turn the desired source into a definite coefficient problem. Neither the short recurrence, ordinary-address access, nor formal uniqueness pays for the required global coefficient at target cost. The classical all-input \(L_N[1/4,O(1)]\) goal remains open.

## The small algebra still needs its structure constants

There is a three-dimensional description, but its known dimension is not a public multiplication table. For the zero-one seed \(A=J-H\), the identities above give
\[
 A^2=(N-2q)J+qH,\qquad [X^0]A^2=N-q.
\]
Thus just this second-moment coefficient determines \(q\) as an integer. The span of \(1,J,H\) is closed under multiplication with constants \(N,q\); only the first of these constants is supplied. Equivalently, the three orthogonal idempotents \(1-H/q,E,J/N\) give
\[
 A=-qE+(N-q)J/N,\qquad
                   A(A+q)(A-(N-q))=0.
\]
Reducing a polynomial in \(A\) using this cubic is fast if \(q\) is supplied, but the cubic itself contains that missing parameter. For a scalar polynomial \(f\), its constant coefficient is
\[
 [X^0]f(A)
 = f(0)(1-1/q)+f(-q)(1/q-1/N)+f(N-q)/N.
\]
This follows directly from the three orthogonal projectors. Newton iteration sends the odd scalar \(-q\) to one and the even scalar \(N-q\) to zero at the specified precision, recovering equation (2). It does not compute those scalars from their implicit coefficient queries.

The [fixed-fixture checker](check-canonical-character-projector.py) compares direct quadratic sums, character correlations and Newton lifts against the closed projector on five small semiprimes, both orientations and five dyadic precisions. Its [saved output](canonical-character-projector-check-2026-12-07.json) records 50 cases, 8,730 coefficient comparisons and 448 correction-bit checks. These verify the identities on finite examples, not a target-cost coefficient algorithm.
