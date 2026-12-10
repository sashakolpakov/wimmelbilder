# Affine Gaussian prime clusters and their known halves

This audit arose in the paired discussion of joint prime sources. It gives an exact polynomial-time transfer for a particular proposed construction: Gaussian affine forms whose norms agree identically modulo an odd input. A complex parameter forces known rotations. A real parameter either gives a proper factor directly from the written coefficients, or forces known global rotations and reflections. Realizing some of the forms by prime elements preserves these identities; the prime-cluster theorem itself supplies no additional square-root branch. The separate rational-linear-prime supplier and ideal-relation rank analysis are not proved here.

## 1. Input, identities, and cost

Let $N>1$ be odd, $R=\mathbb Z/N\mathbb Z$, and $C=R[i]=R[X]/(X^2+1)$, with its written basis $1,i$. Conjugation fixes $R$ and sends $i$ to $-i$. Write $n(z)=z\bar z$ and $T_N=\{z\in C^\times:n(z)=1\}$. A Gaussian residue $a$ is a unit exactly when $\gcd(n(a),N)=1$; its inverse is $\bar a/n(a)$.

Supply $r+1$ Gaussian affine forms
\[
                 L_j(Z)=a_jZ+b_j\quad(0\le j\le r),                 \tag{1}
\]
with every $a_j\in C^\times$. These are written residues, or reductions of written Gaussian integer coefficients. The unit-leading-coefficient hypothesis is explicit. A nonunit leading coefficient can give a proper gcd, but a coefficient zero modulo $N$ need not, and is outside this theorem. In particular, a progression with leading coefficient divisible by $N$ is treated directly by its constant residue, not by dividing that coefficient.

All norm comparisons below are **polynomial identities** over $R$. Equality at one acquired parameter is a weaker hypothesis. For a real parameter the identity is in $R[t]$; for a complex parameter it is in $R[x,y]$, with $Z=x+iy$. The coefficients and the hypotheses can be checked by a constant amount of ring arithmetic per form. Since $2$ is invertible, evaluations on $t\in\{0,1,-1\}$, or the corresponding two-dimensional interpolation grid, also suffice. The entire classification uses $O(r)$ modular inversions, gcds and fixed-degree polynomial operations. Its bit cost is polynomial in the written input length, including $\log N$; no factorization of $N$ is used.

## 2. A complex parameter forces rotations

Assume
\[
        n\bigl(L_j(x+iy)\bigr)=n\bigl(L_0(x+iy)\bigr)
                          \quad\text{in }R[x,y].                 \tag{2}
\]
The coefficient of $x^2$ gives $n(a_j)=n(a_0)=q\in R^\times$. Put $c_j=b_j/a_j=u_j+iv_j$. Dividing (2) by $q$ gives
\[
              (x+u_j)^2+(y+v_j)^2
                     =(x+u_0)^2+(y+v_0)^2.
\]
The linear coefficients, and invertibility of $2$, give $u_j=u_0$ and $v_j=v_0$. Therefore
\[
       L_j(Z)=\lambda_j L_0(Z)\pmod N,
       \qquad \lambda_j=a_j/a_0\in T_N.                           \tag{3}
\]
This conclusion works unchanged for repeated prime factors of $N$. No field decomposition, squarefreeness, or unproved distribution law is involved.

## 3. A real parameter: factor or global reflection

Assume only
\[
                    n(L_j(t))=n(L_0(t))\quad\text{in }R[t].       \tag{4}
\]
Again $n(a_j)=q\in R^\times$. With $c_j=u_j+iv_j$, coefficient comparison gives
\[
                 u_j=u_0,
                 \qquad v_j^2=v_0^2\quad(0\le j\le r).          \tag{5}
\]
Compute $d_j=\gcd(\widetilde v_j,N)$, using any integer lift. If $1<d_j<N$, return that proper factor. Otherwise every $v_j$ is either zero or a unit in $R$. Equation (5) forbids a mixture of these two cases.

If they are all zero, all $c_j$ are the same scalar, and (3) holds. This also handles the squareful degeneracy correctly: if $v_0=0$ and $v_j^2=0$ but $v_j\ne0$ in $R$, then $v_j$ is a nonzero nonunit and the preceding gcd is proper. Such nilpotents cannot be silently discarded.

In the remaining case $v_0$ and every $v_j$ are units. Set $e_j=v_j/v_0$, so $e_j^2=1$. If $e_j\notin\{1,-1\}$ globally, $\gcd(\widetilde e_j-1,N)$ is a proper factor. Indeed the two gcds with $e_j-1$ and $e_j+1$ are coprime and their product is $N$, since $N$ is odd and their product vanishes modulo $N$. Thus, unless a factor has already been returned, every $e_j$ is a known single sign $\epsilon_j\in\{1,-1\}$, and
\[
 L_j(t)=
 \begin{cases}
   \lambda_jL_0(t),&\epsilon_j=1,\quad\lambda_j=a_j/a_0,\\
   \lambda_j\overline{L_0(t)},&\epsilon_j=-1,\quad\lambda_j=a_j/\bar a_0,
 \end{cases}
 \qquad n(\lambda_j)=1.                                         \tag{6}
\]
Here conjugation fixes the real indeterminate $t$. All rotations and all signs in (6) are computed from the coefficients before any prime is sought. The statement includes every odd $N$, including prime powers. A proper prime-power divisor is a valid factor output.

## 4. What prime realization transfers

At a parameter where the values used are units modulo $N$, let
\[
                     z_j=L_j/\overline{L_j}\in T_N.
\]
Equations (3) and (6) imply respectively
\[
              z_j=\lambda_j^2z_0,
              \qquad z_j=\lambda_j^2z_0^{\epsilon_j}.             \tag{7}
\]
The parameter need not make $L_0$ prime; it only needs the common norm to be a unit. Selecting whichever prime forms occur in a cluster therefore does not invalidate (7). Every half $\lambda_j$ of the displayed quotient is already written. Gaussian units used to choose associates alter torus ratios only by a known global sign; the literal generators produced by the forms fix those signs completely.

There is an even simpler specialization-level identity, requiring no polynomial identity. If two acquired Gaussian units $\pi_1,\pi_2$ satisfy $n(\pi_1)=n(\pi_2)\pmod N$, then
\[
 u=\pi_1/\pi_2\in T_N,
 \qquad
 \frac{\pi_1/\bar\pi_1}{\pi_2/\bar\pi_2}=u^2.                   \tag{8}
\]
Thus equal rational prime norms modulo $N$ give a **known** half of their torus quotient. To turn (8) into a half of a previously specified carrier, one must additionally acquire the prescribed quotient, or compare with a second independently supplied half and obtain a useful sign difference. Neither condition follows from equal norms. For forms satisfying (2) or (4), (7) identifies the half before the prime realization.

Congruent Gaussian elements are more restrictive: $\pi_j\equiv\pi_0\pmod N$ gives $z_j=z_0$. For example the prime-element progression $qZ+b_j$, with $N\mid q$ and all $b_j\equiv b\pmod N$, has this constant residue whenever $n(b)$ is a unit. Its leading coefficient is outside Section 1, but its transfer is immediate. These observations do not preclude useful incidence from a different, nonidentity constraint or a genuinely new branch supplier. They distinguish constructing the coefficients and primes from acquiring such a supplier.

## 5. The primary cluster theorem and the missing quantitative interface

[Castillo–Hall–Lemke Oliver–Pollack–Thompson, Theorem 1.1](https://lemkeoliver.github.io/papers/11-BoundedGaps.pdf#page=2) proves that, for a fixed number field and a sufficiently large admissible tuple of shifts, infinitely many translates contain at least a prescribed number of prime elements. The tuple size depends only on the requested prime count and the number of complex embeddings of the field. These are principal prime ideals of the maximal order. The result does not assert a uniform class distribution for the accepted tuple in an input-dependent nonmaximal order.

[Rahaman, Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/2409.04705#page=2) extends the prime-element statement to admissible affine forms with arbitrary leading coefficients and derives clusters in a fixed progression. This is relevant to Gaussian coefficients divisible by an input modulus, but the asymptotic is for each fixed tuple. The quantitative issue is visible in its proof: Section 2.2 sets $D_0=\log\log\log X$, and the paragraph following Lemma 3.2 explicitly takes $X$ large enough that every prime-ideal divisor of every nonzero cross-determinant $a_i b_j-a_j b_i$ has norm at most $D_0$. It also treats the leading coefficients as fixed when bounding errors. If an input-dependent cross-determinant has a prime-ideal divisor of norm $P$, applying this particular cutoff literally requires $\log X\ge\exp(\exp P)$. That cutoff does not supply the required polynomial-bit prime search in general. It is a scope statement about this proof, not a lower bound or a claim that the cluster theorem is false. A more uniform sieve argument would need its own quantitative proof and sampling cost.

There is also a multivariable theorem: [Kai, Theorem 1.1, version 5](https://arxiv.org/pdf/2306.16983v5#page=2) gives simultaneous prime values for affine forms whose linear parts are pairwise independent over the field, subject to local admissibility. A single Gaussian-variable cluster has proportional linear parts and is outside that hypothesis. Introducing additional independent variables changes the construction; the theorem does not by itself supply the desired marked branch.

For an actual algorithm, numerical tuple length, coefficient bit lengths, prime search height, and success probability must all be charged. An infinitude theorem does not specify a usable probability on a written finite search box. Even a proved uniform lower density would establish acquisition of some prime tuple, not a Haar law on its marked residues or independent local sign choices. The polynomial-time algebra in Sections 1–4 applies to every returned tuple, for any acceptance bias. No all-input factor algorithm, full-rank ideal relation lattice, or useful mixed-sign probability is claimed here.
