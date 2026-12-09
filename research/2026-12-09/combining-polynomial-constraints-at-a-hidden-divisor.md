# Combining polynomial constraints at a hidden divisor

Let \(N>1\), \(L=\operatorname{bitlen}N\), and \(a\ge1,c\in\mathbb Z\). Suppose a proper divisor \(x=c+az\) satisfies a written list of congruences \(G_i(z)=0\bmod M_i\). The polynomials are monic with positive numerical degrees \(j_i\), and \(\gcd(N,a\prod_i M_i)=1\). Constant and nonmonic congruences can first be treated by content removal and monic preparation on coprime parts as in the polynomial-row solver. All final candidates are checked against the original conditions. All complexity assertions charge the list length, numerical degrees and written coefficient and modulus bits. [Polynomial-row solver and its mixed small-root proof](divisor-windows-for-polynomial-residue-rows.md)

Two operations improve the guaranteed divisor search window. The first combines congruences even when their moduli overlap. The second uses a lower-precision equation to remove entire components of a higher-precision one. All the polynomial and modular operations below are deterministic and polynomial in the charged input size. The resulting divisor scan still pays for the number of windows it visits.

## A window for overlapping moduli

Put \(B=\operatorname{lcm}_i M_i\) and define the real number
\[
 R=\sum_{p\mid B}\max_i \frac{v_p(M_i)}{j_i}\log_2p .
\]
For an empty list set \(B=1,R=0\). One can recover a compatible divisor in
\[
 \left(1+\frac{N^{1/4}}{a\,2^R}\right)\operatorname{poly}(\text{input size}).
 \tag{1}
\]
The sum over prime factors specifies the bound. The algorithm uses integer lcms to choose its width.

In a band \(2^h\le x<2^{h+1}\), choose \(D\) to be the least multiple of \(L\) at least \(4(L+\operatorname{bitlen}B+\max_i j_i+2)\), taking the maximum degree as zero for an empty list. Put \(m=Dh/L\). At a block start \(z_0\), translate each \(G_i\) by \(z_0\). Write \(J_i(T)=G_i(T+z_0)\), with coefficients reduced modulo \(M_i\) and leading coefficient one. Set
\[
 K=\operatorname{lcm}_i M_i^{\lfloor D/j_i\rfloor},
 \qquad U_v=\operatorname{lcm}_i M_i^{\lfloor v/j_i\rfloor}
 \quad(0\le v<D).
\]
For degree \(v\) and each input \(i\), the polynomial
\[
 \frac K{M_i^e}J_i(T)^e T^{v-j_i e},\qquad e=\lfloor v/j_i\rfloor ,
\]
evaluates to a multiple of \(K\) at a true root \(T=z-z_0\). Its leading coefficient is \(K/M_i^e\). Their gcd is \(K/U_v\). Extended gcd thus gives a degree-\(v\) integer combination with leading coefficient exactly \(K/U_v\), still vanishing modulo \(K\). Reduce its lower coefficients modulo \(K\). For an empty list take \(K=U_v=1\) and the row \(T^v\).

The unknown-divisor row of degree \(v\) has leading coefficient \(n_v=N^{(m-v)_+}\) and evaluates to zero modulo \(x^m\). Explicitly, use \(N^{m-b}(T+z_0+[ca^{-1}]_N)^b T^{v-b}\) with \(b=\min(v,m)\). Combine the two rows coefficientwise by CRT modulo \(N^m,K\), after multiplying the first row by the other's leading coefficient and vice versa. Fix the shared leading coefficient \(n_v K/U_v\) exactly. The resulting evaluation is a multiple of \(x^m K\). With column scales \(X^v\), the determinant of the triangular basis is
\[
 X^{D(D-1)/2}\,N^{m(m+1)/2}K^D\Big/\prod_{v=0}^{D-1}U_v .
\]
The \(K\) cancels in the short-vector comparison against \(x^m K\).

Write \(R_D=(\sum_{v<D}\log_2 U_v)/\binom D2\). Taking prime valuations for the proof gives
\[
 vR-\log_2 B\ \le\ \log_2 U_v\ \le\ vR,\qquad
 R-\frac{2\log_2 B}{D-1}\ \le\ R_D\ \le\ R .
\]
Choose \(X\) a power of two with \(\log_2 X\le h^2/L+R_D-5\) and within a fixed additive constant of this cutoff. If it falls below one, check singletons. Computing the integer product of the \(U_v\) and a constant-accuracy log enclosure costs polynomial bit work. The choice of \(D\) ensures \(X\gg 2^{h^2/L+R}\) including the singleton case. For the other blocks the usual LLL evaluation bound is \(\sqrt D\,2^{(D-1)/4}\det^{1/D}\). Its base-two log relative to \(x^mK\) is at most
\[
 \tfrac12\log_2D+\tfrac14(D-1)-\tfrac52(D-1)+h/2<0 .
\]
Here \(L\ge\log_2N,\ x\ge2^h\) bound the unknown-divisor term, and the definition of \(R_D\) cancels the entire known-modulus term. The returned nonzero polynomial vanishes over the integers at every true root within the block. Extract its integer roots by polynomial factorization. Each physical window has width of order \(a2^{h^2/L+R}\); using \(h-h^2/L\le L/4\) and summing the length bands proves (1). All powers of moduli used in the construction have polynomial bit length. Multiple equations at one prime contribute their best attained precision-to-degree ratio in this bound.

## Selecting the higher-precision components that meet every lower-precision guard

Take a monic equation \(Q(z)=0\bmod M\) of degree \(n\ge1\), \(M>1\), and additional equations \(H_i(z)=0\bmod m_i\). First suppose every prime dividing \(M\) divides each \(m_i\). In \(A=(\mathbb Z/M)[T]/Q\), let \(k=n\,\operatorname{bitlen}M\). For each \(H=H_i\) solve the modular linear system
\[
 H^{2k}v=H^k\ \text{ in }A,\qquad e_i=1-H^kv .
\]
The images \(H^j A\) stabilize by \(k\), since a strict inclusion at least halves cardinality and \(|A|=M^n\). This proves solvability. Direct multiplication gives \(e_i^2=e_i,\ H^k e_i=0\), with \(H\) invertible on \((1-e_i)A\). Every true evaluation \(A\to\mathbb Z/M\) sends \(H\) to an element divisible by every prime of \(M\), so \(H(z)^k=0\bmod M\) and \(e_i(z)=1\). Modular powering in \(A\) and an integer normal-form solve with \(M I\) implement each step. This uses the finite-ring Fitting projector already developed for endomorphism filters. [Existing coefficient-ring construction](round57_fitting_projection.md#2-an-unfactored-exponent-fitting-projector)

Put \(e=\prod_i e_i\) (empty product one). Let \(U\) be multiplication by \(e\) on \(A\), and \(T_0\) multiplication by \(T\) in its monomial basis. These matrices commute and \(U^2=U\). Over every prime power \(p^s\parallel M\), the two summands of the idempotent are free, of ranks \(r_p,n-r_p\). Indeed, reduce modulo \(p\), choose bases for the two images there, and lift their vectors through the two projectors. Their union has unit determinant and is a basis upstairs.

Compute \(\det(I+XU)\) over the original ring. Locally this polynomial equals \((1+X)^{r_p}\) exactly. Read its coefficients in descending degree. Once all ranks above \(r\) have been removed, the degree-\(r\) coefficient is exactly one modulo every full prime power of rank \(r\) and zero modulo every full prime power of smaller rank. Its gcd with the remaining modulus splits off the first group by division. This gives pairwise coprime moduli \(M_r\) grouped by rank without a prime factorization. A nontrivial rank-zero block rules out a true evaluation because \(e=0\) there.

On a remaining block, compute \(\det(ZI-T_0U)\) and strip off the known factor \(Z^{n-r}\), leaving a monic \(C_r(Z)\) of degree \(r\) modulo \(M_r\). This polynomial is the characteristic polynomial of multiplication by \(T\) on the retained summand at every prime power in the block. Cayley–Hamilton yields \(e C_r(T)=0\) in \(A\bmod M_r\). Therefore **every true word satisfies \(C_r(z)=0\bmod M_r\) at full precision**. Division-free characteristic polynomials and modular integer arithmetic keep bit costs polynomial.

For interpretation, factor \(\bar Q=\prod_h h^{\nu_h}\) over \(\mathbb F_p\) in the proof. On \(\mathbb F_p[T]/h^{\nu_h}\), a guard's multiplication operator is nilpotent if \(h\mid\bar H_i\) and invertible otherwise. Thus \(C_r\bmod p\) is exactly the product of the \(h^{\nu_h}\) for which **all** \(\bar H_i\) are divisible by \(h\). This gives the rank and preserves the full multiplicity of each retained factor of \(\bar Q\). A selector with \(H_i=0\bmod p\) as a polynomial imposes no restriction at that prime. The retained algebra may have components with no integer root. Original guards are still checked at the end.

For arbitrary \(m_i\), split a current block \(D\mid M\) with \(\gcd(D,m_i^{\operatorname{bitlen}D}\bmod D)\) and its coprime complement, skipping units. On every final block the applicable guards are exactly those whose moduli contain every prime of that block. At most \(\operatorname{bitlen}M\) nonunit blocks coexist, so the procedure costs polynomial bit work. Apply it to each written monic high-precision equation, retain the original equations and append the acquired ones to the list for (1). The lcm determinant handles every overlap produced by this construction.

For example, let \(m\ge3\) be odd, \(M=m^s\), \(s\ge2\), and suppose an affine reading of the inverse graph gives \(x+by=c\bmod M\) with \(xy=N\) at a proposed pair. This gives \(Q(x)=x^2-cx+bN=0\bmod M\). A supplied guard \(x=r\bmod m\) implies \(Q(r)=0\bmod m\), or else the family is empty. If \(\gcd(2r-c,m)=1\), then \(T-r\) selects one simple residual root at every prime of \(m\). The procedure gives **one linear residue at the full modulus \(M\)**. With \(\gcd(N,M)=1\) the physical search scale in (1) for \(a=1\) is at least \(M\), compared with the separate-equation scale \(\max(\sqrt M,m)\). Ordinary simple-root Hensel lifting also gives this particular residue. The projection handles higher degrees and unknown common prime divisors using the same low-precision input. Finding a short family of readings and guards that contains a factor pair on every input remains an additional arithmetic problem.
