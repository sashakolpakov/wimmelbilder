# Matched local densities in progressions of grid sizes

For the fixed \((10,2)\) angle kernel let \(B(n)\) be the unweighted sum on its complete angle grid of size \(n\). For \(3\nmid n\) its normalized value is
\[
 A(n)=\frac{nB(n)}{4C}=\sum_{d\mid n}h(d),\qquad
 C=(1-3^{-10})(1-3^{-2})\zeta(10)\zeta(2),\qquad
 h(d)=\frac{J_2(d)}{d^{10}}=d^{-8}\prod_{p\mid d}(1-p^{-2}).
 \tag{1}
\]
Indeed \(h(1)=1\) and \(h(p^i)=(1-p^{-2})p^{-8i}\) for \(i\ge1\). Thus the divisor sum has exactly the Euler factors from the grid identity. In particular \(A\) is multiplicative and \(1\le A(n)\le\zeta(8)<2\). This note derives additive comparisons between progressions that can contain numerically many grid sizes, and gives the precision required to use absolute totals for factorization. [Fixed-order grid and integer normalization](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md#the-integer-from-one-grid)

## The progression discrepancy

Take binary integers \(a,s,H\ge1\), with \(3\mid s\) and \(3\nmid a\), and put \(S(a,s;H)=\sum_{j=0}^{H-1}A(a+sj)\). For \(d\ge1\), let \(t_d=(d,s)\) and let \(C_d\) count the indices on which \(d\mid a+sj\). If \(t_d\nmid a\), put \(\delta_d=0\), so \(C_d=0\). Otherwise \(\delta_d=t_d/d\). The indices form one class modulo \(d/t_d\), with residue obtained by a linear congruence. Thus \(C_d\) is one of \(\lfloor H\delta_d\rfloor,\lceil H\delta_d\rceil\). This includes modulus one.

Define the local density sum \(D(a,s)\) and the finite-length discrepancy \(E(a,s;H)\) by
\[
 D=\sum_{d\ge1}h(d)\delta_d,\qquad
 S=HD+E,\qquad E=\sum_{d\ge1}h(d)(C_d-H\delta_d).
 \tag{2}
\]
These series converge absolutely. The \(d=1\) discrepancy vanishes. Consequently \(1\le D\le\zeta(8)\) and \(|E|\le\zeta(8)-1<0.0041\), uniformly in the three binary integers.

Each of \(D,E\) is computable to absolute error \(\epsilon\in(0,1]\) by truncating at \(d\le T\). For each series the omitted absolute mass is at most \(\sum_{d>T}d^{-8}\le1/(7T^7)\). Take \(T=\lceil(4/\epsilon)^{1/7}\rceil\), sieve \(J_2(d)\) through \(T\), compute each congruence count exactly and round the rational summands to error at most \(\epsilon/(4T)\). This uses \(O(T\,\mathrm{poly}(\log(2asH),\log(2T),\log(2/\epsilon)))\) bit work. In particular the inverse accuracy enters **numerically** through \(T\). A reading of \(D\) to \(\epsilon\) generally gives only \(H\epsilon\) absolute control of the leading term \(HD\).

## Matching two densities

Let \(g=(a,s)\), \(k=v_p(g)\), and write \(A(p^k)=1+(1-p^{-2})\sum_{i=1}^kp^{-8i}\), also using this polynomial expression at \(p=3\). The Euler factor of \(D\) is
\[
 F_p(a,s)=A(p^k)+{\bf1}_{p\nmid s/g}
             \frac{(1-p^{-2})p^{-8k}}{p^9-1}.
 \tag{3}
\]
If \(k<v_p(s)\), only powers through \(p^k\) can divide a progression term, and each has density one. If \(k=v_p(s)\), the density at \(p^i\) for \(i>k\) is \(p^{k-i}\). Its weighted geometric tail is the second term of (3). Local divisibility and density multiply on coprime factors of \(d\), so \(D=\prod_p F_p\). At 3 the factor is one.

Consider two progressions of equal length \(H\), with subscripts 1 and 2. If \(g_1=g_2\) and \(s_1/g_1,s_2/g_2\) have the same prime support, all \(\delta_{1,d}=\delta_{2,d}\). In particular \(D_1=D_2\). The two integer counts then differ by at most one, so truncating \(\sum_d h(d)(C_{1,d}-C_{2,d})\) gives \(S_1-S_2\) with raw tail at most \(1/(7T^7)\). Prime support equality needs no factorization. For positive \(u,v\), test \(u\mid v^M,\ v\mid u^M\) by modular powering with \(M\ge\lceil\log_2(2uv)\rceil\).

More generally, supply a list \(\mathcal P\) of primes outside which these matching conditions hold. Divide the listed primes out of \(g_i\) and \(s_i/g_i\) to verify the claims on the remainders. Then
\[
 r=\frac{D_1}{D_2}=\prod_{p\in\mathcal P}\frac{F_p(a_1,s_1)}{F_p(a_2,s_2)}
 \tag{4}
\]
is an ordinary rational number computed using just the listed primes. The geometric sums in (3) use exponents of binary integers whose expanded heights are polynomial in the input lengths, since \(p^k\mid g_i\). Charge the list and the bit costs of its prime certificates or primality tests. Both \(r\) and \(1/r\) are at most \(\zeta(8)\). Hence \(S_1-rS_2=E_1-rE_2\) has an absolute-\(\epsilon\) evaluator at the cost in (2), with a constant factor in the tolerance. The truncation must use the two **centered** counts when the individual \(\delta_{i,d}\) differ. Their large leading terms cancel only after summation.

A certified large common valuation also allows an unfactored set of exceptional primes. Suppose the only other possible mismatches outside \(\mathcal P\) divide a supplied \(W\), and both \(v_p(g_i)\ge e\) for those primes. A sufficient certificate is \(W^e\mid(g_1,g_2)\) after stripping the listed primes from \(W\). Matching outside a known support can be tested by removing its prime support from each integer \(v\) using \(\gcd(v,W^M)\) with \(M\ge\lceil\log_2(2v)\rceil\). For either flag in (3),
\[
 0\le 1+\frac{1-p^{-2}}{p^8-1}-F_p(a_i,s_i)
       \le\frac{p^{-8(e+1)}}{1-p^{-8}}
 \qquad\bigl(v_p(g_i)\ge e\bigr).
\]
Use \(r\) given by the listed product in (4). Telescoping the remaining product differences gives \(|D_1-rD_2|\le4\cdot2^{-8(e+1)}\), since each mixed product is at most \(\prod_p(1-p^{-8})^{-1}=\zeta(8)\), and \(\sum_{n\ge2}n^{-w}\le2^{-w}(1+2/(w-1))\) for \(w\ge8\). Thus \(e\ge\lceil \log_2(16H/\epsilon)/8\rceil\) makes the remaining leading-term error less than \(\epsilon/4\). For example \(g=m^e\), \(3\nmid m\), gives this comparison for starts \(g\) and strides \(3g,3gm\). Their flags differ on primes of \(m\) without requiring those primes to be listed.

## Four progressions from two coprime blocks

Let \(U,V\) be supplied coprime positive integers prime to three, with no factorization required. Use the same stride \(s=3UV\). For \(i,j\in\{0,1\}\), choose positive starts \(a_{ij}\) by the Chinese remainder theorem, taking the same residue \(1\bmod3\), the \(i\)-th of two given residues modulo \(U\), and the \(j\)-th of two given residues modulo \(V\). Use the same \(H\) in all four sums. For \(p\mid U\), (3) depends only on \(i\), and for \(p\mid V\) only on \(j\). All other local factors are common. It follows that
\[
                        D_{00}D_{11}=D_{01}D_{10}.               \tag{5}
\]

Three supplied **raw** readings at \(00,01,10\) give the fourth to absolute error \(\epsilon\), using (2) and
\[
 S_{11}=E_{11}+
   \frac{(S_{01}-E_{01})(S_{10}-E_{10})}{S_{00}-E_{00}}.
 \tag{6}
\]
The three differences lie in \([H,\zeta(8)H]\). For instance take the input readings and the computed discrepancies to error \(\delta=\epsilon/128\). After errors of at most \(2\delta\) on each difference, the denominator exceeds \(H/2\) and the numerator factors have modulus at most \(3H\). The absolute first partial derivatives of \(xy/z\) on the intervening box are bounded by \(6,6,36\). Thus the error including \(E_{11}\) is at most \(97\delta\), leaving room for arithmetic rounding.

Even without any raw calibrations, the following normalized determinant is computable to absolute error \(\epsilon\):
\[
 \frac{S_{00}S_{11}-S_{01}S_{10}}H
 =D_{00}E_{11}+D_{11}E_{00}-D_{01}E_{10}-D_{10}E_{01}
     +\frac{E_{00}E_{11}-E_{01}E_{10}}H .
 \tag{7}
\]
The term of size \(H\) vanishes by (5). Equation (2) supplies all factors on the right to accuracy \(\epsilon/128\). The bounds \(D_{ij}<2,\ |E_{ij}|<1\) give total error less than \(\epsilon\), including final rounding. Returning the unnormalized determinant multiplies this error by \(H\).

## Paired progressions determining a grid integer

For any \(m\ge1\) prime to three, use \(u_j=1+3mj\) and \(mu_j=m+3m^2j\), \(0\le j<H\). Every \(u_j\) is coprime to \(m\), giving the exact finite identity
\[
                    S(m,3m^2;H)=A(m)\,S(1,3m;H).
 \tag{8}
\]
The unknown density ratio in (8) is also \(A(m)\), either from (3) or by dividing by \(H\) and taking the limit in (2). The centered discrepancies obey the same identity. Their uniformly bounded magnitudes keep the factor \(H\) in the **uncentered totals** relevant for the following integer recovery.

Supply each raw total in (8) to absolute error at most one. The denominator is at least \(H\), so the ratio of the supplied totals differs from \(A(m)\) by at most \((1+\zeta(8))/(H-1)\) for \(H>1\). Choose \(H=16m^{10}+2\). Multiplying the ratio by \(m^{10}\) and rounding recovers the integer \(K_m=m^{10}A(m)\) exactly. The starts, strides, length, largest progression term and integer parts of both readings have \(O(\log(2m))\) bits. Compute the ratio to an additional absolute error at most \(1/(16m^{10})\), using \(10\log_2 m+O(1)\) fractional bits, or round the scaled rational ratio directly. Applying this replacement at each conductor in the fixed-order reduction therefore preserves its bound on total written query length up to constant factors. [Cyclotomic splitting and reuse of readings across cube layers](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md#grouping-the-cube-layers)

The two required readings sum \(A(n)=nB(n)/(4C)\), so in terms of \(B(n)\) the mark on the grid size is \(n\). Summing bare \(B(n)\) on the same progressions changes the operand weights and the denominator size. The matched comparisons and normalized determinant above require no hidden prime inventory; the absolute level needed in (8) remains a distinct acquisition.
