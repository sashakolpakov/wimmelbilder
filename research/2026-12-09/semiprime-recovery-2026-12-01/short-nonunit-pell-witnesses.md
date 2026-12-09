# Short mixed Pell witnesses with no mixed unit

Write \(N=pq\) for distinct odd primes. A primitive solution of \(x^2-cNy^2=z^2\), with \(x,z>0\) and \((z,N)=1\), gives a proper factor \(\gcd(x-z,N)\) when \(x/z\) has opposite signs modulo \(p,q\). We call this condition mixed. All heights and denominators below are for primitive written triples.

There is a fixed list of positive \(y\)'s with the following property. For every sufficiently large \(X\), at least
\[
  \frac{X^{5/8}}{(\log X)^{C}}
\]
distinct balanced semiprimes \(N\in[X,2X]\), for an absolute constant \(C\), factor by testing \(c=1\), \(x=\lceil y\sqrt N\rceil\), and whether \(x^2-Ny^2\) is a square. Their larger-to-smaller prime ratio stays in a fixed closed subinterval of \((1,\sqrt2)\). On each of these inputs, for \(H=\lfloor(\log\log X)/100\rfloor\), **every positive \(H\)-smooth helper** fails to have a mixed solution whose denominator has \(H\)-smooth squarefree part, at **every** height. This includes all norm-one unit tests at those helpers. Smoothness means that every prime divisor is at most \(H\), with 1 included. The squarefree part \(\operatorname{sf}(z)\) is the product of primes occurring to odd exponent in \(z\).

## The local sign condition

Suppose \(p,q\equiv1\bmod8\), \((p/q)=-1\), and each prime of \(c\) is a quadratic residue at both input primes. Parentheses with a prime denominator denote Legendre symbols. Then every primitive solution with \(y\ne0\) has
\[
 (z/p)=(z/q)=
 \begin{cases}-1&\text{for opposite signs of }x/z,\\+1&\text{for equal signs.}\end{cases}
\]
For squarefree \(c\) coprime to \(N\), primitivity gives \((x,z)=1\) and \((z,cN)=1\). Put \(g=(x-z,x+z)\in\{1,2\}\), and factor the two coprime integers \((x\pm z)/g\) as \(d_1u^2,d_2v^2\), where \(d_1d_2=cN\). If \(g=2\) then \(2\mid y\), by squarefreeness. With \(\kappa=2/g\) one has \(\kappa z=\pm(d_1u^2-d_2v^2)\). The signs of \(x/z\) are opposite exactly when \(p,q\) occupy different \(d_i\). At \(p\) the term whose coefficient is prime to \(p\) determines the symbol. Its helper factors, the sign, and \(\kappa\) are all residues. The remaining contribution is \((q/p)=(p/q)=-1\) precisely when \(q\) is in that term. The same proof works at \(q\).

For general \(c=s^2 c_0\), absorb \(s\) into \(y\) and remove the new common content \(h=(x,sy,z)\). It divides \(s\) by primitivity of the original triple, so removing it changes neither symbol nor mixedness. This also proves the exclusion for the maximal-order norm-one units of the underlying field. Their coordinates in the squarefree basis have denominator dividing 2, and 2 is a residue at both inputs. Arbitrary rescaling of a rational presentation can change its denominator symbols, which is why the general statement uses primitive coordinates.

## A growing range of excluded helpers

Take \(k\) from Maynard's Theorem 3.4 for two prime values and fix its interval parameter \(\epsilon=1/12\). The theorem is uniform over admissible \(k\)-tuples of linear forms with leading coefficients \(O((\log t)^{12})\) and nonnegative constant terms \(O(t)\), on intervals of length between \(t^{2/3}\) and \(t\) starting at \(t\). It gives \(\gg y/(\log t)^k\) arguments with two prime values on such an interval of length \(y\). The uniformity is needed since both the coefficients and the tuple vary below. The implied lower-bound constant in the theorem is ineffective as stated. The earlier unit-norm example used fixed tuples. [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4 and following remark, pp. 1520–1521](https://doi.org/10.1112/S0010437X16007296) · [Earlier fixed-tuple count](mixed-square-norm-coverage.md).

Choose distinct, pairwise coprime odd integers \(b_1<\cdots<b_k\) with \(b_k^2/b_1^2<1.05\). For example take \(b_i=1+F(T+i)\), where \(F\) is divisible by every prime through \(k+1\) and \(T\) is a sufficiently large fixed integer. Any common prime of \(b_i,b_j\) would divide \(j-i\) and would divide \(F\), an impossibility. Put \(A_i=b_i^2,\ \Delta_{ij}=A_j-A_i\) for \(i<j\). Let \(L\) be the least common multiple of 8, all \(b_i\), all \(\Delta_{ij}\), and the product of the primes through \(H\). The prime number theorem, or the elementary bound \(\sum_{\ell\le h}\log\ell\le 2h\) for large \(h\), gives \(L\le(\log X)^{1/20}\) eventually.

Set \(d=L^2+1\). This odd nonsquare is \(1\bmod L\). Its Jacobi character is nontrivial on the units modulo \(d\), by taking a nonresidue at one prime occurring to odd exponent and residues at the others. Choose \(1\le t_0<d\) with \((Lt_0/d)=-1\). This choice needs no auxiliary prime theorem. Put \(S=\sqrt X\). Fix \(C_1\) with \(C_1^2\ge16\max_{i<j}\Delta_{ij}\), and choose squarefree \(v\equiv1\bmod Ld\) up to \(V=\lfloor S^{1/4}/(C_1\sqrt d)\rfloor\). There are \(\gg V/(Ld)\) choices. Indeed among that progression at most
\[
 \frac{V}{Ld}\sum_{\ell\ {\rm prime}}\frac1{\ell^2}+O(\sqrt V)
\]
are divisible by a prime square. Primes dividing \(Ld\) do not occur, \(\sum_{\ell}1/\ell^2\le\sum_{m\ge2}1/m^2<1\), and \(Ld\) is polylogarithmic.

For each such \(v\), sieve the \(k\) forms
\[
 P_i(n)=L A_i(t_0+dn)+dv^2,\qquad
 t=\left\lceil\frac{S}{Ld A_1}\right\rceil,\qquad t\le n\le t+t/16 .
\]
At primes dividing \(L\) all forms are 1. At primes dividing \(d\) all are nonzero. At other primes dividing \(v\), choose \(t_0+dn\) nonzero modulo the prime. At every remaining prime choose it zero. Thus the forms are admissible. Their leading coefficients satisfy the logarithmic bound above, their constant terms are \(O(\sqrt S+Ld A_k)=o(t)\), and \(t/16\ge t^{2/3}\) eventually. The values lie in \([S,\sqrt2 S]\). Maynard's theorem gives \(\gg t/(\log t)^k\) successful \(n\)'s for **each** \(v\).

Take prime values \(p=P_i(n),q=P_j(n)\) with \(i<j\). For large \(X\), the ratio \(q/p\) differs by \(o(1)\), uniformly, from one of the finitely many \(A_j/A_i>1\). Each prime value is \(1\bmod L\). Hence each prime dividing \(L\) is a residue at both values by quadratic reciprocity and the supplementary law at 2. Since \(d\equiv1\bmod8\) and \(q\) is prime to \(d\), reciprocity for the Jacobi symbol gives
\[
 (d/q)=(q/d)=(LA_jt_0/d)=-1 .
\]
The exact identity \(A_jp-A_iq=d v^2\Delta_{ij}\) gives \((p/q)=-1\). The local sign condition now excludes every mixed triple in the claimed smooth family. In particular a prime outside that family must occur to an odd exponent in the primitive denominator.

On the other hand the same integer identity gives the primitive mixed witness
\[
 x=\frac{A_jp+A_iq}{2},\qquad y=b_i b_j,\qquad
 z=\frac{d v^2\Delta_{ij}}{2}.
\]
The odd terms \(A_jp,A_iq\) are coprime for large \(X\). Since \(x+z=A_jp,\ x-z=A_iq\), it follows that \((x,z)=1\), \(x^2-Ny^2=z^2\), and the two gcds separate \(p,q\). Our cap on \(v\) gives \(0<z\le\sqrt S/32\). Thus \(x-y\sqrt N=z^2/(x+y\sqrt N)<1\), proving the ceiling test. Moreover \(\operatorname{sf}(z)\le d\Delta_{ij}/2\), and the excess above exponent two in \(z\) has logarithmic weight at most \(\log(d\Delta_{ij}/2)\) because \(v\) is squarefree. These witnesses meet the repeated-prime restriction in the preceding phase analysis. [Denominator powers and phase coverage](pell-phase-density-and-denominator-powers.md).

Each ordered choice of indices and each successful semiprime determine \(v^2=(A_jp-A_iq)/(d\Delta_{ij})\), then \(v\) and \(n\). Thus a semiprime has at most \(\binom{k}{2}\) preimages when one successful pair is selected per \((v,n)\). Multiplying the two lower counts proves the stated \(X^{5/8}/(\log X)^C\) bound. The computation on a supplied \(N\) uses just the fixed \(y\)-list, integer square roots and gcds. The sieved prime tuples enter only in the proof of how many inputs it covers. Asymptotically one can instead try all \(y\le\log N\), which also avoids any need for the value of \(k\) in the computation.

## An early hit with vanishing full-period coverage

The choice \(v=1\) alone gives \(\gg\sqrt X/(\log X)^{C'}\) inputs by the same uniform theorem and multiplicity bound. On these inputs the successful \(z=d\Delta_{ij}/2\) is at most \(O((\log N)^{1/10})\). Write \(R=\log\epsilon_+\) for the logarithm of the least totally positive unit above one in \(\mathbb Q(\sqrt N)\). Then
\[
 R\gg \frac{(\log N)^2}{\log\log N}.
\]
Here is a direct proof using the phase separation from the preceding note. Set \(\eta=(x+y\sqrt N)/z\) for the displayed witness. It is a mixed norm-one element and hence a nonunit by the local sign condition. No positive power of a nonintegral algebraic number is integral. In this case integrality of \(\eta\) would make it a unit by its norm. Thus its powers give distinct centers modulo the unit period. For odd \(1\le j\le\log N/(8\log z)\), the primitive written denominator of \(\eta^j\) divides \(z^j\le N^{1/8}\), and its signs are still opposite. Any two such distinct centers have circular distance on the period \(2R\) at least \(2\operatorname{arcosh}\sqrt{N/(2N^{1/4})}=\tfrac34\log N+O(1)\). Packing them proves \(R\gg(\log N)^2/\log(2z)\), which implies the claim. Regulator lower bounds from powers of small ideals have earlier precedents. Here the mixed powers give the separation directly. [Phase separation and ideal-orbit count](pell-phase-density-and-denominator-powers.md) · [Yamamoto, §3](https://doi.org/10.18910/5199).

In particular consider **all** mixed witnesses with written denominator at most \(W=(\log N)^{1/5}\), which includes the displayed one for sufficiently large \(N\). The number of their phase centers modulo \(2R\) is at most \(2\sum_{a\le W}\tau(a)\ll W(1+\log W)\). Indeed the primitive ideal whose square is generated by a written witness after the possible division by two has norm \(a\le W\), and there are at most \(\tau(a)\) integral ideals of norm \(a\) in a quadratic field. Each yields at most two centers. Windows of length \(\log N\) about all of them therefore occupy a fraction
\[
 \ll (\log N)^{-4/5}(\log\log N)^2
\]
of the period. The explicit hit still has \(y\) on the fixed list and phase \(O(\log N)\). This upper bound tends to zero. It does not place the coverage below the inverse-quarter threshold \(\exp(-O((\log N)^{1/4}(\log\log N)^{3/4}))\).

## One helper with a larger input count

For \(c=17\), a single comparison suffices on \(\gg X^{3/4}/(\log X)^2\) inputs in the same balanced range, even though this helper has no mixed norm-one unit there. Take \(p,q\equiv1\bmod8\) both in a fixed nonresidue class modulo 17. In the coprime factorization above for \(D=17pq\), the side opposite 17 contains an odd number of \(p,q\) precisely when the signs at \(p,q\) differ. Since \((-1/17)=(2/17)=1\), this gives the exact test \((z/17)=-1\) for mixedness. In particular \(z=1\) and square \(z\) are impossible for a mixed solution at this helper.

Let \(S=\sqrt X,\ h=\sqrt S/100\), and integrate over \(s\in[1.01S,1.04S]\). Take \(p\in(s-h,s]\) and \(q\in(17(s-h)/16,17s/16]\), both in the prescribed reduced residue class modulo 136. By Koukoulopoulos's Theorem 1.2, outside starting endpoints of total measure \(o(S)\), each interval contains \(\gg h/\log S\) such primes. Indeed at length a fixed multiple of \(\sqrt S\) the theorem allows modulus ceiling 136, and its integrated nonnegative error bound controls the fixed-modulus term. Translating and scaling the endpoints preserves the exceptional measure bound. The integrated product is \(\gg S h^2/(\log S)^2\); each prime pair occurs for at most \(h\) length. This proves the count. [Koukoulopoulos, *Primes in short arithmetic progressions*, Theorem 1.2](https://arxiv.org/pdf/1405.6592#page=3).

Here \(x=17p+16q,\ y=8,\ z=|17p-16q|\le17h\). The identity \((17p+16q)^2-64\cdot17N=(17p-16q)^2\) and \(x\) odd give a primitive mixed triple. Also \(x=\lceil8\sqrt{17N}\rceil\). This accounts for the upper exponent \(3/4+o(1)\) from the earlier bounded-height input count even after requiring failure of all norm-one witnesses for the same helper. The growing-helper result has the different lower exponent \(5/8\).

## Sharp input counts as the denominator squarefree part grows

The restriction \(\operatorname{sf}(z)\le U\) has a measurable cost in the early search. Put \(Q_X=(\log X)^{1/4}(\log\log X)^{3/4}\). For fixed \(0\le\gamma\le1/4\), \(U=X^\gamma\), and \(B,K\le\exp(O(Q_X))\), consider balanced inputs \(X\le N\le2X\) admitting a primitive mixed triple with
\[
 c\le B,\qquad z^2\le K\sqrt{cN},\qquad
 \operatorname{sf}(z)\le U,\qquad 1\le y\le X^{1/2+o(1)}.
\]
There are at most \(X^{5/8+\gamma/2+o(1)}\) such inputs. A sufficiently large **fixed finite list** of \((c,y)\) already attains this exponent with \(K=1\). In particular the exponent \(5/8\) is attained even at \(U=1\), meaning \(z\) itself is a square. The local unit exclusions proved above apply to the earlier constructions; this matching lower bound counts inputs solely by their productive triples.

**Upper bound.** First suppose \(c\) squarefree. All helpers are eventually coprime to the balanced inputs' two large primes. Fix numerical caps \(Z\le\sqrt X\) and \(Y\ge1\) on \(z,y\). Writing \(z=e v^2\) with \(e\) squarefree bounds the number of allowed \(z\)'s by \(2\sqrt{Z U}\). Since \((z,cy)=1\), the congruence \(x^2\equiv z^2\bmod cy^2\) allows \(x\) in at most \(2\tau(c)\tau(y)\) residue classes modulo \(cy^2\). This follows from the counts of square roots of 1 at prime powers, including the extra factor at two. Also \(x\le\sqrt{3cX}\,y\). Summing the resulting bound on \(x\), with \(x,y,z,c\) determining \(N\), gives
\[
 \ll \sqrt{ZU}\left(
 BY\log(2B)\log(2Y)
 +\sqrt{BX}\log(2B)\log^2(2Y)\right).
\]
Here the second term uses the sums of \(\tau(c)/\sqrt c\) and \(\tau(y)/y\). For nonsquarefree \(c=s^2c_0\), the content \(h\mid s\) removed from \((x,sy,z)\) gives \(y'\le\sqrt B\,Y,\ z'\le Z,\ \operatorname{sf}(z')\le h\operatorname{sf}(z)\le\sqrt B\,U\). It preserves mixedness. Every input therefore enters the squarefree-helper count with those enlarged caps. Substitution of \(Z=(2BX)^{1/4}\sqrt K\) gives the claimed exponent. The upper also holds at \(\gamma=0\) with general \(U=\exp(O(Q_X))\), including the first construction's polylogarithmic cap.

**Lower bound.** Choose the same fixed tuple size \(k\) as in Maynard's uniform theorem. Following the difference-divisibility construction used by Kim, fix \(a_1<\cdots<a_k\) with \(a_j-a_i\mid a_i,a_j\) and \(a_k/a_1<1.05\). To obtain them, start with \(\{1\}\). For a finite valid set, take an arbitrarily large multiple \(J\) of all its entries, and replace the set by \(\{J\}\cup\{J+a_i\}_i\). Old differences still divide the translated entries; each new difference is an old entry and divides \(J\). The last choice of \(J\) makes the ratio as close to one as needed. Fix \(M=2\prod_i a_i\). [Kim, Lemmas 5–8 and Remark 9](https://cs.uwaterloo.ca/journals/JIS/VOL23/Kim/kim22.pdf#page=4).

Set \(S=\sqrt X\), \(h=\lfloor\sqrt S/32\rfloor\), and \(U_1=\min(U,h)\). There are \(\gg_M\sqrt{hU_1}\) positive integers \(d\le h\) coprime to \(M\) with \(\operatorname{sf}(d)\le U_1\). For large \(U_1\), take squarefree \(e\in[U_1/2,U_1]\) coprime to \(M\), then \(d=e v^2\) with \(v\le\sqrt{h/e}\) coprime to \(M\). There are \(\gg_M U_1\) choices for \(e\), by the prime-square deletion estimate in the fixed progression \(1\bmod M\), and \(\gg_M\sqrt{h/e}\) choices for \(v\) by periodicity, including \(v=1\) at the lower end of the range. Unique squarefree decomposition prevents overcounting. For bounded \(U_1\) take \(e=1\).

For each such \(d\), the forms \(M a_i n+d\) are admissible. At primes dividing \(M\) they are nonzero; at other primes use \(n=0\) when the prime does not divide \(d\), and \(n=1\) otherwise. Apply Maynard's Theorem 3.4 on \([t,t+t/16]\) with \(t=\lceil S/(M a_1)\rceil\). All leading coefficients are fixed and \(d\le h=o(t)\). Thus there are \(\gg S/(\log X)^k\) arguments with prime values \(p=M a_i n+d,\ q=M a_j n+d\) for some \(i<j\), with both primes in \([S,\sqrt2 S]\). Write \(s=a_i/(a_j-a_i)\). The identity \((s+1)p-sq=d\) gives
\[
 x=(s+1)p+sq,\qquad z=d,\qquad c=\operatorname{sf}(s(s+1)),\qquad
 y=2\sqrt{s(s+1)/c}.
\]
The two odd primes exceed all fixed coefficients eventually. The terms \((s+1)p,sq\) are coprime and have opposite parity, giving \((x,z)=1\) and opposite signs at \(p,q\). This proves primitivity and mixedness. Since \(0<z\le h\), the required norm cap holds with \(K=1\) and \(x=\lceil y\sqrt{cN}\rceil\). The ordered prime pair and its indices recover \(d,n\), so multiplicity is at most \(\binom{k}{2}\). Multiplication gives the uniform lower bound
\[
 \gg \frac{X^{5/8}\sqrt{\min(U,h)}}{(\log X)^k}.
\]
This yields the stated exponent all the way from square denominators to \(U=X^{1/4}\).

The count bounds the numerical height \(y\). The quarter-cost continued-fraction search can reach the much larger range \(\log_2 y\le\exp(O(Q_X))\). Input counts in that range, full-period success, and all-input coverage remain open here. Other factor exits are outside the count.
