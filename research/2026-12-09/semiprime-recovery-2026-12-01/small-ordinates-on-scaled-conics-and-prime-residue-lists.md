# Recovering a prime from small ordinates on scaled conics

Let \(N=pq\) with distinct primes \(p<q\). Put \(n=\lceil\log_2(24N)\rceil\) and \(P=n^8\). There is a deterministic polynomial-bit construction of integral positive binary forms indexed by a small prime and a scale. For every prime index at least one of the scales has a primitive square point away from the known axis. Its half-ordinate \(t=|y|/2\) satisfies \(1\le t\le r/\sqrt3\). A list of possible \(t\)'s on enough indices recovers \(q\) in polynomial bit time. The sufficient agreement inequality below charges both the number of candidates and the fraction of indices on which lists are returned. Producing those lists with the required agreement remains open.

The diagonal construction and its lift to a primitive point are from [the explicit conic](one-explicit-conic-and-a-second-short-point.md) and [the opposite short ray](opposite-short-ray-after-a-small-divisor-test.md). Here the multiplier compensates for unequal prime sizes, while the auxiliary primes stay polynomial in \(n\). We use the coefficient-lattice method of [the noisy residue masks](short-ray-training-law-and-noisy-residue-masks.md) for an integer root.

## A scale that works for every prime of a given type

Trial-divide through \(8P\), returning a proper factor if found. Henceforth \(8P<p<q\). Sieve the primes \(P\le r\le2P\) with \(r\equiv5\bmod12\). Since \((3/r)=-1\), exactly one \(c_0=c_0(r)\in\{2,6\}\) makes \(-c_0N\) a square modulo \(r\). For each \(0\le i\le n\) put
\[
 c=c_0\,9^i,\qquad s=cN,\qquad M=\lfloor 2\sqrt{s/3}\rfloor .
\]
Compute a root \(b^2\equiv-s\bmod r^2\) with a fixed public convention. One may find the root modulo \(r\) by testing residues and then lift it by Hensel's formula. Define
\[
 F(x,y)=r^2x^2+2bxy+\frac{b^2+s}{r^2}y^2,\qquad
 X=r^2x+by,\qquad r^2F(x,y)=X^2+s y^2.
\]
The determinant of the Gram matrix is \(s\), \((1,0)\) is a primitive square point, and the form has \(O(n)\)-bit coefficients even at \(i=n\). A *short point* below means a primitive point up to simultaneous sign, with \(y\ne0\), \(F(x,y)=m^2\) and \(1\le m\le M\).

For each of the two possible bases \(c_0\), choose in the proof the first \(i\ge0\) for which \(A=c_0 9^ip\ge q\). This index is at most \(n\). At \(i=0\) the ratio \(A/q\) is at most \(6\), and at the first crossing from below it is less than \(9\). Thus with \(C=q\) and \(s=AC\),
\[
       1\le A/q\le9,\qquad M\le 2\sqrt3\,q,\qquad
       rM\le4\sqrt3\,Pq<N.                                      \tag{1}
\]
The index depends only on \(p,q,c_0\). Trying all \((n+1)^2\) pairs of indices therefore includes a single pair that gives (1) for **every** prime \(r\), using one index per base in each trial.

To prove existence, use the index-\(r\) lattice \(Au\equiv bv\bmod r\) with squared length \(Au^2+Cv^2\). Its metric covolume is \(r\sqrt{s}\), so Gauss reduction gives a nonzero vector of squared length at most \(2r\sqrt{s/3}\). Every axial vector has squared length at least \(r^2\min(A,C)=r^2q\), since \(A\) and \(b\) are units modulo \(r\). This exceeds the bound by (1) and \(r>2\sqrt3\). Hence \(uv\ne0\). Put
\[
    m=(Au^2+Cv^2)/r,\qquad X=Au^2-Cv^2,\qquad y=2uv .
\]
The lattice congruence gives \(r\mid Au^2+Cv^2\) after multiplication by \(A\). Also \(A(X-by)=(Au-bv)^2-(b^2+s)v^2\equiv0\bmod r^2\). Consequently \(x=(X-by)/r^2\) is integral and \(F(x,y)=m^2\), \(m\le M\). Dividing both coordinates and \(m\) by the positive coordinate gcd gives the required primitive point. This existence proof uses the unknown primes in the diagonal coefficients. The public construction produces the forms.

## Exact condition at a fixed half-ordinate

On any scale \(s\equiv2\bmod4\). The identity \(X^2+s y^2=(rm)^2\) forces \(y\) even, since two squares cannot differ by \(2\bmod4\). For a nonaxial point orient it by \(y=2t>0\). Then
\[
               1\le t\le r/\sqrt3<r,
 \qquad D=(rm+X)/2>0,\quad E=(rm-X)/2>0,\quad DE=s t^2.          \tag{2}
\]
Indeed \(2t\sqrt{s}\le rm\le2r\sqrt{s/3}\), and both halves in (2) are integral, since \(rm\) and \(X\) have the same parity. In particular \(r\nmid t\).

Fix such a positive integer \(t\). A short point with \(y=2t\) exists **if and only if** a positive divisor \(D\mid st^2\), with \(E=st^2/D\), satisfies
\[
 \begin{gathered}
       D\equiv bt\pmod r,\qquad D+E\le rM,\\
       \gcd\!\left((D-E-2bt)/r^2,\,2t\right)=1.                \tag{3}
 \end{gathered}
\]
For necessity reduce \(2D=rm+X\) modulo \(r\) and use \(X=r^2x+2bt\). For sufficiency \(r\nmid D\), \(E\equiv-bt\bmod r\) and
\[
       D(D-E-2bt)=(D-bt)^2-(b^2+s)t^2\equiv0\pmod{r^2}.
\]
Thus \(m=(D+E)/r\) and \(x=(D-E-2bt)/r^2\) are integers. The product identity gives \(F(x,2t)=m^2\), and (3) supplies primitivity and the height bound. The unknown part of \(st^2\) includes \(N\); (3) is an equivalence and witness test, with no polynomial-bit algorithm claimed for finding the divisor.

## A short list of larger-prime residues

Work on a balanced scale (1). The input primes exceed \(8P\), whereas \(t<r\le2P\); neither prime divides \(ct\). Thus the product \(DE=cN t^2\) has valuation one at each of \(p,q\). Both factors are strictly below \(rM<N\), so \(p,q\) divide different sides. The side divisible by \(q\) has the form \(qw\), and (1) gives
\[
           w\mid ct^2,\qquad 1\le w<rM/q\le2\sqrt3\,r<4r .
\]
The two sides reduce to \(bt,-bt\bmod r\), so the public list
\[
 \mathcal L_{r,i}(t)=
 \left\{\,\pm bt\,w^{-1}\bmod r:
        1\le w<4r,\quad w\mid ct^2,\quad r\nmid w\,\right\}       \tag{4}
\]
contains \(q\bmod r\). The second congruence sign allows either side to contain \(q\). Lists may also be computed on all other scales and for incorrect candidates. Formula (4) gives a necessary test for the prime residue.

The bound on \(w\) makes (4) small uniformly in the power of \(9\). Write \(c=2\cdot3^e\). Any such \(w\) is \(3^j w'\) where \(j\le\lfloor\log_3(4r)\rfloor\) and \(w'\mid2t^2\). Therefore
\[
       |\mathcal L_{r,i}(t)|
         \le 4(1+\lfloor\log_3(4r)\rfloor)\tau(t^2).            \tag{5}
\]
The standard divisor bound makes the right side \(P^{o(1)}\) uniformly for \(t<2P\). One can simply scan \(w<4r\) and test divisibility by exact integer arithmetic. This is polynomial bit work in \(n\) and uses the known integer \(ct^2\) only.

There is also an exact explanation for the prime-divisor restriction at fixed \(t\). Write \(u=ct^2/w\). For each eligible \(w\) one has
\[
              qw\equiv\pm bt\bmod r
         \quad\Longleftrightarrow\quad r\mid qw+pu.              \tag{5a}
\]
Indeed \((qw)^2-b^2t^2\equiv qw(qw+pu)\bmod r\), and \(qw\) is invertible. When (5a) holds, the two integers \(qw,pu\) have opposite nonzero residues. Exactly one of them is \(bt\bmod r\). Take that one as \(D\) and the other as \(E\). They give an actual point with half-ordinate \(t\) exactly when \(qw+pu\le rM\) and the gcd in (3) is one. This equivalence uses the factors only to explain the arithmetic of a proposed ordinate.

In particular, for any single \(1\le t<2P\) fixed across the shell, the number of indices where this \(t\) occurs on the balanced scales is at most
\[
     4(1+\lfloor\log_3(8P)\rfloor)\tau(t^2)\,
           \frac{\log\bigl((36P^2+8P)N\bigr)}{\log P}.          \tag{5b}
\]
For either base, \(w<8P\) has at most \(2(1+\lfloor\log_3(8P)\rfloor)\tau(t^2)\) choices as above. Since \(pc\le9q\), each candidate integer \(qw+pu\) is at most \((36P^2+8P)N\), and its distinct prime divisors in the shell each cost at least \(\log P\). Sum over the two bases. Thus the hit fraction of a fixed ordinate is at most \(nP^{-1+o(1)}\), with the prime count below. A fixed menu admits the corresponding union bound. A predictor that changes its candidates with the particular prime and form is outside this fixed-menu count.

## Integer CRT decoding with varying list sizes

Let \(k\) be the number of tested primes, \(h=\lfloor\log_2P\rfloor\), \(S=kh\), and \(a=\lceil\log_2(2N)\rceil\). By the prime number theorem in the fixed progression \(5\bmod12\), \(k\sim P/(4\log P)\), where this last logarithm is natural, so \(S\asymp P\). The following finite inequality applies for \(k>0\).

For each tried pair of scale indices, use the scale of \(c_0(r)\) to build a deduplicated residue list \(L_r\) by unioning (4) over the reported candidates for \(t\). Empty reports give empty lists. Write \(j_r=|L_r|\), \(J=k^{-1}\sum_r j_r\), \(B=(h+2)\sum_r j_r\), and let \(R\) be the fraction of indices for which \(q\bmod r\in L_r\). All candidate sets can depend on the whole public input and on each other. For that realized family of lists the decoder finds a proper factor if
\[
                RS>2\sqrt{aB}+a.                               \tag{6}
\]
In particular \(R>4\sqrt{aJ/S}\) suffices for \(h\ge2\). The decoder uses the observed lists and tries every scale pair; it does not need \(R\), the unknown prime or the balanced indices.

For \(B>0\), take \(d=\max(1,\lceil\sqrt{B/a}\rceil)\). Impose \(G(z)\equiv0\bmod r\) for every \(z\in L_r\) on the integer coefficients of a polynomial of degree at most \(d\). The full-rank coefficient lattice has index at most \(\prod_r r^{j_r}\le2^B\). Hermite normal form followed by LLL yields a nonzero \(G\) of coefficient norm at most \(2^{d/4+B/(d+1)}\). For \(1\le q<N\),
\[
 \log_2 |G(q)|\le ad+B/(d+1)\le2\sqrt{aB}+a
 \quad\text{if }G(q)\ne0,
\]
since \(\sqrt{d+1}\,2^{d/4}\le2^d\). A nonzero \(G(q)\) also has at least \(RS\) bits of prime divisibility, by one distinct prime for each agreeing index. Under (6) it must be zero. Factor \(G\) over \(\mathbb Q\) in polynomial bit time, and test the positive integer roots by gcd with \(N\). For the simpler sufficient inequality, \(R\le J\) implies \(J>16a/S\) whenever \(R>4\sqrt{aJ/S}\). Now \(B=(1+2/h)JS\); using \(h\ge2\) gives \(2\sqrt{aB}/S+a/S<(2\sqrt2+1/4)\sqrt{aJ/S}<R\). For \(B=0\) skip this scale pair.

All overhead is polynomial in \(n\). Indeed \(j_r\le r\le2P\); the number of congruences, \(B\), and \(d\) are polynomially bounded. Powers of residues can be reduced modulo the corresponding prime as they are computed. An implementation may express the constraints as one integer linear system with one extra variable per congruence and project an integer-kernel basis onto the coefficient coordinates. The lattice contains \((\prod_r r)\mathbb Z^{d+1}\). Its Hermite basis entries, the LLL output and the univariate factorization input have polynomial bit length. Reading and forming all lists for polynomially many scales has polynomial overhead apart from the cost of obtaining the reports.

## What a one-bit report would have to measure

As an example, fix public sets of at most \(K\) possible half-ordinates for each tested form. Suppose a procedure returns one bit on that form. On 1 use the whole set in (4), and on 0 use an empty list. For the balanced pair let \(A_*\) be the fraction of primes returning 1, and \(R_*\) the fraction returning 1 **and** having some true half-ordinate in the proposed set. Then \(R\ge R_*\), and (5) gives \(J\le A_*K D_P\), with the explicit uniform bound
\[
  D_P=4(1+\lfloor\log_3(8P)\rfloor)
                    \max_{1\le v\le2P}\tau(v^2)=P^{o(1)}.
\]
It is enough that \(R_*>4\sqrt{a A_*K D_P/S}\). With \(P=n^8\) the right side is \(n^{-7/2+o(1)}\sqrt{A_*K}\). A truthful positive bit has \(R_*=A_*\), so \(A_*>16aK D_P/S=K n^{-7+o(1)}\) suffices. An approximately reported ordinate can instead be expanded to its uncertainty interval; its length contributes to \(K\). For constant recall, intervals with at most \(n^{7-\epsilon}\) candidates satisfy the test for every fixed \(\epsilon>0\) and sufficiently large \(n\). Multiple true points, ties and correlations between indices require no independence assumption.

A positive certificate that a small proposed set contains a true half-ordinate could therefore support this decoder. An unspecified one-bit statistic, or an existence bit for a half of all possible ordinates, carries no such guarantee from (6). If the query model instead provides exact subset-existence and permits repeated calls on the same form, binary subdivision isolates one half-ordinate in \(O(\log r)\) calls whenever one exists. On arbitrary scales a preliminary query on the full range can report an empty set. Either version must charge the cost of answering its queries. The known axial point has \(t=0\) and is excluded in every query.

For a randomized supplier, on a fixed input the sufficient inequality must hold on the lists actually produced. If a fresh whole trial has expected cost \(W_N\), including all queries, scale choices and decoding, and satisfies it with probability at least \(\pi_N>0\), independent renewal costs at most \(W_N/\pi_N\) in expectation. The construction gives the deterministic point-existence result, the finite decoding test and its polynomial overhead. A uniform bound \(W_N/\pi_N\le\exp(O(n^{1/4}(\log n)^{3/4}))\) for a public observation procedure remains an additional hypothesis.
