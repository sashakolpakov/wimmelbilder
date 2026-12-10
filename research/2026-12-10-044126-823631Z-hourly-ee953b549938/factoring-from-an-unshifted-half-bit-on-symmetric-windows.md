# Factoring from an unshifted half-bit on symmetric windows

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\rho=1-1/B\). Let \(X=G-B\), where \(G\) is a positive geometric wait of mean \(B\). Write \(U=[X]_n\) for its least nonnegative first residue. At an odd prime \(m=2h+1\) coprime to \(n\), condition on the single window \(I_m=[-m,m-1]\bmod n\). Put \(A=[U]_2,\ Y=[X-B]_m\), and let \(H_m(v)\) equal \(+1\) if \([-v]_m\le h\) and \(-1\) otherwise. Each fresh conditional record returns precisely
\[
                              (-1)^A H_m(hY).
\]
The test on the right is a fixed lower-half comparison at slope \(-h\bmod m\). All choices are made before any outcomes arrive.

**Theorem.** On every odd input, a menu of \(O(L)\) primes \(m=O(L^2)\) suffices for verified complete factorization in expected polynomial work, counting each of the indicated sign records as one call. Each prime uses a single fixed threshold and width. Independent ordinary centered geometric waits supply all numerical calibrations. The earlier one-site wrapped-window receiver uses a fresh reported shift to recover a complex mean; the symmetric window here yields a real mean with at most two candidate residues per prime. [Receiver for a one-site wrap](factoring-from-one-wrapped-window-bit-at-each-small-prime.md)

## The conditional law and its two monotone arcs

Take \(y=128(L+1)^2\). Test primality, and if \(\sqrt n\le100y\), use trial division. Otherwise \(B\ge\sqrt n>100y\), because \(\varphi(p^a)\ge p^{a/2}\) at every odd prime power. For composite \(n\), its least prime divisor \(p\le\sqrt n\) gives \(\tau=n-B\ge n/p\ge\sqrt n\). These two guards apply simultaneously to all \(m\le y\).

Write \(x\in[-m,m-1]\) for the signed representative of \(U\). The first admissible positive wait with this first residue is \(B+x\). Hence the conditional \(x\)-weights are proportional to \(\rho^{x+m}\), and \(Y=[x-B+nT]_m\), where \(T\) is independent with \(\Pr(T=k)=(1-\rho^n)(\rho^n)^k\) for \(k\ge0\). The two representatives of \(j=[x]_m\) are \(j-m,j\), so \(j\) has probabilities
\[
                 \pi_j=\frac{(1-\rho)\rho^j}{1-\rho^m},
                 \qquad 0\le j<m .
\]
Since \(m,n\) are odd, \(j-m+n\) and \(j\) have the same parity. Thus \((-1)^A=(-1)^j=H_m(hj)\). In fact \(h(2i)\equiv-i\) and \(h(2i+1)\equiv h-i\bmod m\). [Geometric conditional on a written first residue](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

Put \(V=[hj]_m,\ d=[hn]_m\). The mean of the reported sign is \(F([-hB]_m)\), for the real function
\[
   K(s)=\mathbb E_V[H_m(V)H_m(V+s)],\qquad
   F(s)=\mathbb E_T K(s+dT).
\]
Every site of \(V\) has probability between \((1-\epsilon)/m\) and \((1+\epsilon)/m\) with \(\epsilon=1/25\). Indeed multiplication by \(h\) permutes the sites, and the maximum-to-minimum ratio is \(\rho^{-(m-1)}\le\exp(2m/B)<1.021\).

With uniform \(V\), the same correlation is \(1-4\|s\|_m/m\), where \(\|s\|_m\) is distance to zero. The negative sites comprise one interval of length \(h\), whose symmetric difference with its translate has \(2\|s\|_m\) sites. Advancing \(s\) by one changes exactly two summands of \(K(s)\), each by \(+2\) or \(-2\) before weighting. Wherever the uniform correlation changes by \(+4/m\) or \(-4/m\), both changes have that sign. On those edges the weighted difference has the same sign and magnitude at least \(4(1-\epsilon)/m\). Every edge, including the antipodal edge \(h\to h+1\), has weighted magnitude at most \(4(1+\epsilon)/m\).

The atom \(T=0\) has mass \(1-q\), where \(q=\rho^n\le e^{-1}\). On each of the integer arcs \([0,h]\) and \([h+1,2h]\), it controls the sign of every successive difference of \(F\), even if all other contributions oppose it. The magnitude there is at least
\[
             \frac4m\big((1-q)(1-\epsilon)-q(1+\epsilon)\big)
                   \ge \frac4m(1-2/e-\epsilon)>\frac{4}{5m}.
\]
The two arcs are disjoint and cover the entire residue grid. No lower bound on the edge joining them is needed. For the alternate lower half \(f_m(v)=2{\bf1}_{\{[v]_m<h\}}-1\), the literal sign \((-1)^A f_m(hY)\) has mean \(-F([-hB+1]_m)\), since \(f_m(v)=-H_m(v+1)\). The same two arcs and inversion apply with this known change of parameter.

## Obtaining the lists from one bit

Sample \(J=[D]_m,\ T'=\lfloor D'/n\rfloor\) from independent geometric excesses \(D,D'\) having tail \(\rho^t\) at integers \(t\ge0\). Each excess is obtained by drawing independent ordinary centered waits until their difference is nonnegative; the accepted difference has precisely this law. Then \(J,T'\) have the required independent laws. One such pair gives simultaneous bounded scores \(H_m(hJ)H_m(hJ+s+dT')\) for all \(m\) proposed arguments \(s\), with expectations \(F(s)\). It costs polynomial work to evaluate all scores. [Exact excesses from ordinary centered waits](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

Estimate each \(F(s)\) and the single physical mean to error \(1/(20m)\). For any menu of \(k_0\) primes, \(O(m^2\log(2mk_0))\) fresh records of each kind at each prime suffice, with failure probability at most \(1/(20k_0)\) there by Hoeffding and a union bound. Dependence of scores at different \(s\) on the same synthetic pair is harmless. Retain all \(s\) whose estimated mean is within \(1/(5m)\) of the physical estimate. On success the true argument survives; all retained true means lie within \(3/(10m)\) of the physical mean. Two candidates on the same arc would differ by at least \(4/(5m)\), which is impossible. Converting \(s\) back to \(b=B\bmod m\) uses the inverse of \(h\) and yields a list of size at most two. Abort a batch immediately if any list has size zero or greater than two. The computed scores are signs and their empirical means are rational.

## Resolving the lists on the original input

Take \(k_0=4L+4\) different odd primes \(m\le y\) coprime to \(n\). There are enough: \(\binom{y}{y/2}\ge2^y/(y+1)\), and the contribution of each prime to this coefficient is at most \(y\) by the factorial valuation formula. Hence \(\pi(y)\ge (y-\log_2(y+1))/\log_2 y>5L+5\). Discard 2 and the at most \(L\) prime divisors of \(n\). The product \(M\) of the selected primes exceeds \(100n^4\); its bit length is \(O(L\log(2L))\).

Repeat any singleton in its local list. At each prime form the monic quadratic whose roots are the two listed residues, with repetition allowed. Combine coefficients by CRT to obtain \(P(Z)=Z^2+c_1Z+c_0\) over the integers, choosing \(0\le c_i<M\). Whenever every local list contains its true residue, \(P(B)\equiv0\bmod M\).

Use the rank-three integer lattice of coefficients of \(M,MZ,P(Z)\) scaled in degrees \(0,1,2\) by \(1,n,n^2\). Its determinant is \(M^2n^3\). Polynomial-time LLL reduction gives a nonzero vector of length at most \(\sqrt2\,M^{2/3}n\), encoding an integer polynomial \(Q\) of degree at most two. On the good event \(M\mid Q(B)\), and by Cauchy–Schwarz and \(B<n\),
\[
                 |Q(B)|\le\sqrt6\,M^{2/3}n<M.
\]
Thus \(Q(B)=0\) as an integer. List its at most two integer roots in \([1,n-1]\) by the linear or quadratic formula with exact square testing. Every step also terminates on incorrect local lists, including when \(Q\) is constant. [Lenstra, Lenstra and Lovász, basis reduction in section 1](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Apply the capped group-order squaring ladder to each candidate totient, check primality of the output factors and their product, and restart on failure. All local lists are correct together with probability at least \(19/20\); the true totient then gives a constant probability of verified completion. This bounds the expected number of batches. The procedure never enumerates choices of one sign or one residue at each prime. The symmetric-window calculation and three-dimensional reconstruction arose in discussion of the wrapped-window receiver. [Verified completion from a totient candidate](factoring-from-parity-conditioned-on-a-first-residue.md#verifying-and-restarting)
