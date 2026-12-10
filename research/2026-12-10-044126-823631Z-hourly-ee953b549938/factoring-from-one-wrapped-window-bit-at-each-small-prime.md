# Factoring from one wrapped-window bit at each small prime

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\rho=1-1/B\). Write \(X=G-B\) for a positive geometric wait \(G\) of mean \(B\), and \(U=[X]_n\) for its least nonnegative first residue. For an odd prime \(m\nmid n\) put \(w=2m,\ A=[U]_2,\ Y=[X-B]_m\). The only requested conditioning window at this modulus is
\[
                    I_m=(n-1,0,\ldots,2m-2).
\]
A fresh record returns one sign, \((-1)^A f_m(Y+z)\), from the conditional law given \(U\in I_m\). Here \(z\bmod m\) is a fresh known uniform dither independent of the conditional draw, and \(f_m(s)=2{\bf1}_{\{[s]_m<\lfloor m/2\rfloor\}}-1\). The receiver can supply the dither itself.

**Theorem.** A nonadaptive menu of \(O(L)\) such primes \(m=O(L^2)\) on the original \(n\) suffices for verified complete factorization with polynomial expected arithmetic and polynomially many fresh sign observations. The proof prices the phase calibration directly using ordinary centered waits. The result uses a family of second moduli; at a single fixed modulus the seam comparison recovers the single residue \(B\bmod m\). [Two small residues and the one-site seam](two-small-residues-on-a-conditioned-geometric-window.md#what-an-extra-canonical-seam-can-disclose)

## The menu and its threshold guard

Test primality first and put \(y=128(L+1)^2\). For \(\sqrt n\le2y\), trial division already completes the task in polynomial time. Otherwise an odd composite with least prime divisor \(p\) has \(\tau=n-B\ge n/p\ge\sqrt n>2y\). Sieve through \(y\) and take \(L+1\) different odd primes coprime to \(n\). The central binomial coefficient \(\binom{y}{y/2}\ge 2^y/(y+1)\) has each of its prime-power contributions at most \(y\), since the factorial valuation formula contributes at most one per power of each prime. Thus \(\pi(y)\ge(y-\log_2(y+1))/\log_2 y>2L+2\). Discarding 2 and at most \(L\) prime divisors of \(n\) leaves enough primes. Their product exceeds \(n\).

## A calibratable mean on one physical window

Use \(e(x)=\exp(2\pi i x)\), \(e_m(x)=e(x/m)\). At site \(u\), \(q(u)={\bf1}_{\{u>\tau\}}\), its weight is proportional to \(\rho^{[u+B-1]_n}\), and \(Y=[u-B-nq(u)+nT]_m\), where \(T\) is independent of the site and has mass \((1-\rho^n)(\rho^n)^k\) at \(k\ge0\). These identities follow by summing the waits in one residue class modulo \(n\). [Fixed-residue geometric law](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

Index the window by \(j=0,\ldots,w-1\) in its indicated order. The exponents of \(\rho\) are \(B-2+j\) since \(\tau\ge w\). Thus \(j\) has probability \(a_j=a_0\rho^j\), \(a_0=(1-\rho)/(1-\rho^w)\ge1/w\). Throughout the window \(Y=[j-1-B+nT]_m\). For \(j\ge1\) the first parity is \([j-1]_2\); at \(j=0\) it is \([n-1]_2=0\). Writing \(\alpha=1/2+1/m\), this single change of first parity gives
\[
 \begin{split}
 -e_m(1)\,\mathbb E[(-1)^A e_m(Y)\mid U\in I_m]
   &=e_m(-B)\,\Gamma_m,\\
 \Gamma_m&=\mathbb E e_m(nT)\,(A_w-2a_0),\qquad
 A_w=\sum_{j=0}^{w-1}a_j e(\alpha j).
 \end{split}
\]
The signal has an explicit lower bound. Since \(\alpha w\) is integral,
\[
 \frac{A_w}{a_0}=\frac{1-\rho^w}{1-\rho e(\alpha)},\qquad
 |1-\rho e(\alpha)|^2\ge1-\rho+\rho^2\ge3/4.
\]
Here \(\Re e(\alpha)\le1/2\) for every odd \(m\ge3\). Also \(|\mathbb E e_m(nT)|\ge(1-e^{-1})/(1+e^{-1})\), since \(\rho^n\le e^{-1}\). Consequently \(|\Gamma_m|\ge(2-2/\sqrt3)\tanh(1/2)/w>1/(3w)\).

Both required complex means have bounded estimators. For the physical one, multiply the reported sign by \(e_m(-z)\) and divide by the known coefficient
\[
 \widehat f_m(1)=m^{-1}\sum_{s\bmod m}f_m(s)e_m(-s),
 \qquad |\widehat f_m(1)|=\frac{1}{m\sin(\pi/(2m))}\ge\frac2\pi .
\]
Averaging the dither gives \((-1)^A e_m(Y)\) conditional on \(A,Y\). Include the multiplier \(-e_m(1)\) to estimate the left side above.

For \(\Gamma_m\), independently generate two excesses \(D,D'\) with \(\Pr(D\ge d)=\rho^d\) for \(d\ge0\). Each is obtained by drawing two ordinary independent centered waits until their difference is nonnegative, at expected polynomial bit cost. Put \(J=[D]_w\) and \(T'=\lfloor D'/n\rfloor\); these independent variables have the required \(a_j\) and \(T\) laws. The public computation
\[
      e_m(nT')\left(e(\alpha J)-2{\bf1}_{\{J=0\}}\right)
\]
has modulus one and mean \(\Gamma_m\). This calibration uses no conditional records and remains valid for each fixed \(n\). [Exact geometric excess](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw) · [Ordinary centered wait sampler](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint)

## Recovery and verification

The \(m\) possible means \(e_m(-b)\Gamma_m\), \(0\le b<m\), are separated by at least \(4/(3mw)\). Estimate the physical and calibration means in complex absolute error \(1/(20mw)\) each, then select the nearest rotated calibration mean. With \(O(m^4\log(2L))\) samples of each kind, Hoeffding's bound on the two real coordinates gives error probability at most \(1/[20(L+1)]\); here \(w=2m\). The remaining margin permits root-of-unity evaluations and comparisons to absolute error \(O(1/(mw))\) with a sufficiently small constant. Enumerating the \(m\) rotations costs polynomial bit work.

CRT reconstruction from the recovered residues yields \(B\) with probability at least \(19/20\). Discard representatives outside \([1,n-1]\). Use a capped standard squaring-chain factorization with the candidate totient as exponent, verify primality of all leaves and their product, and restart on failure. A correct totient gives constant probability of verified completion per batch. Arithmetic and external sign counts are polynomial even on an incorrect batch. The input modulus, first parity, half-interval test and window rule stay fixed throughout the menu. [Verified completion from a candidate totient](factoring-from-parity-conditioned-on-a-first-residue.md#verifying-and-restarting)
