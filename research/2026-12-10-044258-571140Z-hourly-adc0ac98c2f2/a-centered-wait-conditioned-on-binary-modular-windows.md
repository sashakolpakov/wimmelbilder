# A centered wait conditioned on binary modular windows

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(\rho=1-1/B\), \(L=\lceil\log_2(2n)\rceil\), and \(X=G-B\) for a positive geometric wait \(G\) of mean \(B\). Write \([x]_a\) for the least nonnegative residue. The first window is given by integers \(\ell,W\) with \(1\le W\le n\) and the supplied promise
\[
                  [\ell,\ell+W-1]\subseteq[1-B,n-B].                 \tag{1}
\]
Condition on \([X-\ell]_n<W\). The indicated lift gives exactly the allowed integers \(X=\ell+r+nt\), \(0\le r<W,\ t\ge0\), with relative weights \(\rho^{r+nt}\). For example the symmetric window has \(\ell=-m,\ W=2m\) when \(m<\min(B,n-B)\). The algorithms below return the **entire integer \(X\)** after imposing further conditions on this same wait. They detect empty support.

* For \([X]_M\) in an explicitly listed set of \(s\) distinct residues, an elementary sampler costs \(s(1+W/B)\operatorname{poly}(L,\log(2M),\log(2s))\) expected bit work. Both \(W\) and \(M\) are binary. The procedure uses Euclidean floor sums and independent geometric excesses.
* For any fixed number \(d\) of written modular interval tests \([a_iX+b_i]_{M_i}\in I_i\), with binary endpoints, moduli and arbitrary integer slopes, the expected bit work is polynomial in the total input length. The constants and polynomial degree may depend on \(d\). This includes prescribed outcomes of the tests and, for fixed \(d\), Boolean combinations of them.

Both cost bounds hold however small the positive conditioning probability. The physical lift (1) identifies the lower end of the permitted waits. The tests in the second assertion have public coefficients; an observation involving a further unknown translate by \(B\) has a different contract. [Symmetric-window conditioning and charged anchors](modular-coincidences-on-a-symmetric-window-of-centered-waits.md)

## Sparse prescribed residues

Take \(s\ge1\), treating an empty list immediately as infeasible. At row \(t\), a target \(v\) admits offsets \(r=[v-\ell-nt]_M+kM\) in \([0,W)\). Their number is at most \(C=\lceil W/M\rceil\). All admissions repeat with period \(T=M/\gcd(n,M)\) in \(t\). If \(W\ge M\), the first feasible row \(t_0\) is zero. Otherwise count the feasible rows of each target up to a written endpoint by summing
\[
 {\bf1}_{\{[z_t]_M<W\}}=
 \left\lfloor z_t/M\right\rfloor-\left\lfloor(z_t-W)/M\right\rfloor,
 \qquad z_t=v-\ell-nt .
\]
Two Euclidean floor sums give the count in polynomial bit work. Test one complete period, then find the first row with a positive cumulative count by bisection and take the minimum over feasible targets. If all counts vanish, the event is empty. At \(t_0\) compute \(r_*\), the least feasible offset over all targets. [Euclidean floor sums](exact-translation-extrema-for-a-modular-rotation.md)

Write \(q=\rho^n\le e^{-1}\). Use fresh independent excesses \(D\) with \(\Pr(D\ge u)=\rho^u\) at integers \(u\ge0\). They come from two independent ordinary centered waits by retaining their difference when it is nonnegative, with mean at most two attempts. Thus these comparisons and \(\lfloor D/n\rfloor\) cost polynomial expected bit work. [Centered wait sampler](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint) · [Exact excess law](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

Choose the first or later row branch fairly. The first branch proposes \(t=t_0\); the later branch proposes \(t=t_0+1+\lfloor D/n\rfloor\). Independently choose a uniform target and a uniform rank from \(0,\ldots,C-1\). Form the offset at this row from that rank and reject an offset outside \([0,W)\). On the first branch keep with probability \((1-q)\rho^{r-r_*}\). On the later branch keep with probability \(\rho^{n+r-r_*}\). These are fresh excess comparisons, including \(D<n\) for the first factor \(1-q\). The first exponent is nonnegative and the later exponent is positive because \(r_*<W\le n\). Upon retention return \(\ell+r+nt\); otherwise restart.

Each feasible integer has a unique target and rank. Its retained mass is
\[
            \frac{1-q}{2sC}\,\rho^{r-r_*}\,q^{t-t_0}.
\]
If \(W<M\), the minimizing offset alone on the first branch gives success probability at least \((1-q)/(2s)\). If \(W\ge M\), the minimizing target has \(C_0\ge C/2\) ranks at \(t_0\), beginning at \(r_*\). At least \(\min(C_0,1+\lfloor B/M\rfloor)\) have relative weight at least \(\rho^B\ge1/4\). Since \(C\le2W/M\), the overall success probability is \(\Omega(\min(1,B/W)/s)\). Counting the cost of a trial before drawing its randomness gives the first invoice, including preparation. The elementary bound \(B\ge n/(L+1)\) also gives \(1+W/B=O(L)\): order the distinct prime divisors as \(p_1<\cdots<p_k\), then \(p_i\ge i+1\) and \(\prod p_i/(p_i-1)\le k+1\le L+1\). A single prescribed tuple at several moduli can first be checked for consistency and combined by generalized CRT.

## Conditioning by counting near the least supported integer

Here is the general procedure behind the second assertion. Suppose we can determine emptiness or the least supported integer \(x_*\), test membership of an integer, and count supported integers in a written bounded interval. Include the running time of those operations in the invoice. Once \(x_*\) is known, an integer \(x_*+y\) in the support has target weight proportional to \(\rho^y\) for \(y\ge0\); the possibly very small common factor from \(x_*\) cancels.

Set \(\beta=n/(L+1)\) and \(X_0=64(L+1)^4\). By trial division through \(X_0\), form the integer \(B_0=n\prod_{p\mid n,\,p\le X_0}(1-1/p)\), taking the exact totient if the complete factorization is found. Then
\[
  B\le B_0\le n,\qquad B_0-B\le nL/X_0,\qquad
  (B_0-B)/B\le 1/(64(L+1)^2).
\]
The difference bound sums \(1/p\) over the remaining prime bases. Write \(\rho_0=1-1/B_0\), \(J=4L\). For \(j=0,\ldots,J-1\) count the feasible integers with \(jB_0\le y<(j+1)B_0\), obtaining \(N_j\). Give this band envelope mass \(N_j\rho_0^{jB_0}\). Give all integers \(y\ge JB_0\) envelope masses \(\rho_0^y\), of total \(B_0\rho_0^{JB_0}\le n e^{-J}<1/2\). The early envelope mass is at least one because \(y=0\) is feasible.

Select a band or the tail proportional to its envelope mass. In an early band choose a uniform supported rank and unrank by binary search on prefix counts. Put \(a=jB_0\) and keep with probability
\[
                       \rho^{\,y-a}(\rho/\rho_0)^a.                   \tag{2}
\]
In the tail draw \(y=JB_0+D_0\) for a public geometric excess of ratio \(\rho_0\); check feasibility and, if feasible, keep with probability \((\rho/\rho_0)^y\). Accepted sites have exactly their target weights. In (2) the first factor is at least \(\rho^{2B}\ge1/16\), since \(B_0<2B\). For the second, \(\log(\rho_0/\rho)\le (B_0-B)/(B(B-1))\) and \(a\le4LB_0\); the resulting exponent is less than one. The early bands therefore have acceptance at least \(1/(16e)\), and the full trial succeeds with probability bounded below by an absolute constant.

## Exact probability comparisons

Public envelope selection takes polynomial expected bit work. The \(O(L)\) masses use binary powering with \(O(L)\) guard bits beyond a requested absolute precision, including the factors \(N_j\le B_0\le n\) and their sum. The normalizer is at least one. Comparing a fresh uniform to their normalized partial sums needs \(k\) extra bits with probability \(O(L2^{-k})\) after fixed guards. In the tail, a geometric excess of the known mean parameter \(B_0\) can for instance be drawn from \(\Pr(D_0\ge b)=\rho_0^b\) by doubling and binary search on one uniform tape. Geometric tails in \(b/n\) and the bound \(O(R2^{-k})\) for closeness of that tape to any of the first \(R\) thresholds give polynomial expected bit cost (one can use \(R=\lceil n(1+k)\rceil\) at precision \(k\)). The first factor of (2) is an ordinary excess comparison.

For clarity, the second factor needs no inverse probability for a small envelope site. For \(a\ge0\), the function \(f_a(b)=((1-1/b)/\rho_0)^a\) on \([\max(2,\beta),B_0]\) takes values in \([0,1]\) and has derivative bounded by \(2a/\max(2,\beta)^2\), including \(a=0\). Use one fresh uniform threshold. After trial division through cutoff \(S\ge X_0\), the partial totient bounds \(b\) in an interval of width \(nL/S\) containing \(B\), intersected with this fixed interval. Enclose \(f_a\) at its endpoints with absolute rounding error at most \(1/S\). Binary powering on \([0,1]\) needs \(O(\log(2+a)+\log(2S)+L)\) precision bits for this purpose. The probability of reaching the next doubled cutoff, for fixed \(a\), is at most
\[
                  O\!\left(\frac{1+(a/n)L(L+1)^2}{S}\right).
\]
Stop refining the prime cutoff at \(\lceil\sqrt n\rceil\), where the factors, including any remaining prime cofactor, give the exact \(B\). Finish any undecided comparison by finer powering; the fixed threshold then has a geometric excess precision tail under the original uniform tape. Each cutoff costs \(S\operatorname{poly}(L,\log(2+a))\), giving total expected comparison cost \((1+a/n)\operatorname{poly}(L,\log(2+a))\). The fresh tape is independent of the proposed site. Early \(a=O(Ln)\), and in the tail \(a=JB_0+D_0\) with \(\Pr(D_0\ge kn)\le e^{-k}\); all required weighted logarithmic moments are polynomial. This pays (2), tail queries and restarts at arbitrary binary moduli. [Partial-totient comparisons with one uniform threshold](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)

## Fixed-dimensional modular predicates

For \(d\) additional affine residues use the period \(P=\operatorname{lcm}(n,M_1,\ldots,M_d)\), of polynomial bit length even if its value is very large. On the ray \(x\ge\ell\), the physical first-window condition is the public test \([x-\ell]_n<W\). Count in \([\ell,\ell+P-1]\) to decide emptiness, then locate \(x_*\) by binary search with the same counts. For any later bounded window \([A,B']\) use a variable \(x\) in that interval and one quotient variable per modular test, including the first. An ordinary interval condition becomes
\[
     l_i\le a_ix+b_i-M_i z_i\le u_i,\qquad
                        0\le l_i\le u_i<M_i .
\]
Every qualifying \(x\) determines a unique quotient for each test, including for negative slopes. A clipped box is consequently a bounded rational polytope of dimension \(d+2\), and its integer-point count is the desired count of integers \(x\). Fixed-dimensional exact lattice-point counting has polynomial bit cost. Split cyclic intervals, complements or Boolean combinations into disjoint cases by the truth values and their ordinary residue intervals. The number of cases is bounded in terms of \(d\) for one interval per test. Membership and all intermediate endpoint sizes have polynomial bit costs, including in the geometric tail. This proves the stated expected bound and gives the full integer at simultaneous written observations of one record. [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)
