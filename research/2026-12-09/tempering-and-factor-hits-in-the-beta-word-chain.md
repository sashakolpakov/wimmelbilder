# Factor hits in a tempered beta Gibbs chain

Let \(N=pq\) be a product of distinct primes with \(6/5\le q/p\le2\). Use the integer domain \(2\le x,y<N,\ xy\ge N\), either with both orientations or with \(x\le y\). Write \(\pi_E(x,y)=(N/(xy))^E/Z_E\) for its normalized probability law at exponent \(E\ge0\). The estimates below are uniform for sufficiently large \(N\). They concern a sampler using the [beta representation of the two coordinate powers](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md).

In simulated tempering let the stationary law be \(\Pi(i,z)=w_i\pi_{E_i}(z)\) on a finite set of labels and words \(z=(x,y)\). Assume the transition is reversible. A label move can change the label arbitrarily while keeping the word. At positive exponents a word move uses one sweep of the beta Gibbs update defined below. It is enough that the within-label off-diagonal transitions be dominated by that update. At labels \(E_i\le\sqrt N\) the low-exponent proof also permits any word kernel preserving \(\pi_{E_i}\), or domination by such a kernel. Assume a label with \(E_0=0\) and weight \(w_0>0\). Start there with a uniform legal word. Sampling two uniform box coordinates and rejecting failures of the guard and the order condition has constant expected trial count.

Put \(d=N^{-1/4}/\sqrt{\log N}\). After \(t\) elementary transitions the probability of finding a proper factor by testing either sampled coordinate, including by taking its gcd with \(N\), is at most
\[
                 C d + C\,t d/w_0 .                                      \tag{1}
\]
In particular, for \(w_0\) inverse polynomial in \(\log N\), achieving constant success this way requires \(\Omega(w_0N^{1/4}\sqrt{\log N})\) updates. The initialization uses no factor information. The observable used to prove (1) may depend on \(p,q\). Swapping the two operands freely on the two-orientation domain preserves the symmetric observable used for (1). The output test covers words actually visited. A factor found from an internal integer-support query, a proposal transcript, a new jump that changes both the word and the temperature, or arithmetic postprocessing of several words has a different interface.

## Angular motion and weight at the true angles

Write \(u(z)=\log(y/x)\), and let \(v=\log(q/p)\). On the ordered half use the tent \(f(u)=(1-|u-v|/d)_+\). For first hitting on the full box use the maximum of that tent and its reflection about zero. It equals one at every true pair, takes values in \([0,1]\), and has Lipschitz constant \(1/d\).

For \(E>0\), one Gibbs sweep first draws \(s=u(z)+\xi\) where \(\xi\) has density proportional to \(\operatorname{sech}^{2E}(\xi/2)\), independently of \(z\). It then draws a legal word \(z'\) with mass proportional to
\[
                 (e^{s/2}x'+e^{-s/2}y')^{-2E}.
\]
Indeed \(e^{s/2}x+e^{-s/2}y=2\sqrt{xy}\cosh((s-u(z))/2)\). At stationarity the old and new words are independent conditional on \(s\) with the same law. For the Dirichlet energy \(\mathcal E_E(f)=\tfrac12\mathbb E[(f(u(z'))-f(u(z)))^2]\), this gives
\[
 \mathcal E_E(f)=\mathbb E\operatorname{Var}(f(u(z))\mid s)
 \le \mathbb E (f(u(z))-f(s))^2.                                      \tag{2}
\]
The noise satisfies \(\Pr(|\xi|\ge h)\le\operatorname{sech}^{2E}(h/2)\) for \(h\ge0\). Translate the density integral on each tail and use \(\cosh((a+b)/2)\ge\cosh(a/2)\cosh(b/2)\) for \(a,b\ge0\). Since \(\log\cosh(h/2)\ge c\min(h^2,h)\), for \(E\ge1\) the first three absolute moments are \(O_j(E^{-j/2})\), \(1\le j\le3\).

Here are two estimates on \(\pi_E\) for wedges \(|u-u_*|\le w\), with \(u_*=\pm v\), \(0\le w\le1\). Define \(I_E=\int_N^{N^2}(N/n)^E\,dn\).

1. For \(0\le E\le\sqrt N\), their probability is \(O(w+N^{-1/2})\), and \(Z_E\ge cI_E\). Both coordinates of a site in either wedge are at least \(c\sqrt N\). On its unit square extending upward in both coordinates the weight changes by at most a constant factor. The angle widens by \(O(N^{-1/2})\); the product remains in \([N,N^2]\). Summing over these disjoint squares and using \(dx\,dy=\tfrac12\,dn\,du\) bounds the wedge mass by \(C(w+N^{-1/2})I_E\). For the denominator integrate over \(1/5\le u\le3/10,\ N\le n\le N^2/16\). Rounding both coordinates upward gives legal sites in either domain, the weight changes by a constant factor, and each preimage has area at most one. By monotonicity in \(n\) this product interval carries a constant fraction of \(I_E\).
2. For \(\sqrt N\le E\le d^{-3}\), the wedge probability is at most
\[
              C\frac{E}{N\log N}(1+w\sqrt N).                          \tag{3}
\]
For products in \([N,N+h]\) with \(h\le N\), \(x=\sqrt{n e^{-u}}\) ranges over an interval of length \(O(w\sqrt N+h/\sqrt N)\); at each \(x\) there are at most \(1+Ch/\sqrt N\) legal values of \(y\). On the product shell from \(N+(j-1)N/E\) to \(\min(2N,N+jN/E)\), the weight is at most \(e^{-(j-1)/2}\). Taking \(h\le jN/E\), the cumulative count is \(O((1+w\sqrt N)(1+j)^2)\). The geometric sum and the tail \(N^2 2^{-E}\) give total wedge mass \(O(1+w\sqrt N)\).

   For the denominator use every integer row \(2\le x\le N/(2E)\). In \([N/x,(N+N/E)/x]\) there are at least \(\lfloor N/(xE)\rfloor\ge N/(2xE)\) integer \(y\). They are legal on the ordered half as well, and each weight is at least \(e^{-1}\). Here \(d^{-3}=N^{3/4}(\log N)^{3/2}\), so \(\log(N/E)\ge c\log N\) throughout the specified range for sufficiently large \(N\). The row sum gives \(Z_E\ge c (N/E)\log N\).

## A uniform bound for one update

At low exponents, the first wedge bound gives \(\mathcal E_E(f)\le2\mathbb E_{\pi_E}f^2=O(d)\), even for an arbitrary stationary word update at that label. At \(E\ge d^{-3}\), (2) gives \(\mathcal E_E(f)=O(1/(E d^2))=O(d)\).

In the intermediate range in (3), restrict first to \(|\xi|\le1/2\). A change in the tent requires \(u(z)\) in a wedge of width \(d+|\xi|\); the reflected tent uses at most two wedges. The squared difference is at most \(\min(1,\xi^2/d^2)\). Independence of \(\xi\) and \(u(z)\), (3) and the moment bounds give
\[
 \mathcal E_E(f)\le \frac{C}{\log N}\left[
       \frac{1+d\sqrt N}{Nd^2}
       +\frac1{\sqrt N}\min\{\sqrt E,1/(d^2\sqrt E)\}\right]
       + C e^{-cE}.
\]
For the term involving \(|\xi|\), use both \(\mathbb E|\xi|\) and \(d^{-2}\mathbb E|\xi|^3\). The displayed minimum is at most \(1/d\), giving \(O(d)\) also here. Temperature-only moves contribute zero. Thus \(\mathcal E_\Pi(f)\le C d\) without any restriction on adjacency of the temperature levels.

## First visits and gcds

Let \(A=\{f\le1/4\}\) and \(B=\{f\ge3/4\}\), across all labels. The stationary probability that a step starts an excursion from \(A\) hitting \(B\) before returning to \(A\) is \(\operatorname{cap}(A,B)\). For completeness the equilibrium potential takes boundary values zero on \(A\), one on \(B\), and is harmonic elsewhere, where it gives the probability of hitting \(B\) before \(A\). Components meeting neither set may be assigned zero. Summation by parts for the reversible transition identifies its Dirichlet energy with the stated stationary excursion probability. Subtracting this potential from any function with the same boundary values leaves zero cross energy, by harmonicity. Using \(\min(1,\max(0,2f-1/2))\) as that test therefore gives \(\operatorname{cap}(A,B)\le4\mathcal E_\Pi(f)\).

On a stationary trajectory starting in \(A\) and hitting \(B\) by time \(t\), the last visit to \(A\) before the first \(B\) starts such an excursion. A union bound over the \(t\) possible starting times gives probability at most \(t\,\operatorname{cap}(A,B)\) for this joint event. The specified initial law is dominated by \(\Pi/w_0\) and has probability \(O(d)\) outside \(A\) by the low-exponent wedge estimate. This proves (1) for visits to a true pair.

A false word can also reveal \(p\) or \(q\) by a gcd. For every fixed \(\eta>0\), uniformly in \(E\), the stationary probability of a false word with \(\gcd(xy,N)>1\) at that label is \(O_\eta(N^{-1/2+\eta})\). There are at most \(\tau(n)\le C_\eta N^\eta\) words with product \(n\le N^2\). The elementary divisor bound follows by taking \(\tau(n)\ll_\eta n^{\eta/2}\): for every sufficiently large prime \(\ell\), \(j+1\le2^j\le\ell^{\eta j/2}\); the finitely many smaller primes contribute bounded suprema of \((j+1)/\ell^{\eta j/2}\). A false product sharing \(p\) has the form \(N+jp\), \(j\ge1\). Monotonicity bounds the sum of its power weights over these product values by \(I_E/p\). The corresponding sum for \(q\) is at most \(I_E/q\).

We have \(Z_E\ge c I_E\) at every exponent. The low-exponent proof gives this through \(\sqrt N\). For \(\sqrt N\le E\le N\), take \(x=2,\ y=\lceil N/2\rceil+j\), \(0\le j\le\lfloor N/(4E)\rfloor\). Each site has weight at least \(e^{-3/2}\), and \(I_E\le N/(E-1)\). For \(E>N\) a true site contributes one and \(I_E\le2\). This proves the false-gcd probability bound. Charge that probability at time zero to the zero-exponent law directly and at the next \(t\) times to \(\Pi/w_0\). Choosing any fixed \(\eta<1/4\) absorbs these extra probabilities in (1).

## Mixing and replica exchange

On the full two-orientation box, use the single tent at \(+v\). At a label \(E_{\rm hi}\ge160N\operatorname{bitlen}(N)\) the swapped true words each have probability at least \(1/3\), by the bound \(N^2\exp(-E_{\rm hi}/(2N))\) on false mass. They have tent values zero and one for sufficiently large \(N\). The test therefore has variance at least \(w_{\rm hi}/9\) under simulated tempering and gives a spectral-gap upper bound \(C d/w_{\rm hi}\). If free operand swaps are added, use the symmetric tent: on either domain its conditional mean is bounded below by a constant at the high level and is \(O(d)\) at level zero, giving a gap bound \(C d/(w_0w_{\rm hi})\).

In a reversible random-scan replica-exchange chain with independent stationary word laws at each label, use the sum of the single tents over replicas. Replica permutations preserve it, and the high replica alone gives variance at least \(1/9\) on the full box. If one local update is chosen with state-independent probabilities of total at most one, its Dirichlet energy is \(O(d)\) per elementary step. The same comparison holds under domination by such update probabilities. This yields gap at most \(Cd\) for this replica scheme, with no free per-word orientation swap in the single-tent comparison. A simultaneous sweep must charge its local updates. The first-visit result (1) uses the specified single-replica initialization; it gives no such guarantee for a vector of replicas initialized outside its product stationary law.

The lower bounds apply to the stated chains and their sampled-word outputs on balanced distinct semiprimes. They do not decide the cost of integrating the beta mixture directly, using other nonlocal word updates, or recovering a factor from additional arithmetic observations.
