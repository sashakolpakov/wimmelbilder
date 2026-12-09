# Midpoint bounds for factor hits under positive auxiliary updates

Let \(N=pq\) for distinct primes with \(6/5\le q/p\le2\). Use the full integer domain \(\Omega=\{2\le x,y<N,\ xy\ge N\}\). A finite set of labels has stationary mixture weights \(w_i>0\), summing to one. At label \(i\) the stationary word law \(\pi_i\) is proportional to
\[
 W(x,y)=x^F(N/(xy))^E,\qquad E=E_i\ge0,\quad 0\le F=F_i\le E_i/3 .
\]
The marks may vary by label. The unmarked theorem also holds on the ordered half \(x\le y\) when every \(F_i=0\). Assume a label of weight \(w_0\) with \(E_0=0\). Start at this label with a uniform legal word, obtainable by uniform box sampling and rejection at constant expected cost.

Use a reversible word–label transition. Label changes keep the word fixed. Separate operand swaps may be added when consistent with the stationary law. At \(E\le\sqrt N\) a word change may be dominated off the diagonal by any stationary kernel at that label. At higher labels it must be dominated by one of the positive auxiliary updates below, or by a state-independent probability mixture of them. For sufficiently large \(N\), the probability of finding a factor by testing either sampled coordinate, including by a gcd, by time \(t\) is at most
\[
                   C d+Ctd/w_0,\qquad d=N^{-1/4}.                 \tag{1}
\]
In particular constant success requires \(\Omega(w_0 N^{1/4})\) elementary transitions. Constants may depend on the uniform power in the midpoint hypothesis below. The test uses visited words, including the initial one. The proof allows the function used to bound visits to depend on the two unknown factors. [First-visit argument for beta updates](tempering-and-factor-hits-in-the-beta-word-chain.md)

## The pairwise hypothesis and its update

At a high label write \(Z=\sum_\Omega W\). A nonnegative decomposition satisfies \(W(z)=\int\phi_a(z)\,d\lambda(a)\) at every legal word. The condition used is the pairwise bound
\[
       \int \min\{\phi_a(z),\phi_a(z')\}\,d\lambda(a)
                 \le C_N W((z+z')/2),\qquad C_N\le N^\beta ,      \tag{2}
\]
for a fixed \(\beta\ge0\) uniformly over labels and schemes. Evaluate the same formula for \(W\) at the physical real midpoint. One sufficient hypothesis is that the nonnegative components have convex real upper levels on the legal real domain and their sum or integral at these midpoints is at most \(C_N W\). Quasiconcavity places each midpoint above the smaller component value of its two endpoints. No fit at other real points is needed for (2).

Given \(z\), choose \(a\) with law \(\phi_a(z)d\lambda(a)/W(z)\). Conditional on \(a\), one may redraw the word with probabilities proportional to \(\phi_a\), or use any transition \(P_a\) preserving that conditional law. Skip components of zero word mass. For each \(a\), \(\phi_a(z)P_a(z,z')\le\phi_a(z)\) by the row sum and \(\phi_a(z)P_a(z,z')\le\phi_a(z')\) by stationarity. Thus the stationary directed edge mass satisfies
\[
       Q(z,z')=\frac1Z\int\phi_a(z)P_a(z,z')\,d\lambda(a)
                           \le C_N W((z+z')/2)/Z .               \tag{3}
\]
The conditional flow inequality holds also for a nonreversible inner transition. The first-visit conclusion uses reversibility of the overall chain. A state-independent mixture preserves the bound by averaging. An invertible measurable recoding of the auxiliary label with measurable inverse preserves the conditional laws. Grouping labels by a many-to-one projection can destroy (2), since it adds component functions before taking their minimum. In particular, a constant projection followed by a full conditional redraw produces an independent stationary word. A grouped scheme must meet (2) on its own components.

For example, at a fixed beta parameter the canonical word component is proportional to \(x^F\ell^{-2E}\) with \(\ell\) a positive affine form. Its positive upper levels are convex by concavity of \(x^{F/(2E)}\). The beta identity holds at the real midpoints. The discrete expansion on an ordered piece has components proportional to \(v^F(y-x)^j y^{-(2E+j)}\), with \(v\) the marked operand after ordering. Their positive upper levels are convex since the powers on the corresponding geometric mean sum to at most one. On a full box, split the orientations into two auxiliary labels, assigning the diagonal once, and extend each piece by zero outside its convex orientation domain. The real identities again give (2) with \(C_N=1\). Using a rounded auxiliary parameter requires a separate check of its resulting components. [Beta and negative-binomial decompositions](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

## A stationary bound on angular jumps

Write \(u(z)=\log(y/x)\) and \(n=xy\), with natural logs. For two sites set \(U_x=(x+x')/(2\sqrt{xx'})\), and analogously \(U_y\). Both are at least one. The midpoint ratio is exactly
\[
 \frac{W((z+z')/2)}{\sqrt{W(z)W(z')}}=U_x^{F-E}U_y^{-E}
 \le (U_xU_y)^{-(E-F)}
 \le \operatorname{sech}^{2(E-F)}((u-u')/4).
\]
The last step follows from the two hyperbolic cosines for \(U_x,U_y\), convexity and evenness of \(\log\cosh\). Summing (3) on \(|u-u'|>h\) costs only \((\sum_z\sqrt{\pi_i(z)})^2\le|\Omega|\le N^2\). Consequently the stationary probability of such a jump is at most \(C_N N^2\operatorname{sech}^{2(E-F)}(h/4)\).

Put \(H_N=\log N\). At any auxiliary label with \(E\ge\sqrt N\) choose \(h=D\sqrt{H_N/E}\), where \(D^2=100(\beta+8)\). Uniformly in that range \(h\le1/2\) for sufficiently large \(N\). Then \(\log\cosh(h/4)\ge h^2/64\), by \(\cosh v\ge1+v^2/2\) and \(\log(1+t)\ge t/2\) on \([0,1]\). Since \(E-F\ge2E/3\), the stationary probability of a jump larger than \(h\) is at most \(N^{-3}\).

## Wedge mass with a variable mark

Let \(v=\log(q/p)\). Consider \(|u-u_*|\le b\), \(u_*=\pm v\), \(0\le b\le1\). Throughout either wedge the angle has absolute value less than \(1.7\).

For \(0\le E\le\sqrt N\), the stationary probability of this wedge is \(O(b+N^{-1/2})\). Both coordinates in it are at least \(c\sqrt N\). On each disjoint unit square extending upward from a wedge word the log weight changes by \(O(E/\sqrt N)=O(1)\), and the angle by \(O(N^{-1/2})\). Use \(dx\,dy=\tfrac12\,dn\,du\), with
\[
      W=N^E n^{-E+F/2}e^{-Fu/2}.
\]
The squares lie at \(N\le n\le N^2\) and, for large \(N\), \(|u|\le2\). Their integral bounds the discrete wedge mass above by a constant times
\((b+N^{-1/2})e^F N^E\int_N^{N^2}n^{-E+F/2}\,dn\).
For a lower bound on \(Z\) use \(-4\le u\le-3\) and \(N\le n\le N^2/256\). Here \(e^{-Fu/2}\ge e^{3F/2}\). Rounding both coordinates upward gives legal integer words on the full box with bounded log-weight distortion, and each preimage has area at most one. Since \(n^{-E+F/2}\) is decreasing or constant, the stated \(n\)-interval carries an absolute positive fraction of its integral up to \(N^2\). This proves the claimed probability uniformly in \(F\). For the unmarked ordered domain take \(1/5\le u\le3/10\) in this lower bound instead.

For \(\sqrt N\le E\le E_*=D^2H_N/d^3\), the wedge probability is at most
\[
                C\frac{E}{NH_N}(1+b\sqrt N).                     \tag{4}
\]
On the wedge \(W\le(4\sqrt N)^F (N/n)^{E-F/2}\), including at \(n\ge2N\). For \(N\le n\le N+l,\ 0\le l\le N\), the formula \(x=\sqrt n\,e^{-u/2}\) puts all admitted \(x\)'s in an interval of length \(O(b\sqrt N+l/\sqrt N)\), and there are at most \(1+Cl/\sqrt N\) choices of \(y\) per \(x\). Take shells with lower endpoint \(N+(j-1)N/E\) and upper endpoint \(\min(2N,N+jN/E)\), for \(1\le j\le\lceil E\rceil\). The count in each is at most \(C(1+b\sqrt N)(1+j)^2\), since \(l/\sqrt N\le j\). Its power weight after removing the common prefactor is at most \(\exp[-5(j-1)/12]\), by \(E-F/2\ge5E/6\). Summation and the remaining \(N^2 2^{-5E/6}=O(1)\) give a wedge mass at most \(C(4\sqrt N)^F(1+b\sqrt N)\).

For the denominator, take integer \(2\le y\le N/(8E)\) and \(x\in[N/y,(N+N/E)/y]\). There are at least \(N/(2Ey)\) integer choices and they lie in the proper box for large \(N\). Here \(x\ge8E\ge8\sqrt N\) and \((N/n)^E\ge e^{-1}\). Also \(\log(N/E)\ge c\log N\) through \(E_*\). Summing \(1/y\) gives \(Z\ge c(8\sqrt N)^F(N/E)H_N\), proving (4). On the ordered half with \(F=0\) interchange the roles of the two coordinates in this denominator estimate.

## The observable and its energy

On the full box let \(f\) be the maximum of the two tents \((1-|u-u_*|/d)_+\), \(u_*=\pm v\). On the ordered half one may use just \(+v\). The function is one at every true pair, takes values in \([0,1]\), and is \(1/d\)-Lipschitz in \(u\). A coordinate swap on the full box preserves it.

At low labels its Dirichlet energy, defined as half the stationary mean squared change, is \(O(d)\) by the first wedge estimate and stationarity. At high labels first discard the \(O(N^{-3})\) probability of a jump greater than \(h\). In the remaining transitions a nonzero change requires the starting word within \(d+h\) of one of the centers. Its squared change is at most \(\min(1,h^2/d^2)\). For \(\sqrt N\le E\le E_*\), apply (4) with this width, since \(d+h\le1\) for large \(N\). If \(h\ge d\), then \(E\le D^2H_N/d^2\). The energy bound apart from the discarded tail is
\[
  O\!\left(\frac E{NH_N}+\frac{D\sqrt E}{\sqrt{NH_N}}\right)
           =O\!\left(\frac1{Nd^2}+\frac1{d\sqrt N}\right)=O(d).
\]
If \(h<d\), the bound is \(O((h^2/d^2)E(1+2d\sqrt N)/(NH_N))=O(d)\). Above \(E_*\), \(h^2/d^2\le d\) directly. Label-only moves contribute zero, so the joint reversible chain has Dirichlet energy \(O(d)\) for this test. State-independent mixtures over admissible update schemes retain the bound.

## False words that disclose a factor

A false product \(n\) with \(\gcd(n,N)>1\) has the form \(N+jp\) or \(N+jq\) for \(j\ge1\). Its number of ordered words is at most \(\tau(n)\le C_\eta N^\eta\) for any fixed \(\eta>0\), since \(n\le N^2\). This follows from \(\tau(n)\ll_\eta n^{\eta/2}\) by bounding prime-power exponents separately. For \(I_a=\int_N^{N^2}(N/t)^a\,dt\), monotonicity bounds the sum of \((N/n)^a\) over the first progression by \(I_a/p\), and over the second by \(I_a/q\).

On the full box normalize the weights by the common factor \((2/N)^F\), writing \(W'=(2x/N)^F(N/n)^E\), \(Z'=\sum W'\). For \(0\le E\le4\), \(W'\le2^{4/3}(N/n)^E\). All rows \(N/2\le x\le3N/4\) admit every \(2\le y<N\), with \(W'\ge y^{-E}\). Thus \(Z'\ge cN\sum_{2\le y<N}y^{-E}\ge c'I_E\). In the last inequality write \(I_E=N\int_1^N t^{-E}\,dt\), bound the first unit interval by \(16\cdot2^{-E}\) and use monotonicity on the rest.

For \(4\le E\le N\), \(2x/N\le n/N\) gives \(W'\le(N/n)^{E-F}\). At \(y=2\), use \(x=\lceil N/2\rceil+j\), \(0\le j\le\lfloor N/(4E)\rfloor\). The mark \((2x/N)^F\ge1\) and each base power is at least \(e^{-5/2}\). Hence \(Z'\ge cN/E\), whereas \(I_{E-F}\le N/(E-F-1)\le3N/E\). Combining either of these first two regimes with the progression bounds gives false-gcd probability \(O_\eta(N^{-1/2+\eta})\), because \(p,q\asymp\sqrt N\).

Finally if \(E>N\), every false product sharing a prime has \(n\ge N+p\). Its \(W'\) is at most \(\exp[-cE/\sqrt N]\) since \(E-F\ge2E/3\). The single word \((\lceil N/2\rceil,2)\) gives \(Z'\ge e^{-E/N}\) for odd \(N\). Thus all such false words have probability at most \(N^2\exp[-c'E/\sqrt N]\) for large \(N\), smaller than the preceding bound. For the ordered half with \(F=0\), symmetry gives the same stationary false-gcd bounds up to a factor two by restricting the full box.

## From energy to a first visit

Across all labels put \(A=\{f\le1/4\}\) and \(B=\{f\ge3/4\}\). For a finite reversible chain, the capacity of \(A,B\) is the minimum Dirichlet energy with boundary values zero on \(A\) and one on \(B\). It equals the stationary probability of starting an excursion from \(A\) that reaches \(B\) before returning to \(A\). The clipped test \(\min(1,\max(0,2f-1/2))\) gives capacity \(O(d)\). A stationary path starting in \(A\) and reaching \(B\) within \(t\) steps has a last visit to \(A\) before its first hit. A union bound over its possible exit times gives probability at most \(t\,\operatorname{cap}(A,B)\) for this joint event. [Equilibrium potential and last-exit proof](tempering-and-factor-hits-in-the-beta-word-chain.md#first-visits-and-gcds)

The specified zero-label initialization is dominated by the stationary law divided by \(w_0\), and this domination persists under the chain. Its initial probability outside \(A\) is \(O(d)\) by the low-label wedge bound. This proves (1) for a true sampled pair. At time zero the false-gcd probability is \(O_\eta(N^{-1/2+\eta})\) under the zero-label law itself. At the next \(t\) times charge the uniform false-gcd estimate under stationarity divided by \(w_0\). Choosing \(0<\eta<1/4\) absorbs these terms into (1).

The conclusion charges transitions of this sampler and tests on the two coordinates of visited words. Internal support queries, arithmetic combinations of several records, or jumps that jointly change label and word beyond the stipulated moves would require their own analysis.
