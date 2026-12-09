# Conditional sampling on symmetric Fejér factor arcs

Consider a squarefree target \(m=pq\) and a supplied prime \(r\), where \(p,q,r\) are distinct and greater than three. Write \(b=mr\). Let \(H\ge3\) be a power of three, \(P=H^2\), and \(\alpha=d/P=a/b+\beta\) with \(d\) prime to three, \((a,b)=1\) and \(b^2\le H\). Assume
\[
                    u=Hb|\beta|\le 1/(4\log(2H)).
\]
All logarithms here are natural. For positive \(x,y\) prime to three let
\[
 K_H(t)=H^{-1}\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2,
 \qquad w(x,y)=\frac{K_H(xy\alpha)}{x^2y^2},
 \qquad \pi(x,y)=w(x,y)/Z .
\]
Here \(Z=\sum_{x,y}w(x,y)\). The symmetric joint-sampling proposal comes from the discussion of prime-padded Fejér readings. A sample from \(\pi\) reveals a proper divisor of \(m\) with probability bounded below by an absolute constant. One can sample exactly in expected polynomial bit time from either coordinate conditional on a supplied value of the other. Yet starting at the explicit pair \((1,b)\), the probability of finding a proper coordinate gcd within \(T\) alternating conditional draws is at most \(C T(p^{-2}+q^{-2})\) for an absolute constant \(C\). For comparably sized \(p,q\), constant success by this chain requires \(\Omega(m)\) draws. The initialization and the update rule are part of this statement. [Prime-padded scalar readings and the Fejér kernel](prime-padded-fejer-readings-and-factor-recovery.md)

## An individual conditional draw

For a supplied \(x\) prime to three put \(A=[xd]_P\). The positive law of \(y\) is proportional to \(y^{-2}K_H(Ay/P)\) on the positive integers prime to three. Extend to nonzero signed integers and fold the final result by absolute value. The weight of a unit residue \(t\bmod P\) in the signed law is
\[
 \frac{\pi^2}{P^2}\csc^2(\pi t/P)
   \frac{|1-e_P(HAt)|^2}{H|1-e_P(At)|^2},
 \qquad e_P(z)=\exp(2\pi iz/P).
\]
The first factor is the sum of \((t+jP)^{-2}\) over all signed lifts. The three angles have indices \(t,At,HAt\). The squared chord denominators are at least \((4/P)^2\) on the occupied residues. The sum over a canonical interval of residues splits into at most two progressions modulo three. The fixed-dimensional affine-orbit algorithm gives additive error \(2^{-j}\) in polynomial bit work in \(j+\log P\) on each such interval. The positive normalizer is at least \(K_H(A/P)\ge4/(HP^2)\), using \(P\nmid HA\) and the sine formula. Consequently normalized cumulative probabilities have the same polynomial precision cost. Reduction of the supplied operand modulo \(P\) also charges its bit length. [Affine-orbit sums of rational phase factors](affine-orbit-traces-of-products-of-rational-phases.md) · [Single-operand Fejér normalization](adaptive-fejer-evaluation-on-uniform-strides.md)

To sample a residue, binary-search the cumulative probabilities against one uniform real generated in binary. On attempt \(i\ge1\), use absolute enclosure widths at most \(2^{-i}/(32P)\) for the uniform real and all queried cumulative probabilities. Refine using the same real on ambiguity. Failure of an attempt implies that the real is within \(2^{-i}/(8P)\) of one of at most \(P+1\) boundaries. The probability is \(O(2^{-i})\), and expected bit work is polynomial in \(\log P\).

Given the residue, take its centered representative \(c\), with \(0<|c|<P/2\). For signed lift \(c+jP\) use a rejection envelope of weight \(c^{-2}\) at \(j=0\), and weight \(4/(P^2 2^{2h})\) per site with \(2^h\le |j|<2^{h+1}\). It dominates the inverse squares because \(|c+jP|\ge P|j|/2\). Its total is \(c^{-2}+16/P^2\le5c^{-2}\). Draw from the envelope by a rational coin for the zero slot, then on nonzero slots use a fair sign, shell probabilities \(2^{-h-1}\) and a uniform offset within the shell. Accept by a rational coin with probability equal to the weight divided by the envelope. Expected proposals are at most five, and the shell index has bounded moments of every fixed order. Lazy binary coins implement the rational probabilities in expected polynomial bit time. Folding the accepted lift gives the claimed exact draw. A fixed-work version with total-variation error \(2^{-s}\) follows by capping the residue refinements, the number of proposals, shell indices and rational-coin comparison bits at sufficiently large multiples of \(s+\log(s+2)+1\), returning a fixed positive unit on timeout. Union bounds and the geometric tails give the error. All retained operations have bit cost polynomial in \(s+\log P\) and the supplied operand length.

## The joint mass and the first split

For a reduced rational denominator \(e\), angle \(a'/e+\eta\) and \(v=He|\eta|\), an upper bound for the raw mass at products not divisible by \(e\) is
\[
 C\bigl[e^2/H+v\log(2H/v)\bigr],\qquad 0<v\le H/2.       \tag{1}
\]
At \(v=0\) use just the first term. Indeed, the total two-coordinate weight without the kernel is at most \(\zeta(2)^2\). For \(n\le H/(2v)\) not divisible by \(e\), one has \(\|n(a'/e+\eta)\|\ge1/(2e)\) and \(K_H\le e^2/H\). Bound the tail by \(H\sum_{n>H/(2v)}\tau(n)n^{-2}\). The elementary bound \(\sum_{n\le z}\tau(n)\le z(1+\log z)\) and partial summation give (1). The raw mass on multiples of \(e\) is at most \(C\tau(e)H/e^2\), since \(\tau(ej)\le\tau(e)\tau(j)\). These estimates also upper bound restrictions of the two-operand law.

In each application below \(v\) is zero or at least \(1/H\), since \(u=|bd-aP|/H\) and the possible positive \(v\)'s are \(u,pu,qu\). Hence the logarithm in (1) is \(O(\log(2H))\). The largest such \(v\) is below \(H/2\) by \(p,q\le\sqrt H\). Applying the estimates at \(e=b\), where \(\tau(b)=8\), gives \(Z\le C H/b^2\). The pair \((1,b)\) has weight at least \(4H/(\pi^2b^2)\) by the sine bounds and \(u\le1/2\). Thus \(Z\asymp H/b^2\) and \(\pi(1,b)\ge c_0>0\) uniformly. The pair \((p,qr)\) has the same weight, proving the constant success claim for the joint sample.

Call an operand split if its gcd with \(m\) is \(p\) or \(q\). Bound the stationary mass of pairs having one split and one unsplit operand. By symmetry suppose \(p\mid y,\ q\nmid y\).

* If \((x,m)=1\), put \(y=py'\). Then \(q\nmid xy'\), so \(b/p\nmid xy'\). The new angle \(p\alpha\) has reduced rational part of denominator \(b/p\) and scaled detuning \(v=u\). By (1) the raw mass is at most \(C p^{-2}[(b/p)^2/H+u\log(2H)]\le C'p^{-2}\).
* If \(m\mid x\), put \(x=mx'\) and \(y=py'\). Drop the restriction on \(y'\) for an upper bound. The new angle \(mp\alpha\) has reduced rational denominator \(r\) and \(v=pu\). Its total raw mass, including the two inverse-square marks, is at most \(C(mp)^{-2}[H/r^2+r^2/H+pu\log(2H)]\). Dividing by \(Z\gg H/b^2\) gives \(O(p^{-2})\), using \(r^2/H\le1/m^2\) and \(u\log(2H)\le1\).

In the first case \(Z\gg1\) also gives probability \(O(p^{-2})\). Interchanging the roles of the two primes and of the two operands gives total crossing mass \(O(p^{-2}+q^{-2})\).

Updating either one coordinate from its exact conditional distribution preserves \(\pi\), by summing first over the coordinate being replaced. The point mass at \((1,b)\) is dominated by \(\pi/c_0\). Every time marginal under deterministic alternation obeys the same domination. At the first split, the unchanged operand is unsplit, so the resulting pair lies in the crossing set just counted. Summing its time-marginal bound over the first \(T\) steps proves the claim. The same argument works for a schedule sampled independently of the states, conditional on that schedule. If each conditional draw has total-variation error at most \(\epsilon\) uniformly in its input, sequential coupling adds at most \(T\epsilon\) to the first-hit bound. The calculation leaves direct joint samplers and state-dependent update rules open.

## A reversible update of both operands

Draw \(U\) uniformly modulo \(m\), independently of the current state. For \(z=x,y\), let \(s_z=\gcd(z,U^{\lceil\log_2(2z)\rceil})\), computed by powering modulo \(z\), with \(s_1=1\). This takes every prime power of \(z\) whose prime divides \(U\). Replace the pair by
\[
                       (x s_y/s_x,\; y s_x/s_y).
\]
For a fixed \(U\) this exchanges the supported prime powers between the two operands, preserves the integer product, and is an involution. Thus the update is reversible for \(\pi\) and has polynomial bit cost in the written state and modulus. Starting at \((1,b)\), it yields a proper coordinate gcd precisely when \(U\) is divisible by exactly one of \(p,q\). Its success probability is \(p^{-1}+q^{-1}-2/(pq)\), the ordinary random-gcd probability. This gives an explicit comparison with the single-coordinate bound on the same initial state.
