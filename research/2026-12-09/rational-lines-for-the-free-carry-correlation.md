# Rational lines for the free-carry correlation

Let \(N\) be odd, \(v\in\{N-1,N,N+1\}\), and let \(I\) be any interval of odd addresses in \([3,\lfloor\sqrt N\rfloor]\). There is a deterministic evaluation of both sums
\[
 P_I(v)=\sum_{x\in I}(-1)^{\lfloor v/x\rfloor},\qquad
 U_I(v)=\sum_{x\in I}(-1)^{v+y}\big[(1+2y)x-2v\big],\quad y=\lfloor v/x\rfloor,
\]
in \(O(N^{1/3}\operatorname{poly}(\log N))\) bit work. The second expression is the unnormalized correlation of the two free input carry parities when the word-\(v\) and zero-word chains share their output. Four times the divisor count on \(I\) is \(U_I(N-1)+2U_I(N)+U_I(N+1)\). The same access contract permits exact reduction modulo \(2\operatorname{bitlen}(N)+1\). [Carry correlation and factor receiver](free-carry-parity-and-half-interval-queries.md#an-alternative-with-two-literal-parity-marks)

The algorithm pays for the physical sum over unknown addresses, including the integer contacts where an affine approximation gives the wrong quotient. Geometric cube-root algorithms also occur in the classical divisor summatory problem. The work bound here is a numerical power of \(N\), exponentially larger in the input length than the requested \(L_N[1/4,O(1)]\). [Sladkey, *A Successive Approximation Algorithm for Computing the Divisor Summatory Function*](https://arxiv.org/abs/1206.3369)

## A constant number of integer lines per block

Take \(T=\lceil\sqrt[3]v\rceil\) and handle addresses below \(T\) directly. Starting from the left endpoint \(A\ge T\) of a block, set \(h=\lfloor A/T\rfloor\). Process \(A\le x<A+h\), clipped to the requested interval. The blocks may be defined on all integer addresses, with the odd restriction imposed inside each block. Find a reduced rational \(p/q\), \(1\le q\le h\), with \(|p-qv/A^2|\le1/h\). Continued fractions give this by taking the last convergent with denominator at most \(h\), including the exact rational if it fits. All these parameters have \(O(\log N)\) bits.

Set \(V(x)=px+qv/x\) and \(K=\lfloor V(A)\rfloor-1\). For \(t=x-A\) one has
\[
 V(A+t)-V(A)=(p-qv/A^2)t+qv t^2/[A^2(A+t)].
\]
The linear term has magnitude at most one and the last term lies in \([0,1]\), using \(vh^3\le A^3\). Thus \(0\le V(x)-K<4\). The baseline \(b(x)=\lfloor(K-px)/q\rfloor\) is at most \(y=\lfloor v/x\rfloor\). Each quotient increment from \(b\) to \(y\) corresponds to exactly one lattice point \((x,j)\) with \(b<j\le y\), on one of the integer lines \(z=px+qj\), \(K<z\le K+4\).

For each such \(z\), solve the congruence \(px\equiv z\pmod q\) together with the oddness of \(x\). This gives an empty set or one progression. The remaining inequality \(j\le v/x\) is precisely \(px^2-zx+qv\ge0\). Its intersection with the block is a union of at most two intervals, with equality included. Quadratic comparisons by binary search on the two monotone pieces, or integer square roots, produce exact endpoints in polynomial bit work. The cases \(p=0\) and \(q=1\) are direct. Along each resulting progression \(j=(z-px)/q\) is affine with integral increments.

For \(P_I\), each crossed line adds \(2(-1)^j\) per site, by telescoping successive quotient signs. For \(U_I\), the increment from \(j-1\) to \(j\) is \(4(-1)^{v+j}(xj-v)\). This is a polynomial of degree at most two in the progression index times a constant or alternating sign. Splitting into even and odd indices sums either correction with a bounded number of integer power sums. Hence an entire segment incurs polynomial bit work regardless of how many addresses on it changed quotient.

## Baselines with a fixed denominator

Put \(d(x)=\lfloor(K-px)/(2q)\rfloor=\lfloor b(x)/2\rfloor\). The identities
\[
 (-1)^b=1-2b+4d,\qquad (-1)^b(1+2b)=1+8d-2b-2b^2+8d^2
\]
hold also for negative \(b\). The two baselines therefore require fixed-degree moments of a single rational affine floor at a time, including its product with \(x\). Reindexing the odd addresses is an affine substitution. The sibling repository already gives a fixed-dimensional route to these moments. [Weighted floor-sum theorem](../morerumor/research-audits/dyadic-single-row/COUPLED_FLOOR_SUM_AUDIT.md#three-variables-for-energy-five-for-linear-amplitudes)

An elementary Euclidean recurrence suffices as well. For \(i=0,\ldots,n-1\), compute all moments \(\sum i^s\lfloor(ui+w)/m\rfloor^r\) with \(s+r\le3\). Reduce \(u,w\) modulo \(m>0\), expanding the removed affine part by the binomial theorem. For normalized coefficients with \(u>0\) and \(r>0\), put \(Y=\lfloor(u(n-1)+w)/m\rfloor\). For \(1\le j\le Y\), the floor reaches \(j\) starting at \(t_j=\lfloor(mj-w+u-1)/u\rfloor\). Multiply \(j^r-(j-1)^r\) by the power sum of \(i^s\) on \([t_j,n)\) and sum over \(j\). This reduces the entire moment vector to one vector with denominator \(u<m\), after shifting \(j\) to start at zero. The total degree stays at most \((r-1)+(s+1)=r+s\). Empty ranges, \(u=0\) and zeroth floor powers have direct formulas. The normalized denominator sequence follows the Euclidean algorithm. Fixed degree keeps the number of moments per step constant and all bit lengths polynomial in the written input length.

Each dyadic address scale above \(T\) takes \(O(T)\) blocks, since \(h\ge A/(2T)\). Counting the scales, small addresses and all the exact updates yields the stated numerical cube-root bound for arbitrary interval endpoints.

## Lower bound for charging the whole span of lines

Take \(X=\lfloor\sqrt v\rfloor\) sufficiently large, and consider a cover of the odd addresses in \([X/2,X]\) by blocks of consecutive odd addresses. Each block may choose arbitrary integers \(p\) and \(q\ge1\). Charge it at least
\[
 1+\lfloor\max_x(px+qv/x)\rfloor-\lfloor\min_x(px+qv/x)\rfloor
\]
over the sampled addresses in that block. Even optimal block endpoints and slopes incur \(\Omega(X^{2/3})\) total charges on this one band.

To see this, put \(Q=\lfloor X^{1/3}\rfloor\). A positive fraction of the odd addresses satisfy \(|p-qv/x^2|\ge c/Q\) simultaneously for every \(p\in\mathbb Z,1\le q\le Q\), with a sufficiently small absolute \(c>0\). Indeed \(v/x^2\in[1,5]\) for large \(X\). At denominator \(q\), exclude intervals of radius \(c/(qQ)\) around the \(O(q)\) relevant rationals \(p/q\). Their combined length at all denominators is \(O(c)\) and their number is \(O(Q^2)\). On the band the absolute derivative of \(v/x^2\) is at least \(2/X\), so the excluded preimages contain only \(O(cX+Q^2)\) addresses, including endpoint rounding. Call the remaining addresses good.

On a block of \(n\ge3\) sampled odd addresses let \(\omega\) be the sampled oscillation of \(V(x)=px+qv/x\). Its second derivative is between \(2q/X\) and \(O(q/X)\). Three equally spaced sampled addresses with spacing \(2\lfloor(n-1)/2\rfloor\ge n/2\) give \(\omega\ge q n^2/(4X)\) by the centered second difference. The charge is at least \(\max(1,\omega)\). For \(q\ge Q\) it is therefore \(\Omega(n/Q)\). For \(q<Q\) and a good point \(x\) in the block, Taylor expansion to the farther endpoint gives \(n|V'(x)|\le O(\omega+qn^2/X)=O(\omega)\). Goodness gives \(|V'(x)|\ge c/Q\), hence the same charge. Blocks of one or two addresses satisfy it by the unit charge. Clipping a block to the band can only shrink its charge. Summing over all blocks meeting a good point covers \(\Omega(X)\) addresses and costs \(\Omega(X/Q)\).

This lower bound expressly charges visiting the dense integer span on each contiguous block. Skipping levels with a separate certificate, summing many levels in one operation, or computing the requested residue directly can have a different cost. The remaining quarter-exponent question is whether such an operation can be constructed for the arithmetic input and charged over every required interval.
