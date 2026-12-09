# Sampling an angular label subject to modular interval masks

Fix a spatial row \(h\ge1\) with its factorization and an integer \(N\ge3\). For a fixed number \(d\) of masks, prescribe the event
\[
 E=\bigcap_{i=1}^{d}\{[u_i k+v_i]_{M_i}\in I_i\},
 \qquad M_i\ge1 ,
 \tag{1}
\]
where \([\,\cdot\,]_M\) is the least nonnegative residue and \(I_i\) is an integer interval in the residue circle. Coefficients and endpoints are supplied in binary. This includes a mask with one uniformly drawn multiplier, for every realized multiplier, and permits the same multiplier in several masks.

There is a deterministic computation of a rational \(Q_h\) satisfying
\[
       \Pr(E\mid h)\ \le\ Q_h\ \le\ 256\,\Pr(E\mid h).
 \tag{2}
\]
It decides exactly whether the event has positive mass. When the mass is positive, an exact sampler for the signed integer \(k\) conditional on \(h,E\) takes at most 256 folded-residue proposals in expectation, followed by one integer lift. For fixed \(d\) the computation and the expected sampling work are polynomial in \(\tau(h)\) and the input bit lengths. The individual \(M_i\) require no factorization.

## Folding the power onto one period

Put \(L=\operatorname{lcm}(h,M_1,\ldots,M_d)\). Given \(h\), the original probability at \(k\) is \(c_h(N-k)^2\operatorname{sinc}^2(k/h)/(h\varphi(h))\), where \(c_h\) denotes the Ramanujan sum and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) has value one at zero. For a residue \(0\le r<L\), both the mask event and the Ramanujan factor are constant on its lifts \(r+Lt\). The sum of their squared sinc weights is
\[
 T(r)=
 \begin{cases}
  1, & r=0,\\
  (h/L)^2\,\sin^2(\pi r/h)/\sin^2(\pi r/L),& 1\le r<L .
 \end{cases}
 \tag{3}
\]
Indeed \(L/h\) is integral. For \(r\ne0\), multiply the Parseval identity \(\sum_{t\in\mathbb Z}\operatorname{sinc}^2(t+r/L)=1\) by the second expression in (3). Its \(t\)-th term becomes \(\operatorname{sinc}^2((r+Lt)/h)\), including when \(h\mid r\). Such nonzero multiples of \(h\) have zero mass. At \(r=0\) only \(k=0\) contributes. [Original row law and sinc lift](joint-angular-and-spatial-fourier-power-sampling.md) · [Progression folding for a single congruence](angular-congruence-conditioned-on-a-factored-row.md)

Use the positive expansion \(c_h(x)^2=\sum_i C_i\mathbf1_{q_i\mid x}\) from the single-congruence proof. It follows by multiplying the local factors
\[
 p^{2e-2}\big(\mathbf1_{p^{e-1}\mid x}
                 +p(p-2)\mathbf1_{p^e\mid x}\big),
 \qquad p^e\parallel h .
\]
The positive coefficients satisfy \(C_i\le h^2\), the \(q_i\) divide \(h\), and there are at most \(2^{\omega(h)}\le\tau(h)\) terms. For \(h=1\) the empty product gives \(C_i=q_i=1\). In each term impose just \(r\equiv N\bmod q_i\) alongside the masks. A residue in several terms receives the sum of their weights.

## Counting the residues on which one rational envelope suffices

Take \(1\le r<L\) with \(h\nmid r\), and for \(D=h,L\) set \(s_D=\min([r]_D,D-[r]_D)>0\). The elementary bounds \(2s_D/D\le|\sin(\pi r/D)|\le\pi s_D/D\) show that \(T(r)\) lies between \((4/\pi^2)(s_h/s_L)^2\) and \((\pi^2/4)(s_h/s_L)^2\). Partition the two positive distances by
\[
       A\le s_h<2A,\qquad B\le s_L<2B ,
\]
where \(A,B\) are powers of two. On this pair of intervals set \(U_{A,B}=16(A/B)^2\). Since \(\pi<4\),
\[
                        T(r)\le U_{A,B}\le256\,T(r).
 \tag{4}
\]
Record also the side of the midpoint for each residue \([r]_D\), assigning \(2[r]_D=D\) to the lower side. This yields \(O((1+\log h)(1+\log L))\) cells with at most four side choices per pair. A wrapped mask interval in (1) splits into two disjoint ordinary integer intervals.

For any term \(i\), cell, choice of ordinary intervals, and prefix \(r\le z\), the number of permitted \(r\)'s is an exact fixed-dimensional lattice count. Use an integer variable \(r\), a quotient variable for each mask so that \(u_jr+v_j-M_jt_j\) lies between the chosen endpoints, and an integer variable for the equality \(r-N=q_i t\). One additional quotient represents \([r]_h\) by imposing \(0\le r-ht'<h\). Since \(0<r<L\), the residue modulo \(L\) is \(r\) itself. The side choice turns each distance into an affine expression, and all bounds, including \(r\le z\), are linear. Strict integer inequalities become weak inequalities by shifting the endpoint. Every permitted \(r\) has one lift to these quotient variables. All variables are bounded on the resulting rational polytope, including for negative or zero mask multipliers. Its dimension is at most \(d+3\), and all coefficients have polynomial bit length.

Apply the fixed-dimensional lattice-point counting theorem to the full cell and to its prefixes. From a positive count \(n_C\), an exactly uniform rank in \(\{1,\ldots,n_C\}\) and binary search on the prefix counts produce a uniform permitted residue in \(O(1+\log L)\) counts. The number of interval choices is at most \(2^d\). This uses the same modular quotient variables and prefix counting as the earlier labeled-mask construction. Here only ordinary integer counts are needed. [Barvinok's lattice-point counting theorem](https://doi.org/10.1287/moor.19.4.769) · [Fixed-rank labeled mask prefixes](fixed-rank-labeled-mask-prefixes.md)

## Sampling and the probability bound

Give each cell in term \(i\) the rational proposal weight \(C_i n_C U_{A,B}\). Include \(r=0\) as a separate atom of weight \(c_h(N)^2\) if it passes all masks. Let \(V\) be the sum of these weights and return \(Q_h=V/(h\varphi(h))\). Equations (3) and (4), with the exact zero atom, prove (2). The event has positive mass exactly when \(V>0\). For \(L=1\) the test uses just the zero atom. All counts are at most \(L\), and all envelopes are dyadic rationals of polynomial bit length. Their sum and a selection proportional to their weights use integer arithmetic and uniform random bits.

If \(V>0\), propose a cell with its given weight and draw one uniform permitted \(r\) from it. Accept it with probability \(T(r)/U_{A,B}\), or accept the zero atom immediately when proposed. For each residue the sum of its accepted proposal masses is \(\mathbf1_E(r)c_h(N-r)^2T(r)/V\). The overall acceptance probability is \(\Pr(E\mid h)/Q_h\ge1/256\). This counts all failed proposals even if the original mask event is very rare.

The real acceptance comparison is implementable with certified enclosures and independent uniform bits. For \(r>0\), reduce the two sine phases before evaluating them. The denominator sine has magnitude at least \(2/L\). The rational factors \((h/L)^2\) and \(1/U_{A,B}\) have polynomial bit length. Thus accuracy \(O(2^{-b})\) in the acceptance probability uses polynomial bit work in \(b\) and the input lengths. At stage \(b\) the unresolved interval for a uniform real has length \(O(2^{-b})\), giving polynomial expected comparison work.

At the accepted zero atom return \(k=0\). At any other accepted residue, take its centered representative \(\bar r\bmod L\), with a fixed midpoint tie, and set \(\alpha=\bar r/L\). Conditional on this residue the lift \(k=\bar r+Lt\) has probabilities \(\operatorname{sinc}^2(t+\alpha)\), by dividing its squared sinc by (3). The original dyadic-tail lift sampler costs eight proposals in expectation and polynomial expected bit work in \(\log(2L)\). This completes the exact conditional draw.

Under the original factored-row law at height \(H\), the row mass is \(O(H^{-1}e^{-c h/H})\). The divisor-moment bound \(\sum_{h\le X}\tau(h)^j\ll_j X(1+\log X)^{2^j-1}\) therefore pays for every fixed power of \(\tau(h)\) and \(\log(2h)\) in the algorithm. For fixed \(d\) and prescribed mask data, first drawing an original row and then applying the procedure has expected bit cost polynomial in the input lengths and \(\log(2H)\). In the full joint law conditioned on \(E\), the spatial weight is instead proportional to \(\Pr(h)\Pr(E\mid h)\). If a multiplier was drawn randomly before the reading, the bounds above hold for each supplied multiplier. Conditioning the multiplier and row jointly on \(E\) also requires weighting their prior law by their conditional event probability. [Original-row averaging and conditional spatial weights](angular-congruence-conditioned-on-a-factored-row.md)
