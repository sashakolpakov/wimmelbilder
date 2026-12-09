# Factor windows along polynomial center trajectories

Let \(\mathcal B=I\times J\) be a supplied Cartesian rectangle of positive integers, with consecutive sites on each axis. Let \(N>1\). The proper factor pairs in this rectangle, \(xy=N,\ x,y>1\), form a matching because each row and each column contains at most one. Suppose a positive mixture of nonzero component measures assigns these pairs probability at least a supplied \(\eta\in(0,1]\). In each component the unnormalized weight is
\[
                 |P(x,y)|^2\,W_c(x,y),
\]
where \(P\) is complex and has degree at most \(d\) in each variable. Its coefficients can depend arbitrarily on the component. The geometric hypothesis for recovery is that the centers lie on a supplied finite list of polynomial trajectories and are integral. The search below uses their equations, \(d\), and \(\eta\). It does not require the polynomial amplitudes, mixture probabilities, or sampled parameters.

Two radii suffice. Write \(D=d+1\) and let \(\bar c\) be the coordinatewise projection of \(c\) into the closed box with endpoints the extreme grid sites.

* If \(W_c\ge0\) is nonincreasing **away from \(\bar c_i\) on each side** in coordinate \(i\), with the other coordinate held fixed, a factor pair lies within \(k=\lceil256 D^2/\eta\rceil\) in both coordinates of some clamped center. The proof only controls the mass of matching sites outside these windows.
* If \(W_c=\exp(-T\|(x,y)-c\|_2^2)\) and all components have \(T\ge T_0>0\), a radius \(O(D+\sqrt{(D+\log(6/\eta))/T_0})\) suffices. This proof controls all mass outside the windows. One may use either bound.

Both statements allow narrow sides and centers at or beyond the boundary. The first argument uses the coordinatewise monotone matching bound independently identified in the peer discussion.

## Monotonicity on rows and columns

For a degree-\(d\) complex polynomial \(p\) and \(K\) consecutive integer sites, every site \(j\) satisfies
\[
        |p(j)|^2\le \frac{64 D^2}{K}\sum_i |p(i)|^2 .               \tag{1}
\]
For completeness, take the real interval between the two extreme sites and let \(B\) be the maximum modulus there. Rotate \(p\) so its real part attains \(B\) at a maximizer. Markov's inequality bounds the derivative of that real part by \(2d^2B/(K-1)\). On one side of the maximizer there is a subinterval of length \((K-1)/(4D^2)\) on which \(|p|\ge B/2\). If \(K\ge16D^2\) it contains at least \(K/(16D^2)\) sites, which gives (1). Smaller grids use the single-site bound. Constants and zero polynomials satisfy (1) directly. [Discrete polynomial bound on a consecutive grid](semiprime-recovery-2026-12-01/factor-recovery-from-positive-affine-resolvents.md#discrete-polynomial-bound)

Fix a row. If its true point has \(|x-\bar c_1|>k\), take \(k\) consecutive sites from that point towards the center, ending on the same side. Each has envelope weight at least the true point's. Multiply (1) by the envelope at that point and extend the sum to the whole row. At most \(64D^2/k\) of the row's mass lies at this one point. Summation over rows gives the same fraction for all matching points violating the first coordinate bound. Using columns gives \(128D^2/k\) in their union. The choice of \(k\) leaves at least \(\eta/2\) of the mixture mass at matching points in the union of center windows. This argument applies to a finite sum or a positive integral of components with finite positive total.

## A Gaussian tail on the discrete line

Let \(p\) be any degree-\(d\) polynomial on an interval \(I\) of consecutive integers. Suppose that \(|p(j)|^2 e^{-T(j-c)^2}\) has positive sum on \(I\), with \(c\) real and \(T>0\). If \(c\) is outside \(I\)'s real hull, write \(c'\) for its nearest endpoint. The ratio of its Gaussian to the one centered at \(c'\) is a constant times \(e^{-2T|c-c'|\,|j-c'|}\). Reweighting by this decreasing function of distance can only decrease the probability of a distance tail, since its average on the tail is at most its average on the complement whenever both have positive mass. It suffices to prove the bound for \(c\) in the real hull.

Set \(s=\lceil1/\sqrt{TD}\rceil\ge1\) and \(t=Ts^2\ge1/D\). Partition the sites by residue modulo \(s\) for the proof. A nonempty class with fewer than \(D\) sites lies within \(Ds\) of \(c\), since successive sites are \(s\) apart and both ends of the full interval are less than \(s\) from the corresponding extreme sites of the class. Otherwise choose \(D\) consecutive class sites within distance \(Ds\) of \(c\). Such a block exists by starting with a nearest site and extending towards the available neighbors. After division by \(s\), its sites are consecutive at spacing one. Let \(B\) be their maximum value of \(|p|\). If \(B=0\), the polynomial on the line is identically zero. For \(B>0\) the total class weight is at least \(B^2e^{-tD^2}\).

At another site of scaled distance \(r=|j-c|/s\), Lagrange interpolation on this block gives
\[
                |p(j)|/B\le \frac{2^d(r+D)^d}{d!}.
\]
The denominator of the basis term for block index \(i\) has magnitude \(i!(d-i)!\), and every numerator factor is at most \(r+D\). For \(d\ge1\) and \(r\ge32D\), twice the logarithm of the bound is at most \(2d\log(2\mathrm e(r+D)/d)\le4\mathrm e(r+D)\). Since \(t\ge1/D\), one has \(4\mathrm e(r+D)+tD^2\le tr^2/2\) throughout this range. Hence each such site has class-normalized probability at most \(e^{-tr^2/2}\). The same conclusion holds for \(d=0\) using the single interpolation value.

For any \(R\ge32D\) there are two distance tails at unit scaled spacing. Each sums to at most \(e^{-tR^2/2}/(1-e^{-tR})\), so their combined probability is at most \(3e^{-tR^2/2}\). The bound holds conditionally on every positive-mass residue class, eliminating any multiplier \(s\) in the probability. Returning to the original units, for \(0<\delta\le1\) a sufficient one-dimensional radius is
\[
                 32D\left(1+\frac1{\sqrt{TD}}\right)
                       +\sqrt{\frac{2\log(3/\delta)}{T}}.            \tag{2}
\]
Indeed \(s\le1+1/\sqrt{TD}\). The stride is used only in the proof of the tail estimate.

In the rectangle, condition on the other coordinate and apply (2) to each positive-mass line. The other coordinate's Gaussian is constant along that line. Taking \(\delta=\eta/4\), a union bound leaves at most \(\eta/2\) component mass outside the clamped-center window. Average over the components and use the lower bound on proper-pair mass. The bound holds for every polynomial in the stated degree class, hence also simultaneously for squared coherent directions of a polynomial feature bank at a **common** center and temperature. The additive \(d\) term can be necessary, since \(\prod_{i=0}^{d-1}(j-i)\) vanishes on the first \(d\) sites of a one-sided grid centered at zero.

## Acquiring the candidates from a written curve

Suppose the integral centers are contained in the images of \(K\) supplied pairs of univariate rational-coefficient polynomials \((c_1(t),c_2(t))\). The parameter set may be unknown. Enlarge it to the real line for the search. A visible factor pair differs from one clamped center by integer shifts \(i,j\) of absolute value at most the chosen radius \(R\). For each curve, use up to nine formula choices \((a(t),b(t))\) for its clamped coordinates, choosing each from its original polynomial and that side's two integer endpoints. These choices also cover centers whose two coordinates are clamped differently. For every integer shift in range solve
\[
                  (a(t)+i)(b(t)+j)-N=0 .                            \tag{3}
\]
Its degree is at most \(\deg c_1+\deg c_2\), with constants counted at degree zero. A nonconstant polynomial has at most this many distinct roots. When (3) vanishes identically, both shifted coordinate polynomials are nonzero constants because their product is the nonzero constant \(N\). Test the resulting pair once. A nonzero constant equation contributes nothing.

Integer parameters may be recovered by isolating the integer roots. For arbitrary real parameters there is a convenient elimination directly to the physical coordinate. For nonconstant left side \(F(t)\) of (3), form \(\operatorname{Res}_t(F(t),X-a(t)-i)\). This polynomial in \(X\) is nonzero because, up to a nonzero scalar, it is the product of the linear factors \(X-a(t_*)-i\) over the roots \(t_*\) of \(F\), with multiplicity. Clear denominators, isolate real roots to intervals of width less than one, and test the enclosed integers by exact division, properness and rectangle membership. This superset search may return any verified divisor. Counting solutions inside a particular hidden parameter set would additionally require membership information.

Writing \(R\) rounded up to a safe integer, there are at most \(9K(2R+1)^2\) polynomial tests. Each costs polynomial bit work in the numerical curve degrees, written coefficient heights, \(\log N\), rectangle endpoint lengths and \(\log(R+2)\) by rational univariate polynomial arithmetic and real-root isolation. A binary upper bracket for \(\log(12/\eta)\) and integer square-root bounds suffice to choose the Gaussian radius from \(T_0\). Its test count is
\[
           O\!\left(K\left(D^2+\frac{D+\log(12/\eta)}{T_0}\right)\right).
\]
The monotone bound costs \(O(KD^4/\eta^2)\) tests and needs no positive lower bound on temperature. For a finite list of rectangles, pairing every relevant rectangle with its center trajectories is part of the input cost. The search finds a factor under the mass promise without evaluating the mass or summing the components. [Earlier fixed-component Gaussian concentration and its visibility premise](factor-witnesses-from-concentrated-gaussian-mixtures.md)

There is a related implicit-curve option when the **clamped integral centers** satisfy a supplied nonzero \(G(X,Y)=0\). For each shift, substitute \(G(X-i,N/X-j)\), clearing powers of \(X\). If the result is nonzero, its integer roots give the same candidates at polynomial cost in the numerical degree and coefficient heights. If it vanishes identically, the shifted curve contains the product hyperbola, and that shift gives no univariate restriction. A rationally parameterized hyperbola can exhibit the same degeneracy, unlike the polynomial trajectories in (3). For nonintegral centers, the nearby integral points need not arise from integer shifts of the curve. A known rounding partition or an acquisition of the integer points in the resulting band has its own cost.

The row and column proofs use a full Cartesian product. They apply to a product of two integer progressions after rescaling each axis. Then the Gaussian parameters in index coordinates are \(T\) times the squares of the respective strides, and the shifts are in index units when the supplied center trajectories are integral in those coordinates. In (3) convert the shifted indices to their physical coordinates using the two known affine progression maps before taking their product. A sheared lattice or a coupled guard changes the available one-dimensional windows and needs a separate argument.

Finally, coherent addition across *different* centers allows cancellation. For a finite list of component amplitudes \(f_1,\ldots,f_C\), a supplied lower bound \(\|\sum_j f_j\|_2^2\ge\kappa\sum_j\|f_j\|_2^2\) with \(\kappa>0\) gives one sufficient extension. If each component has at most fraction \(\delta\) of its squared norm on the unwanted set, Cauchy–Schwarz bounds the coherent sum's fraction there by \(C\delta/\kappa\). Use the complement of the union of all windows for the Gaussian proof, or the matching outside that union for the monotonicity proof. A claimed center law, hidden trajectory, or coherent lower norm needs its own justification when used in recovery.
