# Energy in every shallow dyadic frequency class

The weighted square-window signal admits an inexpensive evaluation after projection onto a specified dyadic residue class of frequencies. An energy threshold could guide a search if only a few of these classes had enough energy to contain the desired factor harmonic. For the present signal **every** class has more than this energy through a polynomial number of branches. The argument covers frequency aliases introduced by the grid lift.

Let \(N=pq\), \(p<q<2p\), and take the measures from the [weighted window construction](weighted-square-windows-and-hidden-factor-harmonics.md). Use one of the signs \(a=\pm1\), or the equal positive mixture, with \(r=O(\log N)\), \(S=4\lceil\sqrt N\rceil\), and either numerator convention. Write \(\mu_y\) for its mass at \(y\bmod N\). Take \(B\asymp\sqrt N\), \(D=d^2=4^k\asymp\sqrt N\), \(DB\le N\). For a real start \(X\) and \(L\mid D\) put
\[
 F(X)=N\sum_{y\in[X,X+B)\bmod N}\mu_y,\qquad
 P_{m,L}(X)=L^{-1}\sum_{j=0}^{L-1}e(mj/L)F(X+jN/L).
\]
Here \(e(t)=\exp(2\pi it)\). Integration below uses the probability measure \(dX/N\). Both functions are constant on the interiors of grid intervals of length \(1/D\); at each grid point their values equal the limit from the left. Consequently all energies in the proof are also exact discrete energies on \(\mathbb Z/(ND)\), with uniform grid labels \(t=DX\). For the discrete Fourier convention with negative analysis phase, the operator keeps precisely \(h=-m\bmod L\).

**Bound.** For fixed \(0<\epsilon<1/4\), sufficiently large \(N\), any dyadic \(1\le L\le N^{1/4-\epsilon}\) and any \(m\bmod L\),
\[
       \inf_{c\in\mathbb C}\mathbb E_X |P_{m,L}(X)-c|^2
                   \gg \frac{N^{1-\epsilon}}{rL^2}.
\]
In particular its ratio to \(B\) tends to infinity uniformly throughout the stated levels. The \(B\) scale comes from a first factor harmonic of amplitude \(\asymp\sqrt B\) at a favorable width. Subtracting a known DC component does not affect the bound.

### Separation of jumps

The support \(\mathcal S=\{y:\mu_y>0\}\) has \(O(r\sqrt N)\) points, and \(\mu_y\le4/S\). Distinct square roots count with their multiplicities in this mass. For any nonzero integer residue \(k\bmod N\), the number of pairs \(y,y'\in\mathcal S\) with \(y'-y=k\bmod N\) is \(N^{o(1)}\), **uniformly in the representative of \(k\)**. To see this, take numerators \(v,v'=O(r\sqrt N)\). The two signs give an equation of the form
\[
                    v^2\pm(v')^2=\pm Dk+bN.
\]
There are \(O(1+r^2)\) possibilities for \(b\) because the left side ranges over an interval of length \(O(r^2 N)\). Although the center of the \(b\)-interval moves with \(k\), every successful right-hand side is nonzero and \(O(r^2N)\) in absolute value. Factorization of a difference of squares, or the sum-of-two-squares divisor bound, gives at most \(O(\tau(|\pm Dk+bN|))=N^{o(1)}\) solutions per \(b\). No calculation of the divisors is required in the counting argument.

Let \(T=\lfloor N^{1/2-\epsilon}/L\rfloor\). Each mass site \(y\) gives \(L\) possible departing jumps at \(y-jN/L\) and \(L\) possible entering jumps at \(y-B-jN/L\), modulo \(N\). Discard \(y\) if any one of its departing jumps lies within distance \(2T\) of another departing jump or any entering jump. It suffices to consider the relative translate \(j\), since changing the first translate permutes the other translates.

Except for the departing jump compared with itself, a comparison involving the same original site is automatically far. Its other departing translates are at distance at least \(N/L\), and the closest entering translate is at distance \(B\) here, since \(N/L>2B\) and \(B>2T\) for sufficiently large \(N\). For two different original sites the difference \(k\bmod N\) is nonzero. For each of the \(L\) relative translates and either offset \(0,B\), at most \(4T+2\) integer difference classes can lie within circular distance \(2T\) of the required real offset. The pair bound therefore discards at most
\[
                        O(L(T+1))N^{o(1)}
                              \le N^{1/2-\epsilon+o(1)}
\]
original sites. Their mass is \(o(1)\). Write \(J\ll r\sqrt N\) for an upper bound on the original support size. Removing also sites of mass less than \(1/(4J)\) leaves at least half the total mass at separated sites.

### Lower bound independent of phase

At each retained departing jump and each of its \(L\) translates the complex jump has magnitude \(N\mu_y/L\). The phases can differ between translates. At least one of the two adjacent constant values has distance at least \(N\mu_y/(2L)\) from any prescribed \(c\). Its constant interval has at least length \(T\) measured away from the jump, since no other entering or departing jump is within \(2T\). These intervals are disjoint up to endpoints. Summing and using Cauchy–Schwarz,
\[
 \mathbb E_X |P_{m,L}(X)-c|^2
     \ \ge\ \frac{TN}{4L}\sum_{\rm retained}\mu_y^2
     \ \ge\ \frac{TN}{16LJ}.
\]
The displayed bound follows from \(T\asymp N^{1/2-\epsilon}/L\). This applies to any choice of the phase \(m\), including the class containing DC. Positivity of the original per-site masses and isolation are what ensure the jump cannot cancel locally.

### What this says about a search

A binary tree which keeps every class with centered energy above a fixed constant times \(B\) keeps all \(L\) nodes up to \(L\) of order \(N^{1/4-\epsilon}\), even with exact energy evaluations. Already \(\epsilon=1/8\) gives a polynomial number of surviving nodes. This analysis leaves room for decisions using **relative phases across readings**, signed combinations with additional structure, and other search orders. It establishes no lower bound on integer factorization.
