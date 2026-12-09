# What one polynomial mask keeps from a fresh signed record

Fix distinct odd primes \(p,q\), \(N=pq\), and a successful public table selecting period \(p\) in the signed spatial experiment. For every fresh record, \(X\) is uniform modulo \(N\) and \(\mathbb E[\sigma\mid X=x]=(\frac{x}{p})\), where \(\sigma\in\{-1,1\}\). A measurement at a requested address chooses an integer polynomial \(F\) of degree at most \(d\) and a cyclic interval \(I\subseteq\mathbb Z/N\), then records the two labeled bits
\[
                   \big(\sigma,\ 1_I(F(X)\bmod N)\big).
\]
The address, the full input, the public table, and previous readings may all enter this choice before the fresh \(X\) is drawn. The record exposed to this reader consists of the two bits. [Exact spatial experiment](isolating-one-divisor-in-the-ordered-fourier-bit-test.md)

For \(d\ge1,\ 2d<p\), its distance in total variation from the same mask bit accompanied by a fresh independent fair sign is at most
\[
                    (2+\log N)(3d-2)/\sqrt p.                 \tag{1}
\]
The estimate applies to linear Fourier phase intervals and to thresholded polynomial chirps. For \(T\) successive measurements on independent records, the full transcript distance is bounded by \(T\) times (1), also for adaptive choices and randomized masks. Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If \(p,q\asymp\sqrt N\) and \(T,d\le\exp(O(Q_N))\), the change in the probability of any output event caused by retaining these signs is at most \(N^{-1/4+o(1)}\). This is smaller than any inverse-quarter advantage \(\exp(-C Q_N)\) for fixed \(C>0\).

To prove (1), write \(e_m(t)=\exp(2\pi i t/m)\). For every \(k\bmod N\), CRT expresses \(\mathbb E[\sigma e_N(kF(X))]\) as the product of a \(p\)-average and a \(q\)-average. The latter has magnitude at most one. The former is \(p^{-1}\sum_x(\frac{x}{p})e_p(P(x))\), with \(P=kq^{-1}F\bmod p\). If \(P\) is constant the average is zero. Otherwise let \(h=\deg P\). Counting square roots modulo \(p\) gives the unnormalized identity
\[
       \sum_x\Big(\frac{x}{p}\Big)e_p(P(x))
          =\sum_y e_p(P(y^2))-\sum_x e_p(P(x)).
\]
The additive Weil bound applies to degrees \(2h\) and \(h\), both positive and below \(p\). Their bounds add to \((3h-2)\sqrt p\), including \(h=1\). This treats all \(k\), regardless of common factors with \(N\). [Weil bound, Theorem 3.2 in Kowalski's notes](https://people.math.ethz.ch/~kowalski/exponential-sums-elementary.pdf#page=33)

The normalized Fourier coefficients of the interval have absolute sum at most \(2+\log N\), by the geometric sum bound \(1/(2\|k\|_N)\) off zero. Fourier expansion therefore bounds \(|a|=|\mathbb E[\sigma\,1_I(F(X))]|\) by (1). The sign has mean zero. In the four joint cells the differences from an independent fair sign are \(a/2,-a/2,-a/2,a/2\), in an appropriate order. Their total variation is exactly \(|a|\). Conditional on any shared history, the next fresh record still obeys the same estimate, so successive couplings give the stated transcript bound. The comparison experiment is public: it can sample its mask bit using a fresh uniform residue and attach an independent coin.

There is a stronger bound when \(F\) is nonconstant modulo \(q\) and \(d<q\). At \(q\nmid k\), the untwisted \(q\)-average is at most \((d-1)/\sqrt q\) by the same additive estimate. At the nonzero modes \(q\mid k\), the interval coefficients sum in absolute value to at most \((1+\log p)/q\), by substituting \(k=qj\) in the geometric sum bound. The zero mode contributes zero. Thus (1) can be replaced by
\[
  \frac{3d-2}{\sqrt p}\left(\frac{1+\log p}{q}
                      +\frac{(d-1)(2+\log N)}{\sqrt q}\right).
\]
For an affine mask with unit slope this is at most \((1+\log p)/(q\sqrt p)\). If all nonconstant coefficients vanish modulo \(q\) but some survive modulo \(p\), their common gcd with \(N\) already gives \(q\).

Keeping the full location changes what can actually be measured. On a unit record \(\sigma=\chi_p(X)\) exactly. Each public table unit satisfies \(\chi_p(u_i)=(-1)^{e_i}\) by the construction. Consequently from this one record we can label any requested collection of locations \(Xz^2\prod_i u_i^{a_i}\), for public units \(z\) and bit vectors \(a\), with the exact corresponding signs \(\sigma(-1)^{e\cdot a}\). These locations share the initial \(X\). Whether an observer can turn such joint information into an on-demand half-bin prediction remains open.

The transcript estimate establishes how little **additional** information the signs carry for this specified two-bit reader. It leaves open procedures retaining full spatial addresses, applying several masks to one shared record, or choosing other arithmetic functions. The comparison experiment also knows \(N\); the estimate bounds a difference of success probabilities and does not bound its own ability to factor.
