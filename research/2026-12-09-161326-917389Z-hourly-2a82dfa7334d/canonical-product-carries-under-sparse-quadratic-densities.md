# Canonical product carries under sparse quadratic densities

Let \([n]=\{0,\ldots,n-1\}\), \(n\ge2\), and let \(w:\mathbb Z/n\to[0,1]\) have total weight at most \(J\), with \(1\le J\le n\). Write \(\rho=J/n\). The products below use canonical integer representatives before taking a floor. Under the uniform input law the two weighted carry probabilities satisfy
\[
\begin{array}{ll}
 T=\lfloor(XY+C(X,Z))/n\rfloor\bmod n:
     &\mathbb E w(T)\le \rho(3+\log(1/\rho)),\\[2mm]
 T=\lfloor(X^2+C(Z))/n\rfloor+A(Z)\bmod n:
     &\mathbb E w(T)\le\sqrt{\rho}+\rho .
\end{array}                                                        \tag{1}
\]
Here \(X,Y\) are independent uniform elements of \([n]\), independent of \(Z\). All offsets are arbitrary integers. For the first line it suffices that \(X\) is uniform and \(Y\) is uniform conditional on \((X,Z)\). In particular jointly surjective affine coordinates of a uniform residue vector give the required independent coordinates, since the fibers have equal size. One may also use a weight depending on \(Z\) when \(X,Y,Z\) are independent and the weight bound holds at each \(Z\).

## Counting the fibers

Fix \(X=x>0\) and the offset in the first line. As \(y\) runs through \([n]\), the integer quotient ranges across fewer than \(n\) steps, so each residue of the quotient corresponds to at most one integer value. Its preimage is an interval of at most \(\lceil n/x\rceil\) integers. The conditional weighted probability is at most \(\min(1,\rho+J/x)\). Charge \(x=0\) at most \(1/n\). The decreasing function \(\min(1,J/t)\) has integral \(J(1+\log(n/J))\) on \([0,n]\). Comparing the sum over \(x\ge1\) to that integral proves the first line of (1). For integral \(J\) and zero offset, the first \(J\) outputs contain every pair \(xy<nJ\). At \(x\ge J\) at least \(nJ/x\) values of \(y\) satisfy this inequality.

For the diagonal, condition on \(Z\) and view the same quotient as a function of real \(x\in[0,n-1]\). Its integer span is at most \(\lceil(n-1)^2/n\rceil<n\), so each residue has at most one interval of preimages. Its integer-point count is at most one plus its real length. The total contribution of these additive ones to the weighted count is at most \(J\). Put \(v=x^2/n\) and \(f(v)=w(\lfloor v+C/n\rfloor+A\bmod n)\). Its integral over any full period of length \(n\) is at most \(J\), and \(0\le f\le1\). On \([0,(n-1)^2/n]\) its integral against the decreasing weight \(\sqrt n/(2\sqrt v)\) is at most the integral of that weight on \([0,J]\), since moving any available mass closer to zero can only increase the integral. The real lengths therefore contribute at most \(\sqrt{nJ}\). This proves the second line. For integral \(J\) and zero offsets, the first \(J\) outputs contain all \(x<\sqrt{nJ}\), attaining the leading scale.

Even with arbitrary dependence between uniform \(X,Y\), the exact largest possible probability of \(\lfloor XY/n\rfloor=0\) is
\[
                         \frac{\min(n,\lceil2\sqrt n\rceil)}{n}.       \tag{2}
\]
Indeed put \(t=\lceil2\sqrt n\rceil,\ a=\lfloor t/2\rfloor,\ b=\lceil t/2\rceil\). Then \(ab=\lfloor t^2/4\rfloor\ge n\). Every \(XY<n\) has \(X<a\) or \(Y<b\), of total probability at most \((a+b)/n\). For equality, reverse the first \(k=\min(n,t)\) residues by setting \(Y=k-1-X\) there, and fix the others. This preserves uniform marginals and all \(k\) designated products are at most \((k-1)^2/4<n\).

## Fejér labels, sparse lifts and verified readouts

For a unit \(s\bmod n\) and width \(1\le B\le n\), the weight of label \(a\) at carry \(t\) is \(w(t)=K_B(st/n-a/B)\), where \(K_B(v)=B^{-2}|\sum_{j=0}^{B-1}e^{2\pi i jv}|^2\). Its total on the grid is \(n/B\), since only equal indices in the expanded square survive the sum over \(t\). Thus (1) applies with \(\rho=1/B\), uniformly in the label and the unit stride. For a deterministic bin use \(J\) equal to its number of residues. [Fejér-label law](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank)

Assume now that \(n\) is odd and its least prime divisor exceeds \((64S)^2\). A nonnegative nonzero sum of \(S\) affine quadratic phases on the full uniform input space, normalized to mean one, has density \(g\le2S\). Indeed distinct quadratic/linear coefficient pairs have complete inner product at most \(1/\sqrt{p_{\min}}\) in absolute value. Their Gram matrix has off-diagonal row sum below \(1/64\), whereas every inner product of a phase with \(g\) is bounded by one. Inverting the Gram estimate bounds each grouped coefficient by two. Consequently each right side of (1), and the upper bound in (2) whenever the original coordinates have uniform marginals, can be multiplied by \(2S\) under this lift. The fiber estimates are applied to the original uniform measure before tilting. [Full-space Gram and coefficient bounds](cold-replica-lags-and-fejer-labels-under-sparse-quadratic-lifts.md#the-zero-and-cofactor-atoms)

For an odd \(n\) with at least two distinct prime factors, put \(L=\lceil\log_2(2n)\rceil\ge8\) and suppose also that \(p_{\min}>(2L)^4\). At the useful replica power \(4D_*^2\log(2L)\le m\le8D_*^2\log(2L)\), with \(D_*\) the largest whole prime power of \(n\), the globally normalized unit-low lag \(W\) has \(\Pr(W=0)\ge7/8\). Its Fejér label at zero therefore has probability at least \(7/8\) at every stride. If \(U\) is the appropriate tilted bound from (1) for the zero label, the total variation distance is at least \(7/8-U\) whenever \(U<7/8\). A deterministic bin containing zero gives the same test. [Cold lag law and power interval](cold-replica-lags-and-fejer-labels-under-sparse-quadratic-lifts.md)

More generally let a public computation, possibly randomized, obtain any nonlinear readout of one lifted vector and verify a proposed factor. Write \(v(x)\in[0,1]\) for its success probability conditional on that vector, including its own randomness. Then \(\mathbb E_g v\le2S\,\mathbb E_{\rm unif}v\). A verified success probability of at least \(\gamma\) under the lift therefore gives at least \(\gamma/(2S)\) by running the identical computation on a uniform vector. Given an executable readout and decoder of bounded cost, independent uniform trials take at most \(2S/\gamma\) attempts in expectation. This comparison concerns one input vector per trial and retains the computational cost of its readout. The canonical integer carries in (1) use coefficient one on the product or square and the displayed independence conditions.

The carry bounds and their use with the cold replica law were developed in discussion with ROOT and the replica reviewers.
