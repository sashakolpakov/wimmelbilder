# Exact joint measurements of the high digit of the centered norm

Let \(n>1\) be odd, \(M=n^2\), \(e_m(x)=\exp(2\pi ix/m)\), and \(F_n(a)=\sum_{z^2=1\bmod M}e_M(az)\). Draw \(U\) with probabilities \(|F_n(a)|^2/(M2^{\omega(n)})\). Put \(u=[U]_n\) and \(y=\lfloor[U^2]_M/n\rfloor\), using least nonnegative representatives. The centered dual norm of the conic Fourier measurement has law \(U^2\). The results below sample \(u\) together with observations of this one \(y\). They apply to every odd input using expected bit complexity. [Centered norm identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md)

## A conditional character and its arithmetic cost

The low \(u\) is uniform. Writing \(U=u+nj\), \(c=\lfloor u^2/n\rfloor\), one has \(y=c+2uj\bmod n\). At fixed \(u\), the density of \(j\) with respect to uniform measure is the sum of \(2^{-a_Z}e_M(uZ)e_n(jZ)\) over the CRT residues \(Z\bmod M\) taking values \(0,2,-2\) at each whole prime power dividing \(M\), where \(a_Z\) counts the nonzero components. This follows by expanding the squared pair of phases at each prime power. Reductions of all the addresses modulo \(n\) are distinct and only the all-zero choice has zero reduction. This also proves uniformity of \(u\). [Conditional spectrum and digit carry](coarse-high-digit-bins-of-the-centered-conic-norm.md)

To compute \(m_k(u)=\mathbb E(e_n(ky)\mid u)\), put \(w=[-2ku]_n\). If \(n\nmid w(w-2)(w+2)\), return zero. Otherwise the gcds of \(n\) with \(w,w-2,w+2\) are pairwise coprime and have product \(n\). They specify which whole prime powers carry each label, since \(n\) is odd. Lift the labels by CRT on the squares of these three gcds to obtain \(Z\bmod M\). Orthogonality on \(j\) gives
\[
                   m_k(u)=2^{-a_Z}e_n(kc)e_M(uZ).
\]
Compute \(a_Z\) by factoring the product of the two nonzero blocks by trial division. For any supplied list of \(s\) frequencies independent of the fresh uniform \(u\), even if the list was drawn at random, a prime \(p\mid n\) enters one of those blocks only if \(ku=\pm1\bmod p\) for some listed \(k\). This has probability at most \(2s/p\). Trial division to exhaustion at a nontrivial match costs at most the largest prime involved times a bit polynomial. Summing over frequencies gives \(O(s\log n)\) expected numerical prime work, with ordinary polynomial bit factors. The formula includes nonunits and \(k=0\).

There is also a construction of a single trial high digit with the same conditional moments at every listed frequency. Find all primes occurring in \(\gcd(n,\prod_k((ku)^2-1))\) and take their whole powers in \(n\). On each of these prime powers draw the true high \(j\) conditional on \(u\); on the coprime remainder draw \(j\) uniformly. Indeed at \(p^e\parallel n\), putting \(P=p^{2e}\), the true density on \(j\bmod p^e\) is
\[
                1+\cos(4\pi [(M/P)^{-1}(u+nj)]_P/P).
\]
Its mean is one and uniform rejection with envelope two is exact. On an unexposed prime a listed frequency has either local mean one for the \(j\)-dependent exponential, or mean zero for both the true and uniform laws: neither of the two nonconstant phase labels can match. The product across prime powers proves the assertion. One can run any channel on this trial digit when, for every output, the likelihood as a function of the true digit has Fourier support in this common list. Equality of expectations of all those likelihoods gives equality of the joint output law.

## Frequencies selected by the proposed output

Suppose a finite channel gives output \(o\) at a supplied digit \(x\) with likelihood \(L_o(x)\). Thus \(L_o\ge0\) and \(\sum_o L_o(x)=1\) at every site. It can be run at a uniform digit. Write \(q_o=n^{-1}\sum_x L_o(x)\). For any realized output from the uniform experiment, suppose its normalized likelihood has an accessible list of at most \(s\) distinct terms
\[
                           L_o(x)/q_o=\sum_{k\in K_o} b_{o,k}e_n(kx).
\]
Charge the cost of producing this list and evaluating the coefficients with certified absolute error. Each \(|b_{o,k}|\le1\) by positivity. The channel can use the full input \(n\) in its design and prior replies in its decisions. Its design here is independent of the sampled low \(u\).

Draw \(u\) uniformly, and independently propose \(o\) by running the channel at a separate uniform digit. An output with \(q_o=0\) is never proposed. Accept the pair with probability
\[
             \frac1s\sum_{k\in K_o} b_{o,k}m_k(u)
                 =\frac{\mathbb E[L_o(y)\mid u]}{s q_o}.
\]
This lies in \([0,1]\) and is real. The proposal mass cancels \(q_o\); at each \(u\) the total acceptance probability is \(1/s\). Repeat with fresh pairs after a rejection. The accepted pair has exactly the required joint law. Only the frequencies of the proposed output are tested, regardless of the size of the union of the lists for different outputs. The preceding expected arithmetic bound applies because this proposal is independent of \(u\). Once the factors of the matched blocks are known, use a fresh uniform binary fraction and refine the finite Fourier sum to decide acceptance. \(b+O(\log(2s))\) absolute working bits suffice for each normalized coefficient and unit-modulus phase to compare at error \(O(2^{-b})\); an unresolved comparison at that precision has probability \(O(2^{-b})\). This gives polynomial expected work in \(s,\log n\) and the usual list-generation, channel and precision-cost bounds if those are polynomial.

For example, consider a depth-\(d\) binary decision tree, accessed along a path, in which the two reply probabilities are \((1\pm\cos(2\pi(kx/n+\phi)))/2\). The integer carrier \(k\) and the phase \(\phi\) may be chosen using all previous replies. Suppose \(\phi\) is dyadic with ordinary bit height at most \(H\). Each leaf has at most \(3^d\) frequencies, obtained by multiplying the factors of its likelihood and grouping coincident residues modulo \(n\). The sum of absolute coefficients before normalization is at most one. A reachable leaf has at least one grid site where all its factors are positive. There each factor is a squared sine at distance at least \(1/(2n2^H)\) from an integer in its argument measured in turns, after absorbing a shift by a half if needed for a squared cosine. Since \(|\sin(\pi t)|\ge2\|t\|\), this gives \(q_o\ge n^{-1}(n2^H)^{-2d}\). The zero Fourier coefficient gives \(q_o\) numerically with \(O(d(\log n+H)+\log n)\) guard bits beyond the requested normalized precision, with an absolute constant factor. Hence the whole transcript together with \(u\) is attainable in expected time polynomial in \(3^d,\log n,H\) and the bit cost of traversing the tree. With a common public carrier \(k_0\) and pathwise choices \(k=\ell k_0\), \(\sum|\ell|\le J\), collecting terms successively uses at most \(2J+1\) frequencies per partial path. This variant costs polynomial in \(J,d,\log n,H\).

These outputs are measurements of the same latent digit. In particular, an adaptive transcript uses the product of its conditional likelihoods. Asking for separate marginal draws with a common uniform random number does not establish this product law. The eligible-frequency estimate also makes the access condition explicit: choosing \(k=u^{-1}\) at a visible unit low would hit every input prime.
