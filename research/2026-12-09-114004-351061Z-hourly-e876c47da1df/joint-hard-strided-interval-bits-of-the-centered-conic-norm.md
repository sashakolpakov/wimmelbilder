# Joint strided interval tests of the centered conic norm

Let \(n=pq\) for distinct odd primes, \(M=n^2\), and \(L=\lceil\log_2(2n)\rceil\). The primes need not be supplied or comparable. Write \([v]_m\) for the representative in \([0,m)\), \(e_m(v)=\exp(2\pi iv/m)\), and let \(U\bmod M\) have probability \(|\sum_{z^2=1\bmod M}e_M(Uz)|^2/(4M)\). Put \(u=[U]_n,\ r=[u^2]_n,\ y=\lfloor[U^2]_M/n\rfloor\). For any fixed \(d\ge1\), supply arbitrary binary integer slopes \(a_i\) and intervals \(I_i\) in the cyclic order modulo \(n\). There is an exact sampler for
\[
             \big(u,\ \mathbf1_{I_i}([a_i y+b_i]_n),\ 1\le i\le d\big)
\]
in expected bit work polynomial in the written input for fixed \(d\). The slopes are fixed before drawing \(u\); offsets \(b_i\) may also be computed from \(u\) in polynomial work. In particular the high digit of \([a_i U^2+c_i]_M\) uses \(b_i=\lfloor(a_i r+c_i)/n\rfloor\), with the carry included. Since \(U^2\) has the full centered dual-norm law, these are joint hard tests of that law. The correction below uses a proposal from the uniform high digit and a random test for a nonconstant Fourier term of the proposed output event. It arose in discussion with ROOT. [Centered norm identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md) and [one ordered partition and its conditional spectrum](coarse-high-digit-bins-of-the-centered-conic-norm.md)

## Conditional law and output probabilities

The digit \(u\) is exactly uniform modulo \(n\). Indeed \(M\Pr(U=v)=\sum_Z2^{-b_Z}e_M(vZ)\), with \(Z=0,\pm2\) independently on each of \(p^2,q^2\), combined by CRT, and \(b_Z\) the number of nonzero components. The nine \(Z\)'s are distinct modulo \(n\); only \(Z=0\) contributes when summing \(v=u+nj\) in \(j\). Conditional on \(u\), each \(j\bmod n\) has mass \(M\Pr(U=u+nj)/n\), and \(y=[\lfloor u^2/n\rfloor+2uj]_n\).

Draw \(u\) once. If \(u=0\), return \(y=0\) through the tests. Any proper \(\gcd(u,n)\) or \(\gcd(a_i,n)\) gives both primes. A zero slope gives a deterministic bit. With supplied factors, a direct conditional draw proposes uniform \(j\) and accepts with probability \(M\Pr(U=u+nj)/4\); each attempt succeeds with probability \(1/4\). Here \(M\Pr(U=v)\) is the product over \(P=p^2,q^2\) of
\[
             1+\cos\!\left(4\pi (M/P)^{-1}v/P\right),
\]
where the inverse is taken modulo \(P\). We can therefore assume that \(u\) and every remaining slope are units. As \(j\mapsto y\) is a permutation, the true conditional density relative to uniform \(y\) lies between \(4/n^4\) and \(4\): for odd \(P\), \(1-\cos(\pi/P)\ge 2/P^2\). Its Fourier moment \(m_k=\mathbb E[e_n(ky)\mid u]\) has modulus at most one. Summing over \(j\) in the nine-term expansion gives, for \(k\ne0\),
\[
                 m_k\ne0\quad\Longleftrightarrow\quad
                 (ku)(ku-1)(ku+1)=0\bmod n .                                      \tag{1}
\]
In fact precisely the address \(Z=-2ku\bmod n\) survives when (1) holds. In this test the reduction is modulo the squarefree \(n\); the surviving phase above it uses the full CRT lift modulo \(M\).

For an output word \(o\), let \(J_i\) be \(I_i\) or its complement according to its bit. The event is the intersection of \([a_i y+b_i]_n\in J_i\). Write \(q_o\) for the uniform probability and \(t_o\) for its true probability conditional on \(u\). Sample a proposal \(o\) by applying the tests to one uniform digit. Compute \(q_o\) as a rational number by counting the sites in the proposed cell. One integer quotient per axis enforces the interval inequalities on \(a_i y+b_i\) modulo \(n\); a wrapped interval splits in two. These are bounded fixed-dimensional lattice counts, with one lift per site in each disjoint piece. A proposed cell has \(q_o\ge1/n\). The density bound gives \(4/n^4\le t_o/q_o\le4\).

## A random Fourier test and its exact correction

Use the normalized Fourier coefficients of \(\mathbf1_{J_i}\). At \(k=0\) their modulus is at most \(w(0)=1\). For each nonzero \(k\), set \(w(k)=2^{-j}\) on the shell \(2^j\le\|k\|_n<2^{j+1}\), with \(\|k\|_n\) the least absolute residue. Geometric summation gives the bound \(|\widehat{\mathbf1}_{J_i}(k)|\le1/(2\|k\|_n)\le w(k)\), also for circular intervals. Put \(A_1=\sum_k w(k)\le1+2L,\ A=A_1^d\). Draw independently \(k_i\) with mass \(w(k_i)/A_1\) by choosing a dyadic shell and then a uniform site. Set \(k=\sum_i a_i k_i\bmod n\), and declare a hit when \(k\ne0\) and (1) holds. Let \(P_H\) be the probability of a hit for this fixed \(u\). Fourier expansion of the product of the interval indicators gives the deterministic bound
\[
                          |t_o-q_o|\le A P_H .                                      \tag{2}
\]
The offsets contribute only phases. Terms with combined \(k=0\) contribute equally to \(q_o,t_o\), including relations between distinct strides. Every other surviving term has modulus bounded by its product of envelope weights. The proposal for testing (2) is independent of the offsets, the cell and \(u\).

Perform \(m=\lceil32 A L/q_o\rceil\) independent tests, stopping at the first hit. Their hit probability is \(\theta=1-(1-P_H)^m\). On a miss, accept \(o\) with probability \(1/8\). On a hit, compute the exact correction coin of probability
\[
                       \frac18\left(1+\frac{t_o/q_o-1}{\theta}\right).             \tag{3}
\]
To verify that it is a probability, set \(x=A P_H/q_o\). For \(0<x\le1/2\), \(\theta\ge1-e^{-2x}\ge x\), and (2) applies. For \(x>1/2\), \(1-\theta\le e^{-16L}<4/n^4\le t_o/q_o\), and \(\theta\ge1/2\), \(t_o/q_o\le4\) give the upper bound in (3). If \(P_H=0\) then (2) gives \(t_o=q_o\) and the hit branch is never used. The total acceptance probability conditional on the proposal is \(t_o/(8q_o)\). Repeat rejected attempts at the same \(u\) with fresh randomness. Each attempt has acceptance \(1/8\), and the accepted word has precisely the desired law.

## Computation on a hit and expected work

If \(ku\) is any residue other than the global \(0,\pm1\bmod n\) satisfying (1), the gcd with \(n\) of one of \(ku,ku-1,ku+1\) gives a proper factor. Since \(u\) is a unit and \(k\ne0\), the remaining hits occur at \(ku=1\) or \(-1\bmod n\). At such a hit trial division through \(\sqrt n\) suffices to acquire both primes.

With the factors, compute \(P_H\) by summing over its eight nonzero CRT frequencies. On a fixed choice of dyadic shells and signs of the \(k_i\), the product proposal weight is constant. Counting the tuples in that box with the specified combined \(k\) is a fixed-dimensional lattice count with one quotient for the congruence. There are \(O_d((1+L)^d)\) boxes. Thus \(P_H\) is obtained exactly as a rational of polynomial bit size. Compute \(t_o\) to any absolute precision from the nine Fourier terms of the conditional density in \(y\). Each term requires the sum of a single character over the same fixed-dimensional cell used for \(q_o\). Introduce a further coordinate for the character's least residue and its quotient. On that coordinate divided by \(n\), a Taylor polynomial for \(\exp(2\pi i z)\) of degree \(O(L+b+1)\) suffices for absolute \(2^{-b}\) error after summation. Polynomially weighted fixed-dimensional lattice counting supplies the resulting moments. [Affine-orbit summation with binary characters and interval constraints](affine-orbit-traces-of-products-of-rational-phases.md)

On a hit \(P_H\ge(1/(nA_1))^d\) from any one witnessing tuple. Also \(m=O(n A L)\). With \(b+O_d(L+\log(2+L))\) working bits, interval arithmetic and binary powering evaluate (3) to \(2^{-b}\) absolute error, increasing the absolute guard constant as necessary. One can use the Lipschitz bound \(m\) for powering on \([0,1]\) and the lower bounds on \(q_o,\theta\). A fresh uniform binary fraction implements the coin exactly, with an \(O(2^{-b})\) chance of needing more precision. These high-precision and lattice-counting costs are polynomial in the written size for fixed \(d\).

The expected test count per attempt at any \(u\) is at most \(\sum_{o:q_o>0}q_o m\le 2^d(32 A L+1)\). To charge trial division, average over the uniform unit \(u\). For every fixed proposed frequency tuple and its combined \(k\), there are at most two such \(u\) giving \(ku=\pm1\). Conditional on \(u,o\), a union bound over its \(m\) tests applies. Summing \(q_o m\) using the same cellwise bound and then averaging the common frequency proposal bounds the probability of a trial-division hit by \(2^{d+1}(32 A L+1)/\varphi(n)\). For a product of two odd primes \(\varphi(n)\ge4n/9\), which pays even the numerical \(\sqrt n\) trial bound. The success probability per attempt is \(1/8\) for every \(u\), so averaging the repeated work costs a further factor of eight. This proves the expected bound without presupposing the factors on ordinary calls. The result samples the fixed joint tests; allowing the slopes to depend on the realized low digit would change the last probability bound.

## Adaptive tests with polynomial strides in the low digit

At each node of a binary decision tree of depth at most \(d\), allow the next stride to be a polynomial \(s(T)\in(\mathbb Z/n)[T]\) evaluated at \(T=u\). Its coefficients are fixed for that node before drawing \(u\). Charge the numerical maximum degree \(D\) and the work to evaluate the supplied polynomials. The offset and the two interval endpoints at each node may be arbitrary polynomial-time functions of \(u\) and the previous bits. The sampler returns \(u\) and the entire path, in expected bit work polynomial in the input size and \(D+1\) for fixed \(d\).

To generate a proposal, run the tree on one uniform high digit. For the resulting path \(o\) and fixed \(u\), the event that a digit follows this path is exactly the intersection of its chosen interval tests or their complements. Its uniform and true probabilities are therefore the same cell counts and weighted counts as above, with the path's strides evaluated at \(u\). Nonunit and zero strides can be retained: the quotient constraints still give one lift per site, and in (2) every term with combined frequency zero still cancels. Use the path-specific combined frequency for each test and its corresponding hit probability in (3). The dyadic proposal for the individual Fourier indices remains universal. Conditional on \(u\), multiplying each proposal mass by its acceptance again gives \(t_o/8\). This also covers paths shorter than \(d\), or they may be padded with constant tests.

It remains to bound public hits despite the dependence on \(u\). Fix a path and the individual Fourier indices \(k_i\) drawn from the dyadic proposal. Write \(s_i(T)\) for the stride polynomial at its \(i\)-th node. A public hit requires that one of
\[
                      T\sum_i k_i s_i(T)-1,\qquad T\sum_i k_i s_i(T)+1
\]
vanish at \(T=u\bmod n\). For each sign, the polynomial has nonzero constant term modulo both primes. Its degree is at most \(D+1\), so it has at most \((D+1)^2\) roots modulo \(pq\) by the field root bound and CRT. In the union bound, for each path first replace \(q_o(u)m_o(u)\) by \(32AL+1\), treating empty cells as zero contribution. One can then average over all uniform unit \(u\) with the fixed path and independent index proposal. Summing over at most \(2^d\) paths gives trial-division probability at most \(2^{d+1}(32AL+1)(D+1)^2/\varphi(n)\) per attempt. This pays the numerical trial division at polynomial expected cost under the stated degree charge. The remaining hits give both factors by the same gcd test.
