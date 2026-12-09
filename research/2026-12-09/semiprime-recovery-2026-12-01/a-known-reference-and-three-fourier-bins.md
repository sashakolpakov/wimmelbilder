# A known reference and three Fourier bins for factoring

A public multiple of an odd semiprime has two difference-of-squares representations in a specified interval. One is known. The other yields the factors, at every ratio of their sizes. The known representation serves as a reference in a Fourier measurement: changing one real sign at the unknown location switches the probability of the zero bin between \(0\) and \(2/3\). The detector needs only three output bins. The sign mask and the test for a proposed location both take polynomial time. The open cost is producing the distribution after folding the marked integers into the three bins.

This uses Fermat's difference of squares, the classical idea of applying it to a public multiple, and interference with a known reference. The earlier public padding of a periodic signed signal preserves its hidden period and spectral divisor. Here the signal is a predicate on integer traces, with a different access requirement. [Lehman on Fermat multipliers](https://doi.org/10.1090/S0025-5718-1974-0340163-2) · [Reference design in Fourier imaging](https://arxiv.org/abs/1901.06453) · [Earlier period padding](balanced-period-fourier-reduction.md)

## The two locations

Screen for factors 2 and 3, primality, and perfect squares using integer arithmetic. Write \(K=\lceil\log_3N\rceil\) and \(M=3^K N\). The exponent is computed by integer comparisons, and \(M<3N^2\). Mark a positive integer \(B\) if
\[
                    M\le B^2\le 4M/3,\qquad B^2-M=s^2
\]
for a nonnegative integer \(s\). Marking is a polynomial-bit membership test on an interval of size \(O(N)\). A mark corresponds to the unordered pair \(x=B-s,\ y=B+s\) of factors of \(M\). Its ratio is at most 3, since \((x+y)^2/(4xy)\le4/3\) is equivalent to \(1/3\le y/x\le3\). All factors are odd, so the converse gives an integer trace.

Each unordered pair \(u<v,\ uv=N\), has exactly one marked lift. To prove this, assign \(x=3^i u,\ y=3^{K-i}v\), without requiring an ordering of \(x,y\). Take the integer \(i\) nearest to \((K+\log_3(v/u))/2\). The center lies in \([0,K]\) and the result has the required ratio. A rounding tie would require \(v/u\) to be an integer power of 3, impossible for two distinct integers coprime to 3. Conversely, stripping the powers of 3 from a marked pair recovers \(u,v\). Each trace determines its pair through the square test, so no two lifts collide as integers.

The trivial split \(1,N\) has the explicit location \(B_0=(3^K+N)/2\), which is nonzero modulo 3. Every nontrivial split has \(0<i<K\). At \(i=K\) the ratio \(3^K u/v\) is at least \(u^2>3\), and at \(i=0\) the opposite ratio exceeds 3. Both padded factors are therefore divisible by 3 and their trace is \(0\bmod3\).

For a semiprime with distinct primes there is now exactly one known mark \(B_0\) and one useful mark \(B_1\), regardless of the factor ratio. For an odd nonsquare composite the total mark count is \(\tau(N)/2\), including exactly one trivial mark. A useful mark yields a proper divisor by computing \(s\), stripping powers of 3 from \(B-s\), and checking divisibility of \(N\).

## A binary mask and a reference

Keep weight \(+1\) at \(B_0\). At a useful mark \(B\), the mask for bit \(i\) assigns weight \((-1)^{\operatorname{bit}_i(B)}\). At all other locations the weight is zero. Sum weights in each residue class modulo 3, obtaining three real amplitudes \(a_0,a_1,a_2\). The proposed detector law is
\[
 \Pr(J=j)=\frac{\left|\sum_{r=0}^2 a_r\exp(-2\pi i jr/3)\right|^2}
                   {3\sum_{r=0}^2a_r^2},\qquad j=0,1,2 .
\]
When the useful mark is unique, \(a_0=w\in\{-1,+1\}\), \(a_{B_0\bmod3}=1\), and the remaining amplitude is zero. Parseval gives denominator 6. Thus
\[
 \Pr(J=0)=\frac{(1+w)^2}{6}
 =\begin{cases}2/3&\operatorname{bit}_i(B_1)=0,\\0&\operatorname{bit}_i(B_1)=1.\end{cases}
\]
The dependence on the bit is the cross term of the known and unknown amplitudes. Pooling their powers separately gives a flat distribution. For an isolated mark even a binary detector reporting \(J=0\) or \(J\ne0\) suffices.

With \(n=\lceil\log_2(2N+1)\rceil\), all marks fit in \(n\) bits. Independent draws with total variation error at most \(1/12\) give the correct bit with error at most \(1/(8n)\) using \(O(\log(2n))\) draws and threshold \(1/3\). This follows from Hoeffding's inequality, since the two zero-bin probabilities lie on opposite sides of the threshold with margin at least \(1/4\). The verified decoder costs polynomial overhead and succeeds with probability at least \(7/8\) on the full integer.

There are some actual inexpensive readings. On a semiprime the unmasked law is exactly \((2/3,1/6,1/6)\) and can be generated from \(N\) alone. For the parity mask, \((x-1)(y-1)\equiv0\bmod4\) gives \(B_1\equiv(M+1)/2\bmod2\). When \(M\equiv3\bmod4\), one of \(x,y\) is 1 modulo 4, which gives the same equality modulo 4 and hence the second bit as well. These public bits and their exact detector laws leave the remaining location undetermined. Testing random individual \(B\)'s in the padded interval until the useful mark is found costs order \(N\) proposals on semiprimes. At balance one can use the original, unpadded singleton test with order \(\sqrt N\) proposals. [Unpadded singleton and the count of rough grids](sparse-trace-grids-on-balanced-semiprimes.md)

## Isolating one useful mark on an arbitrary composite

For \(V=\tau(N)/2-1\ge1\), keep \(B_0\) and use a public random affine binary hash to thin the other marks. Represent \(B\) by its \(n\) bits. At level \(j\) keep it if \(H(B)=0\), where \(H\) has \(j\) independent uniformly random binary linear rows and an independent \(j\)-bit offset. Distinct inputs have independent uniform outputs. The same hash is used for every bit reading in one trial. At \(j=\lceil\log_2(2V)\rceil\), the expected number of surviving useful marks is \(\mu=V2^{-j}\in(1/4,1/2]\). Writing their count as \(Z\) gives
\[
              \Pr(Z=1)\ \ge\ \mathbb E Z-\mathbb E[Z(Z-1)]
                              \ \ge\ \mu-\mu^2\ \ge\ 3/16 .
\]
Try all levels \(0\le j\le n+1\); the worker has no need to know \(V\). Verify each recovered integer by the trace, hash, and proper-divisor tests. With zero or multiple useful marks, a resulting candidate can be discarded safely.

Consequently a classical routine for the folded, masked three-bin draws, at expected cost \(L_N[1/4,O(1)]\) **on descriptions with one surviving useful mark**, would suffice for all-input factoring. Assume it supplies fresh independent draws within the stated total variation error on that promise. Use a fixed cap on the total cost of the bit decoder at each level, at eight times its promised expected bound there. On a singleton the union of a timeout and a decoding error has probability at most \(1/4\). Failures away from the promise have capped cost. An independent sweep therefore finds a verified factor with probability at least \(9/64\), and expected cost remains in the quarter budget. Recurse on proper factors, splitting squares and small-prime multiples directly. There are \(O(\log N)\) nodes, each at input size at most \(N\).

This reduction uses a public pointwise mark test, a public binary mask, a known reference and a precisely specified normalization. At the useful bit, the folded amplitude is the signed sum of the weights of *integer* solutions. Generating the three-outcome detector law from a pointwise test, even with the singleton promise, is the unresolved step.

## Testing a cheap modular substitute

One can price a related reading exactly on a small odd prime grid \(\ell\nmid M\). Replace integer factor pairs by *all* pairs \(x,y\bmod\ell\) with \(xy=M\bmod\ell\). The local histogram at the midpoint \(b=(x+y)/2\) is
\[
                      a(b)=1+\chi(b^2-M),
\]
where \(\chi\) is the Legendre symbol with \(\chi(0)=0\). Its total weight is \(\ell-1\) and its squared norm is \(2(\ell-1)-r_0\), with \(r_0\in\{0,2\}\) the number of roots of \(b^2=M\bmod\ell\). Its Fourier power puts at least \((\ell-1)/(2\ell)\) on frequency zero. The folded two-integer-mark histogram puts at most \(2/\ell\) there.

Centering the local histogram removes that excess DC mass. The centered function is \(c(b)=\chi(b^2-M)+1/\ell\). Its squared norm is \(\ell-r_0-1/\ell\). For \(d\ne0\bmod\ell\), its shifted inner product is
\[
       \sum_b c(b)c(b+d)=
        \sum_b\chi\big((b^2-M)((b+d)^2-M)\big)-1/\ell .
\]
The two roots of the first quadratic in the algebraic closure form a set of size two. Translation by \(d\ne0\) cannot preserve that set in odd characteristic, so the product has a root of odd multiplicity. The quadratic character bound gives an absolute value of at most \(3\sqrt\ell+1/\ell\) for the centered inner product. [Weil's character sum bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)

For a Fourier-power draw the expected cosine at shift \(d\) is the shifted inner product divided by the squared norm. The local centered law therefore gives \(O(\ell^{-1/2})\) at every nonzero shift. The two unmasked global marks on a prime grid where they occupy distinct residues give exactly \(1/2\) at their nonzero displacement. Thus neither direct local completion nor its centered version reproduces the target law on large separating prime grids. This calculation tests the uniform modular-pair substitute. An acquisition using correlations between integer conditions and several grids remains open.

## How weak a labeled response would suffice?

On a fixed input and fixed hash that leaves exactly one useful mark, encode its index by \(b\in\mathbb F_2^n\). At any requested binary label \(a\), one can describe the mask assigning \((-1)^{a\cdot B}\) at each surviving useful mark and \(+1\) at the reference. For an ideal detector draw the bounded statistic \((3\mathbf 1_{\{J=0\}}-1)/2\) has conditional mean \((-1)^{a\cdot b}/2\).

A substitute classical procedure may return a bounded dyadic \(Z(a)\in[-1,1]\) with fresh independent coins per call. Allow \(O(n+\log(2/\eta))\) output bits per response, including its generation cost in \(T\). It is sufficient to have, for this input,
\[
          \left|\mathbb E_{a,{\rm coins}}\big[Z(a)(-1)^{a\cdot b}\big]\right|
                     \ge\eta ,
\]
with uniform \(a\), a known lower bound \(\eta>0\), and a bound \(T\) on its expected cost over that same uniform law. The decoder has to be able to specify the input label to each call. Here is the standard Hadamard list-decoding argument specialized to the marked integer. [Goldreich–Levin](https://www.wisdom.weizmann.ac.il/~/oded/gl.html)

Choose \(d\) minimal with \(L=2^d-1\ge 32(n+1)/\eta^2\), and draw \(d\) independent uniform masks \(r_i\). Their nonempty subset sums \(r_I\) are pairwise independent and uniform. Query \(Z(r_I+e_j)\) once for each \(I\) and \(0\le j\le n\), where \(e_0=0\) and the other \(e_j\)'s are the coordinate vectors. Try all \(2^d\) possible assignments to the signs \((-1)^{r_i\cdot b}\). For each assignment average its corresponding subset-sign products times the recorded responses at each \(j\). For the actual assignment, the mean of each average is the signed correlation times \((-1)^{e_j\cdot b}\), and its variance is at most \(1/L\) by pairwise independence. Chebyshev's inequality and a union bound make all errors smaller than \(\eta/2\) with probability at least \(7/8\). Comparing signs with the average at \(j=0\) gives the bits of \(b\), including when the correlation is negative. Check each candidate by the integer trace and proper-divisor tests.

The number of calls is \((n+1)L\), their total expected cost is at most \((n+1)LT\), and the straightforward postprocessing takes polynomial work in \(n,1/\eta\) and the output precision. Bounded responses can be rounded to error at most \(\eta/8\), using a constant adjustment of the correlation bound. Thus \(T,\eta^{-1}\le L_N[1/4,O(1)]\) on every isolated input would still give expected quarter cost, using the same caps and isolation sweep. Unconditionally, if a proposed response merely returns the parity of a guess \(G\) sampled independently of the requested label, character orthogonality makes this correlation exactly \(\Pr(G=b)\). Such a proposal would already need an adequate probability of guessing the useful mark. Producing a weak, affordable mask correlation directly from arithmetic data is open.
