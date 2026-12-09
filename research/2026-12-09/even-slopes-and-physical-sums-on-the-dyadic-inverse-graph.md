# Even slopes and physical sums on the dyadic inverse graph

Let \(N\ge3\) be odd, \(M=2^m>N\), and \(y_x=[N/x]_M\) the positive canonical residue for an odd \(1\le x<M\). For a positive even integer \(\beta\) consider the physical polynomial
\[
 A_\beta(t)=\sum_{x\ {\rm odd},\,1\le x<M} t^{\,x+\beta y_x}.
\]
The complete modular histogram of its exponents is identical for every odd input. At a sufficiently large modulus with the fixed slope two, one coarse physical reading factors every odd nonsquare composite. A modulus between \(N\) and \(2N\) suffices using a list of at most \(\operatorname{bitlen}N\) slopes. These are conditional factoring reductions; the operations proved cheap here are modular aggregation, individual physical-bin queries, and verification of the returned candidate. [The slope-one case and stratified physical prefix counts](physical-and-modular-sums-on-the-dyadic-inverse-permutation.md)

## Uniform folded bins and exact individual physical bits

For \(f(x)=x+\beta N/x\) in the dyadic integers, the identity
\[
 f(x)-f(x')=(x-x')\big(1-\beta N/(xx')\big)
\]
has an odd second factor. Thus \(f\) permutes the odd residues at every dyadic precision. The complete histogram of \([x+\beta y_x]_M\) has exactly one word at each odd residue and zero at each even residue. Marking \(x=a\bmod2^h\) for odd \(a\), \(1\le h\le m\), retains exactly the labels congruent to \(a+\beta N/a\bmod2^h\), once each. A simultaneous low-bit condition on \(y\) intersects another single class on \(x\) by inversion.

Given any integer \(j\), the physical coefficient \([t^j]A_\beta\) can be computed in bit work polynomial in \(m,\operatorname{bitlen}\beta,\operatorname{bitlen}N\) and the length of \(j\). Discard an even or out-of-range index. For its odd residue start at \(x=1\bmod2\) and lift one bit at a time, selecting the unique successor with \(f(x)=j\bmod2^i\). Compute \(y_x\) at full precision and test \(x+\beta y_x=j\) as integers. Distinct physical words already have distinct folded labels, so all physical coefficients are zero or one. In particular the same algorithm reads **any individual bit** of the positive integer \(A_\beta(2)\). Its binary digit sum is \(M/2\), and
\[
 A_\beta(2)\equiv \sum_{r\ {\rm odd},\,1\le r<M}2^r
           =\frac{2(2^M-1)}3 \pmod {2^M-1}.
\]
These are compact descriptions; an expanded integer has its usual output-length cost.

## The minimum from a coarse physical value

Let \(s=\min_x(x+\beta y_x)\), with the domain still the complete graph. All exponents are distinct positive odd integers. Hence
\[
 1\le16^s A_\beta(1/16)\le 1+\frac1{255},\qquad
 \nu_2(A_\beta(2))=s.
\]
From any factor-two positive estimate of \(A_\beta(1/16)\), round its negative base-sixteen logarithm to the nearest integer. The intrinsic error is below \(0.26\), so absolute error \(1/8\) in evaluating the logarithm suffices. Reflection in both coordinates gives the additional exact identity
\[
 \operatorname{bitlen}A_\beta(2)=1+(\beta+1)M-s .
\]
The binary exponent of a coarse scientific estimate needs only \(O(m+\log_2(\beta+1))\) bits. Thus the complete bit length, the location of the first set bit, and the single coarse scalar are each sufficient readings. The bit-access algorithm takes an index as input; its analysis leaves the cost of locating the first or last set bit open. At a known minimum the unique graph word can itself be recovered by the modular lifting procedure just given.

## Choosing the modulus and slopes

Preprocess even inputs, primes and perfect squares. Let \(L=\operatorname{bitlen}N\) and choose any proper pair \(p\le q,\ pq=N\), for the existence proof. With \(\beta=2\) and \(M=2^{2L+2}\), a false word has \(xy\ge N+M\), hence \(x+2y\ge2\sqrt{2(N+M)}>N+2\). The proper word \((q,p)\) costs less than both trivial words, since \(N+2-q-2p=(p-1)(q-2)>0\) and \(1+2N>N+2\). The minimum is therefore a proper true word. One requested physical reading at this fixed slope and modulus suffices.

Alternatively take \(M=2^L\), the least dyadic modulus above \(N\), and use \(\beta=2^i\) for \(1\le i\le L\). Some slope obeys \(q/p\le\beta\le2q/p\), including when \(1\le q/p<2\). At that slope
\[
 q+\beta p\le \frac{3}{\sqrt2}\sqrt{\beta N},\qquad
 x+\beta y\ge2\sqrt{\beta(N+M)}>2\sqrt{2\beta N}
 \quad\text{for every false word}.
\]
The first inequality uses \(\sqrt t+1/\sqrt t\le3/\sqrt2\) for \(1\le t=\beta p/q\le2\). The endpoint \((N,1)\) is more expensive because \(N+\beta-q-\beta p=(p-1)(q-\beta)>0\), using \(p\ge3\). The other endpoint costs still more. Thus the minimizing word on this slope gives a verified factor. Test the recovered word on each queried slope; the total invoice includes all \(L\) readings and polynomial bit work. The uniform folded histogram holds at every one of those slopes, including the successful one. Whether the corresponding physical minimum or scalar can be acquired at the target cost from the full input remains open here.

## One translated coordinate selects the least prime factor

There is a full-graph version in which the reverse computation is also efficient for arbitrary composite inputs. Put \(B=2^L\), \(M=4B^2\), and use the ordinary integer exponent
\[
 g(x)=x+B[y_x-2]_M,\qquad C_N(t)=\sum_{x\ {\rm odd},\,1\le x<M}t^{g(x)}.
\]
Here \([y_x-2]_M\) is the canonical residue, so \(y=1\) maps to \(M-1\) while \(y\ge3\) maps to \(y-2\). All words remain in the sum. Modulo \(M\), \(g\) is the preceding isometry at slope \(B\) followed by translation by \(-2B\). Its histogram remains exactly one at every odd label, and any physical coefficient or any indexed bit of \(C_N(2)\) remains polynomial-time computable by the same unique lift and an integer equality test.

Suppose \(N\) is an odd composite and let \(p\) be its least prime divisor, \(q=N/p\). The physical minimum is exactly
\[
                       s=q+B(p-2).
\]
To see this, the word \(y=1\) has cost \(N+B(M-1)\). For \(y\ge3\) the constant translation subtracts \(2B\) from \(x+By\). At a false word the latter cost exceeds \(2\sqrt{BM}=4B^{3/2}\). The true word \((q,p)\) has untranslated cost at most \(N+B\sqrt N<4B^{3/2}\). Among true words with \(y\ge3\), the untranslated cost is strictly increasing in \(y\) because all true \(x\)'s lie in \([1,N]\) and \(B>N\). This proves the formula, including on odd composite squares.

A single factor-two reading of \(C_N(1/16)\) recovers \(s\) by the same rounding lemma. Then \(p=2+\lfloor s/B\rfloor\) and \(q=[s]_B\). Conversely, knowing \(p\) gives \(s\) exactly and makes every finer relative reading computable in polynomial bit work. Sum the coefficients at \(s,s+2,\ldots,s+2T\), scaled by \(16^s\), using the random-access bit algorithm. The remaining normalized tail is at most \(256^{-T}/255\), and the leading normalized term is one. Taking \(T=b+1\) suffices for relative \(2^{-b}\) accuracy in scientific notation. Applied recursively after ordinary evenness and primality checks, these calculations give a deterministic polynomial-time oracle equivalence between classical integer factorization and the prescribed coarse scalar, and likewise with its fine relative evaluation.

The normalized word law proportional to \(16^{-g(x)}\) returns the minimum with probability at least \(255/256\), so repeated verified splits give the sampling version in expected polynomial additional work. In the reverse direction draw \(j\ge0\) with probability \((1-1/256)256^{-j}\) and query exponent \(s+2j\). If occupied, return its unique word; otherwise repeat. The accepted distribution is exact, acceptance is at least \(255/256\), and the dyadic geometric draw has finite constant expected length. Thus the expensive information for these finite interfaces is the location of the first physical exponent. The modular table and the individual physical bit calculations are both available independently of the factors.
