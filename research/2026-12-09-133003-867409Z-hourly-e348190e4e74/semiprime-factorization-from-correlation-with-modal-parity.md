# Semiprime factorization from correlation with modal parity

Let \(n=pq\) for distinct odd primes and \(L=\lceil\log_2(2n)\rceil\). At \(u\bmod n\) let \(r_p(u)\) be the centered representative of \(2q^{-2}u\bmod p\), and define \(r_q(u)\) with the primes interchanged. The sign
\[
                       f(u)=(-1)^{r_p(u)+r_q(u)}
\]
is the parity read from the coarse angle of the concentrated stationary lift after trial division through \(200L\). It is an arithmetic function on every residue. [Parity of a modal lift from coarse conic projections](parity-of-a-modal-lift-from-coarse-conic-projections.md)

Suppose that at a **written** address \(u\) a supplier returns a fresh independent real score in \([-1,1]\), of mean \(g(u)\) and mean bit cost \(T\) averaged over uniform addresses. Given a lower bound \(0<\epsilon\le1\) on \(|\mathbb E_{u\bmod n} f(u)g(u)|\), one can factor \(n\) in expected \(\operatorname{poly}(L,1/\epsilon)(1+T)\) bit work. The primes can have any ratio. The premise allows different conditional accuracies at every address and either sign of the correlation. A sign predictor correct with probability at least \(1/2+\epsilon/2\) averaged over uniform addresses meets it. For a different known bound on score magnitude, rescale the score and its correlation together. The one-frequency reconstruction arose in joint discussion with ROOT, extending the inverse-frequency calculation for the four leading labels in the companion discussion.

## A frequency with small local labels

Use \(\widehat f(k)=n^{-1}\sum_u f(u)e^{-2\pi iku/n}\). Its absolute value is the product \(|C_p(t_p)C_q(t_q)|\) from the parity formula, where \(t_p\) is the centered representative of \(kq2^{-1}\bmod p\) and \(t_q\) that of \(kp2^{-1}\bmod q\). Write \(a\) for the odd integer of smallest absolute value congruent to \(2t_p\bmod p\), choosing \(+p\) at the tie \(t_p=0\). Thus
\[
 a\equiv kq\pmod p,\qquad |a|=p-2|t_p| .
\]
For \(t_p>0\) take \(a=2t_p-p\), and for \(t_p<0\) take \(a=2t_p+p\). Likewise \(b\equiv kp\bmod q\) and \(|b|=q-2|t_q|\). The centered-parity geometric sum gives
\[
             |C_p(t_p)|=\frac1{p\sin(\pi|a|/(2p))}\le\frac1{|a|}.
\]
The local squared magnitudes sum to one by Parseval and each positive absolute label occurs at most twice.

Set \(K=\lceil64/\epsilon^2\rceil\) and let \(E\) denote the frequencies with \(|a|,|b|\le K\). The proof uses this set without listing its elements. By the CRT product law and \(\sum_{d>K}d^{-2}\le1/K\),
\[
     \sum_{k\notin E}|\widehat f(k)|^2\le4/K,\qquad
     \sum_{k\in E}|\widehat f(k)|\le4(1+\log K)^2 .
\]
The second estimate sums the two local harmonic series. Since \(\sum_k|\widehat g(k)|^2\le1\), Cauchy–Schwarz bounds the correlation outside \(E\) by \(2/\sqrt K\le\epsilon/4\). Parseval now implies that at least one \(k\in E\) has
\[
                  |\widehat g(k)|\ge\frac{3\epsilon}{16(1+\log K)^2}.
\]
Search for all heavy frequencies of \(g\) with threshold \(\epsilon/[8(1+\lceil\log_2(2K)\rceil)^2]\). With probability at least \(9/10\) the capped interval-energy search includes this one, in expected \(\operatorname{poly}(L,1/\epsilon)(1+T)\) bit work. Each estimate uses two correlated addresses with fresh uniform marginals. This uses the ability to query written addresses. [Interval-energy search and mean-cost accounting](mixed-fourier-frequencies-from-uniform-address-scores.md)

## One frequency determines a short list of quadratic equations

First trial-divide through \(4K\), stopping at \(\lfloor\sqrt n\rfloor\) if reached. On remaining semiprimes both primes exceed \(4K\). For each returned \(k\), compute \(\gcd(k,n)\), taking a proper gcd immediately and skipping \(k=0\). A frequency in \(E\) now has both local labels nonzero modulo their primes and is a unit modulo \(n\). Try all nonzero signed odd \(a,b\) with \(|a|,|b|\le K\). Compute \(s\), the least signed residue of \(abk^{-1}\bmod n\). At the correct labels,
\[
   abk^{-1}\equiv bq \pmod p,\qquad abk^{-1}\equiv ap\pmod q .
\]
The ordinary integer \(bq+ap\) has both residues, and \(|bq+ap|/n\le K/p+K/q<1/2\). Therefore \(s=bq+ap\) as an exact integer. The roots of
\[
                          z^2-sz+abn=0
\]
are \(ap\) and \(bq\), including when the labels have opposite signs. Check whether \(s^2-4abn\) is a nonnegative square, compute both integer roots when they exist, and try dividing them by either label. Return any verified proper positive divisor of \(n\). The correct sign and assignment is among these trials. Each frequency costs \(O(K^2)\) integer operations on \(O(L+\log(2K))\)-bit numbers. All list sizes are capped by a polynomial in \(L,1/\epsilon\), and independent retries until verification give the claimed expectation.

For \(|a|=|b|=1\) this is the inverse-frequency quadratic for the four leading labels. Weak correlation can instead be carried entirely at other frequencies of the score. For example, if \(p,q>7\), take a \(k\) with labels \(a=3,b=1\) and use \(g(u)=\cos(2\pi ku/n)\). The score has Fourier support \(\{k,-k\}\), so it vanishes spectrally at all four leading labels. Its absolute correlation is \(|\widehat f(k)|\ge4/(3\pi^2)\) by the local formula and the reality of \(\widehat f(k)\) for the even function \(f\). The bounded odd-label search covers such scores without a pointwise approximation to the parity.

If the score is supplied only on units and its absolute correlation there is at least \(\epsilon\), extend its mean by zero off the units by a gcd test. The global absolute correlation is then at least \((\varphi(n)/n)\epsilon\ge4\epsilon/9\). A proper gcd may finish the run during that test. The average cost on uniform unit inputs suffices.

The proof also splits any odd \(n=PQ\) with exactly two distinct prime factors, where \(P,Q\) are its unknown coprime whole prime powers. Use the two local parity factors at \(P,Q\). Their odd label formulas, Parseval masses and CRT permutations apply at prime powers verbatim. After the same trial division both prime bases and hence \(P,Q\) exceed \(4K\). Every surviving small label is a unit at both bases. At the correct frequency the signed residue is exactly \(bQ+aP\) and the quadratic recovers \(P,Q\). No prime bases or exponents are required to perform the search. The unit-density bound is unchanged. The result is a reduction from correlation at written addresses. Supplying that correlation for the coarse conic experiment remains a separate requirement.
