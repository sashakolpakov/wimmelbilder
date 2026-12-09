# Sparse errors in balanced-divisor decisions

For odd \(m>1\), let \(B(m)=1\) if \(m=uv\) with \(\gcd(u,v)=1\) and \(u\le v\le4u\). Suppose a deterministic, everywhere-defined bit procedure \(A\) satisfies
\[
 \#\{m\le X:m>1\text{ odd},\ A(m)\ne B(m)\}=O(X^{1-\delta})
\]
for a fixed \(\delta>0\). Then every input can be factored with expected polynomial bit work outside calls to \(A\). The number of calls is polynomial and their bit lengths are at most a constant, depending on \(\delta\), times the input length. In particular a uniform quarter-scale cost bound on \(A\), including erroneous calls, transfers to complete factorization.

## A divisor interval sampled at many integers

Strip 2 and 3, finish primes, and recurse on the base of a perfect power with multiplicities restored. For a remaining composite \(n\), write \(d\) for the least unitary divisor greater than one. A unitary divisor \(e\parallel n\) satisfies \(\gcd(e,n/e)=1\). There are at least two distinct prime divisors, so \(5\le d\le\sqrt n\). For each integer \(4\le b\le4\sqrt n\) we will test whether some \(e\parallel n\) lies in \((b/4,b]\).

Choose a fixed integer \(a\ge4\) with \((2a+1)\delta>3/2\), and put
\[
 S=n^a,\qquad t=\frac{4n}{(b+1/2)^2},\qquad \eta=\frac1{100b}.
\]
Draw a prime \(Q\) in \([S,2S]\). Given \(Q\), draw a different prime \(P\) in \([tQ,(1+\eta)tQ]\). Both exceed \(4n\) on the residual inputs. A balanced pair for \(nPQ\) must separate \(P,Q\), since putting them together gives a factor at least \(PQ>4n\) and the other factor at most \(n\). With \(U=2\sqrt{nQ/P}\), the possible partners on the \(P\)-side are \(Pe\) with \(e\parallel n\) and \(U/4\le e\le U\). Here \((b+1/2)/\sqrt{1+\eta}\le U\le b+1/2\), giving \(b<U<b+1\). The interval therefore selects precisely the integers in \((b/4,b]\). [Exact balanced-divisor search](balanced-divisor-decisions-and-noisy-minimum-heights.md)

For both prime draws sample uniform integers in the indicated interval with replacement and test primality deterministically. Exclude \(Q\) in the second test. Cap each draw at \(L^3\) trials, where \(L=\operatorname{bitlength}(n)\), and discard the search attempt on exhaustion or an empty interval. The prime number theorem gives density \(\gg1/L\) for the first draw. For the second, \(t\gg1\), \(t\ll n\), and its interval beginning at \(x=tQ\gg n^a\) has length \(x/(100b)\gg x^{1-1/(2a)}\). It exceeds \(x^{3/4}\) for large \(n\), uniformly in the first prime and the search history. The unconditional prime number theorem for short intervals then gives density \(\gg_a1/L\) even after excluding one prime. Each draw fails with probability \(\exp(-\Omega_a(L^2))\) for sufficiently large \(n\). [Bazzanella, short-interval theorem in the introduction](https://doi.org/10.1017/S1446788709000020)

The probability of emitting any particular prime under the capped draw is at most the reciprocal of the number of eligible primes. Thus a given \(Q\) has probability \(O_a(L/S)\), and a given \(P\) conditional on \(Q\) has probability \(O_a(bL/(tS))\). For fixed \(n\) a product \(m=nPQ\) admits at most two ordered assignments to the prime pads. Each emitted integer consequently has probability \(O_a(bL^2/(tS^2))\). All such integers are at most \(X=8ntS^2\). Multiplying by the total number of errors up to \(X\) bounds the probability of an erroneous answer to this interval test by
\[
 O_a\!\left(\frac{nbL^2}{(ntS^2)^\delta}\right)
   = O_a\!\left(L^2 n^{3/2-(2a+1)\delta}\right).
\]
The constants may also depend on the exception bound. The broad first-prime range spreads the probability across a full dyadic interval while the second prime fixes the divisor window.

## Verified search and fallback

Query \(A(nPQ)\) with fresh randomness for each window. Scan \(b=4,16,64,\ldots\) up to \(4\sqrt n\). With correct replies the first occupied window has upper endpoint \(b_0<4d\) and lower endpoint \(b_0/4<d\). For \(b_0/4\le b\le b_0\), \(b/4<d\), so the reply now tests \(d\le b\). Bisection finds \(d\) in \(O(L)\) total queries. On any transcript, enforce the scan and bisection limits and accept only a verified proper divisor. Discard an attempt if the first occupied window is \(b=4\), no window is occupied, a prime draw fails, or verification fails.

Conditional on any correct prefix, the same probability bounds apply to the next query. Summing up to the first error or prime-draw failure shows that a single attempt returns a verified proper divisor with probability at least \(1/2\) for every sufficiently large residual \(n\). Try at most \(L^2\) independent attempts, then trial-divide \(n\) on failure. The probability of this fallback is at most \(2^{-L^2}\) for large \(n\), which pays its \(O(\sqrt n\,\operatorname{poly}(L))\) cost in expectation. The fallback also terminates for all smaller inputs without a threshold supplied by the density theorem. Recursive splits involve \(O(L)\) nodes up to powers and multiplicities, and every queried integer is \(O(n^{2a+2})\). Hence if \(A\) runs within \(\exp(O(L^{1/4}(\log L)^{3/4}))\) on all \(L\)-bit inputs, complete factorization has this expected bit cost.

## How sparse the errors must be for this argument

The constant output zero already gives the correct bit on a set of relative density one among odd integers. Indeed, if \(m\le X\) is positive for \(B\), both factors are at most \(2\sqrt X\), so \(m\) occurs in the multiplication table of side \(\lfloor2\sqrt X\rfloor\). Ford's multiplication-table estimate bounds its number of distinct entries by \(o(X)\). Yet the zero procedure makes \(\gg X/(\log X)^2\) errors up to \(X\) from products of two distinct primes in \((\sqrt X/2,\sqrt X]\). Each unordered pair gives a different odd integer with factor ratio at most two. [Ford, *The distribution of integers with a divisor in a given interval*, Corollary 3](https://annals.math.princeton.edu/2008/168-2/p01)

More generally, let \(0<\epsilon(X)\le1\) with \(\epsilon(X)=X^{-o(1)}\). There is a set \(E\) of size at most \(X\epsilon(X)\) up to \(X\) which, for infinitely many balanced semiprimes \(n_j\), contains every multiple of \(n_j\) up to \(n_j^j\). Start at \(j=2\). Inductively choose \(n_j\) beyond all previous blocks, with their total size at most \(n_j^{1-1/j}\), and sufficiently large that \(2X^{-1/j}\le\epsilon(X)\) for every \(X\ge n_j\). Arbitrarily large balanced semiprimes exist by the prime number theorem. Include the multiples \(n_j,2n_j,\ldots,n_j^j\) in \(E\). For \(n_j\le X<n_{j+1}\), the current block contributes at most
\[
  \min(X/n_j,n_j^{\,j-1})\le X^{1-1/j}.
\]
Past blocks contribute at most another \(X^{1-1/j}\), and the choice of \(n_j\) proves the envelope. Before \(n_2\) the set is empty.

Consequently this exceptional-set size alone allows all oracle replies on the multiples of those \(n_j\), within any fixed polynomial-in-value query range, to be replaced by a constant. The construction concerns the support of these queries. It leaves open algorithms using information from \(n_j\) itself, other query addresses, or further structure of the errors.
