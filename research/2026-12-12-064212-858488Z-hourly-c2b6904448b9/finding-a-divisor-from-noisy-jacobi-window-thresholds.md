# Finding a divisor from noisy Jacobi window thresholds

Let \(N=pq\) with odd primes \(p<q\le 2p\), let \(X=\lfloor\sqrt N\rfloor\), and put \(L=\operatorname{bitlen}(N)\). A reader takes a public list of factored Jacobi numerators and a window start. Its intended bit says whether the window contains an odd integer \(r>1\) on which every numerator has Jacobi symbol \(-1\). We ask for one width \(Y=\lceil X/2\rceil\), fixed by \(N\).

**Benchmark.** Suppose a reader gets at most \(B\) starts wrong on every favorable list, with arbitrary locations for the errors. Then a verified factor can be found in expected \(O(L)\) reader calls and
\[
       (1+B/N^{1/4})\operatorname{poly}(L)
       \tag{1}
\]
additional bit operations. A conditional *mean* of \(B\) erroneous starts suffices as well. The precise distributions appear below. In particular \(B\le N^{1/4}\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) puts the outside arithmetic within the same subexponential budget. The time to supply the reader's answers enters separately. The proof gives an all-input extension with a different divisor-window scale on each band.

## A fixed width realizes a threshold

Small inputs and the factors 2 and 3 can be checked directly. For the remaining odd composite \(N\), draw a uniform unit \(u\bmod N\) and hold it fixed while generating \(O(L)\) independent accepted factored numerators. The public least-prime result gives the following properties. Each numerator is \(u\) times a unit square modulo \(N\). Conditional on any \(u\), with probability at least \(3/4\) the least passing odd integer in \([3,X]\), if present, is the least prime divisor in that range at which \(u\) has negative Legendre symbol. List generation takes expected polynomial bit work. Let \(p\) be the least prime divisor of \(N\), including on inputs with repeated prime powers. Call the list and unit *favorable* when the stated least-witness property holds and \((u/p)=-1\). This joint event has probability at least \(3/8\). In this event the first witness is \(p\). [Public least-prime Jacobi probe proof](https://github.com/sashakolpakov/wimmelbilder/blob/29644aeb5a35716f75c2ee02941664cf4bd61400/research/2026-12-12-062503-771777Z-hourly-8b5b08ed4ac1/independent-review-of-the-least-prime-jacobi-probe.md)

Take an integer width \(Y\) with \(Y<p\le U=\min(2Y,X)\). Index the windows by their integer right endpoints \(y\in[Y+1,U]\). Their starts are \(s=y-Y+1\), so \(2\le s\le Y+1\le p\). On every favorable list,
\[
    \mathbf 1\{[s,y]\text{ contains a witness}\}
       =\mathbf 1\{y\ge p\}.                                   \tag{2}
\]
Earlier endpoints see no witness, and every later window contains \(p\) itself. Additional passing integers do not affect (2). The endpoint \(y=Y+1\) works even when \(p=Y+1\), since 2 is even. The search below never needs to query that initial endpoint and thus uses only starts at least 3. For the balanced inputs in (1), \(p\ge\sqrt{N/2}\) puts \(p\) in the stated band at \(Y=\lceil X/2\rceil\) for all sufficiently large \(N\).

## Searching with a budget of wrong starts

Assume a public upper bound \(B\ge0\). In each trial the reader may generate a random answer table, implemented implicitly. Conditioned on the list and its reader randomness, write \(M\) for the number of incorrect bits on the eligible starts. The table can depend on the entire list and its entries can be arbitrarily correlated. The search draws its pivots independently of that table. A sufficient promise is \(\mathbb E[M\mid\text{favorable}]\le B\) in the band of \(p\). A uniform random eligible start has error probability equal to the mean error count divided by the band size. If the bound \(B\) is given unconditionally over lists and starts as a mean *count*, conditioning on the favorable event costs a factor of at most \(8/3\).

Let \(D\ge1\) be the divisor-window length specified below and set \(H=\max(16,\lceil128B\rceil,D)\). Begin with the candidate interval \([a,b]=[Y+1,U]\). While it contains \(n=b-a+1>H\) integers, choose \(i\) uniformly from
\[
       \lceil n/3\rceil\ \le i\le\lfloor2n/3\rfloor
\]
and query the length-\(Y\) window ending at \(a+i-1\). A positive answer keeps the first \(i\) candidates and a negative answer keeps the remaining \(n-i\). Each update leaves at most \(3n/4\) candidates. A correct answer preserves the true \(p\) whenever it is still present. When the search stops, test the entire remaining interval by the divisor procedure below. Return any verified proper divisor and restart with fresh randomness if no such divisor was found.

For a fixed favorable list and table, any reached query has conditional probability at most \(4M/n\) of choosing a wrong start, since there are at least \(n/4\) possible pivots. On every realized path the sum of \(1/n\) over its queries is at most \(4/H\), by summing backward from the last query using the \(3/4\) contraction. Conditional expectation and the union bound give failure probability at most \(16M/H\) from erroneous pivots. Averaging over favorable lists and their tables gives at most \(1/8\). Thus a fresh trial succeeds with probability at least \(21/64\). Each trial uses \(O(L)\) calls, including unfavorable trials. A per-trial guarantee conditional on the preceding trials is sufficient for the same expected bounds. A shared random table with only a one-time average guarantee need not give this restart property.

Fresh answer randomness at each call is also allowed if, at every favorable panel and reached history *before* the pivot is drawn, the sum over eligible starts of the conditional error probabilities is at most \(B\). The same telescoping probability bound applies with \(B\) in place of \(M\). An adversary that sees the selected pivot before choosing which starts to corrupt would need a separate guarantee.

## Deterministic divisor verification on a band

Set \(j=\lfloor\log_2Y\rfloor\) and \(D=2^{\lfloor j^2/L\rfloor}\). Every \(D\) consecutive candidates in the band can be tested for all divisors of \(N\) in deterministic \(\operatorname{poly}(L)\) bit operations. Here are parameters for the linear small-root calculation. For \(D<8\) test directly. Otherwise use eight consecutive pieces of length at most \(V=D/8\). On a piece starting at \(c\), a divisor \(d=c+v\), \(0\le v<V\), satisfies \(c+v=0\bmod d\) and \(d\ge 2^j\). Set \(n_0=4L,\ m=4j,\ F(T)=c+T\). Reduce the integer coefficient lattice from
\[
 N^{m-i}F(T)^i\quad(0\le i<m),\qquad
 T^k F(T)^m\quad(0\le k<n_0-m)
\]
after scaling \(T\) by \(V\). Its triangular determinant is \(N^{m(m+1)/2}V^{n_0(n_0-1)/2}\). Each unscaled lattice polynomial vanishes modulo \(d^m\) at \(v\). Standard LLL reduction and Cauchy–Schwarz give a nonzero unscaled polynomial \(g\) with
\[
 \log_2\frac{|g(v)|}{d^m}
 \le \tfrac12\log_2(4L)-5L+\tfrac54+\tfrac j2-\tfrac{j^2}{2L}<0
\]
whenever \(g(v)\ne0\). Indeed the LLL length multiplier is \(2^{(n_0-1)/4}\), the evaluation multiplier is \(\sqrt{n_0}\), and \(\log_2 V\le j^2/L-3\). Divisibility therefore forces \(g(v)=0\). Extract all integer roots by rational polynomial factorization and verify each candidate by division. The dimension is \(4L\), and the input coefficients have polynomial bit length. This calculation requires the modulus alone.

The surviving interval contains at most \(\min(U-Y,H)\) candidates. Testing it uses \(O(1+\min(B,Y)/D)\) blocks, including on an erroneous search path. For balanced semiprimes, \(j=L/2+O(1)\), so \(D\asymp N^{1/4}\), proving (1). In particular a mean error fraction \(\varepsilon\) among the \(\asymp\sqrt N\) eligible starts gives \(O((1+\varepsilon N^{1/4})\operatorname{poly}(L))\) outside work. A direct unconditional alternative tests all \(U-Y\) candidates in blocks with no reader calls. Computing a single witness bit by testing each odd candidate's Jacobi symbols is also unconditional and costs \(O(Y\operatorname{poly}(L))\).

## Unknown least-prime band

For an arbitrary composite remaining after the initial small-factor check, take \(Y_j=2^j<X\) for all eligible \(j\). These clipped bands partition the integers from 3 through \(X\) when \(j\ge1\). Exactly one contains the least native prime \(p\), and (2) holds there whenever the trial is favorable. In a supplied correct band, the preceding result costs
\[
  O\!\left(1+\frac{\min(B_j,2^j)}{2^{\lfloor j^2/L\rfloor}}\right)
  \operatorname{poly}(L)                                      \tag{3}
\]
and \(O(L)\) expected calls. The band denominator in (3) is within constant factors of \(N^{(\log_N p)^2}\).

There is no need to recognize the correct band in advance. Given public budgets \(B_j\), let \(K_j=1+\lceil\min(\lceil B_j\rceil,2^j)/2^{\lfloor j^2/L\rfloor}\rceil\). At stage \(t=0,1,\ldots\), give each band with \(K_j\le2^t\) eight fresh trials, stopping at the first verified factor. After the stage first admitting the correct band, each stage fails with probability at most \((43/64)^8<1/2\), conditional on being reached. A stage costs at most \(O(2^t\operatorname{poly}(L))\) expected outside work conditionally on the preceding history. Summing geometric tails gives (3) for the actual band, up to polynomial factors in \(L\). There are \(O(L)\) stages before that band is admitted, so even with the search over widths the expected number of reader calls is polynomial in \(L\). Responses for the other widths may be arbitrary. Under a uniform relative guarantee \(B_j\le\varepsilon 2^j\), the inequality \(j-j^2/L\le L/4\) gives the all-input bound \((1+\varepsilon N^{1/4})\operatorname{poly}(L)\). If the reader charges time per call, these call counts must be costed at the applicable widths.

The numerator generation, pivot choices and divisor tests are unconditional arithmetic. The benchmark quantifies the accuracy needed of a supplier for the Jacobi-window bits on each fixed input. A small error rate averaged across different moduli does not give this per-input guarantee.

The collaborating researcher proposed choosing each search pivot uniformly from the middle third. The divisor-window calculation uses the lattice reduction and rational polynomial factorization of A. K. Lenstra, H. W. Lenstra, Jr., and L. Lovász. [Factoring Polynomials with Rational Coefficients](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)
