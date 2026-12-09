# All-zero endpoints and conditioned Menon grids

Let \(n>1\) be odd, put \(L=\lceil\log_2(2n)\rceil\), and supply an integer \(J\ge1\) in binary. Choose one divisor \(m\mid n\) uniformly, set \(d=n/m\), and, conditional on this same grid, draw \(J\) independent words \(du\), where \(u\bmod m\) is uniform subject to \(\gcd(du-1,n)=1\). Let \(K_J\) be the actual number of zero words. This note gives three exact operations:

* independent same-\(n\) coins of mean \(1/\tau(n)\) supply a coin for the endpoint \(K_J=J\), with polynomial expected auxiliary bit work and polynomial expected calls;
* the factored hidden divisor \(m\), with its actual law conditional on \(K_J=J\), has an unconditional polynomial expected bit sampler, requiring neither factors of \(n\) nor a divisor-count coin;
* conversely, independent endpoint coins for any one supplied \(J\ge1\) supply a \(1/\tau(n)\)-coin at the same modulus, with polynomial expected additional work and at most one endpoint call.

Every polynomial bound is in \(L\) and \(\log(J+1)\). If a fresh reciprocal-count call has expected cost \(W_n\), the forward cost is \(\operatorname{poly}(L,\log(J+1))(1+W_n)\). A supplied numerical value of \(\tau(n)\) implements that source by a uniform-integer coin; this includes the usual distinct-semiprime value four. Arbitrary prime powers in \(n\) are allowed throughout.

These are an endpoint event and its conditioned grid, not a sampler of the full count \(K_J\), an arbitrary threshold, or several observations on a retained hidden grid. The [stationary interval source](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md) supplies the divisor-grid representation and the fixed-gap coin factory used below. The [central count-window source](central-zero-count-windows-on-a-semiprime-menon-grid.md) concerns different observations of \(K_n\); no extension of its threshold range is presumed here.

## 1. The exact grid sizes

For \(p^e\parallel n\), write \(j=v_p(m)\) and define
\[
 b_{p,0}=1,\qquad b_{p,j}=p^j\ (1\le j<e),\qquad
 b_{p,e}=p^{e-1}(p-1).
 \tag{1}
\]
When \(j<e\), \(p\mid d\) and the unit condition excludes no local residue. When \(j=e\), it excludes one residue modulo \(p\). Therefore the size of the allowed grid and its zero probability are
\[
 B_m=\prod_{p^e\parallel n}b_{p,v_p(m)},\qquad
 \Pr(du=0\mid m)=B_m^{-1}.
 \tag{2}
\]
Zero occurs once on every allowed grid. In particular
\[
 K_J\mid m\sim\operatorname{Binomial}(J,B_m^{-1}),\qquad
 x_J:=\Pr(K_J=J)=\frac{Z_J}{\tau(n)},
 \quad Z_J=\sum_{m\mid n}B_m^{-J}
          =\prod_{p^e\parallel n}(1+R_p),
 \quad R_p=\sum_{j=1}^e b_{p,j}^{-J}.
 \tag{3}
\]
Only the endpoint probability of this binomial count is sampled below. No numerical list of its \(J\) trials is produced.

The local identity
\[
 \sum_{j=1}^e b_{p,j}^{-1}=\frac1{p-1}
 \tag{4}
\]
includes \(e=1\). Thus, for every integer \(J\ge1\),
\[
 0<R_p\le\frac1{p-1},\qquad
 1\le Z_J\le\prod_{p\mid n}\frac p{p-1}
            =\frac n{\varphi(n)}\le L+1.
 \tag{5}
\]
For the last elementary bound, order the distinct primes as \(p_i\ge i+1\); then their product of ratios is at most \(\prod_{i=1}^{\omega(n)}(i+1)/i=\omega(n)+1\le L+1\).

## 2. Two elementary expected-work devices

If \(U\) is uniform modulo \(n\), fully factoring \(\gcd(U,n)\) by ordinary trial division has polynomial expected bit cost. A prime base \(p\mid n\) is present with probability \(1/p\). For any realized nontrivial gcd, trial division uses at most a polynomial in \(L\) times one plus the sum of its distinct prime bases: the trial counter need never exceed its largest prime factor. Consequently the expected bound is a polynomial in \(L\) times \(1+\omega(n)\). Multiplicities and integer arithmetic contribute only polynomial factors. Once a base is named, repeated division of \(n\) gives its full exponent \(e\). This argument prices rare expensive paths; it is not a worst-case polynomial factoring assertion.

Second, for a written integer \(B\ge2\), a coin of mean \(B^{-s}\), for binary \(s\ge0\), is obtained by requiring \(s\) successive independent \(1/B\)-successes and stopping at the first failure. The expected number of tested coins is at most \(\sum_{i\ge0}B^{-i}\le2\). A binary counter and exact uniform-integer coins give polynomial expected work in \(\log B\) and \(\log(s+1)\). For \(B=1\), return one immediately. Thus a binary exponent never forces numerical-exponent work in this construction.

## 3. The conditioned grid without a count source

Draw uniform \(U\bmod n\), set \(m=\gcd(U,n)\), and fully factor this \(m\) by the preceding device. Its known prime bases and their full exponents in \(n\) determine \(B_m\) from (1), without factoring the remaining cofactor. Accept this proposal with probability
\[
                              B_m^{-(J-1)}.
 \tag{6}
\]
Use the early-failure construction, including the immediate \(B_m=1\) branch. Repeat independently on a rejection.

For every divisor \(m\), the proposal probability is \(\varphi(n/m)/n\). The exact identity
\[
                     \varphi(n/m)B_m=\varphi(n)
 \tag{7}
\]
holds at each prime power, including \(j=e\). Hence the accepted unnormalized probability at \(m\) is \(\varphi(n)B_m^{-J}/n\). Its total is
\[
        a_J=\frac{\varphi(n)}n Z_J\ge\frac{\varphi(n)}n
                                                  \ge\frac1{L+1}.
 \tag{8}
\]
The returned factored divisor consequently has law
\[
                  \nu_J(m)=\frac{B_m^{-J}}{Z_J}
                           =\Pr(m\mid K_J=J).
 \tag{9}
\]
The expected work of one proposal is polynomial, and division by the acceptance probability in (8) keeps the total polynomial. This expected-cost identity allows cost and acceptance to be correlated on the same trial; independent complete trials suffice.

At \(J=1\), no rejection is needed: the conditioned grid is exactly \(\gcd(U,n)\), with its factors obtained at polynomial expected cost. At larger \(J\), the extra rejection favors smaller grids. The trivial grid \(m=1\) always accepts and has the normalization floor used in (8).

## 4. The endpoint coin from the original reciprocal count

Now assume independent fresh coins of mean \(x=1/\tau(n)\) at this one modulus. Independently, (9) supplies a coin of mean \(y=1/Z_J\) by testing whether its returned divisor is one. Equations (3)--(5) give
\[
 y\ge\frac1{L+1},\qquad
 b:=\frac xy=\frac{Z_J}{\tau(n)}
   =\prod_{p^e\parallel n}\frac{1+R_p}{e+1}\le\frac34.
 \tag{10}
\]
Indeed each local factor is at most \(p/[(p-1)(e+1)]\le3/4\). The bounds hold without knowing either mean numerically.

First obtain a coin of mean \(z=x/(x+y)=b/(1+b)\). Choose fairly between an \(x\)-channel and a \(y\)-channel, test its fresh coin, and repeat on a failure; on a success return one for the \(x\)-channel and zero for the \(y\)-channel. This race uses \(2/(x+y)\le2(L+1)\) expected rounds. It makes no conditioning call to the source. We next convert \(z\) to its odds \(b\) with constant expected \(z\)-coins. The following explicit variant of the [stationary-source odds walk](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin) records the uniform margin \(b\le3/4\).

At stage \(j\ge0\), put
\[
 D_0=1,\quad D_{j+1}=D_j(1+2^{-j-5}),\quad
 K_j=512\cdot2^j.
 \tag{11}
\]
Start at exponent \(i=1\) and stage zero. To take a step, return a down step on a \(z\)-head; on a tail take an up step with probability \(1/D_j\), retrying the step otherwise. The down probability is \(D_jb/(1+D_jb)\), and each step uses a constant expected number of \(z\)-coins. At exponent zero return one. At the upper barrier \(K_j\), proceed with the same exponent to stage \(j+1\) with probability \((D_j/D_{j+1})^{K_j}\), otherwise return zero.

The value \((D_jb)^i\) is preserved in conditional expectation at a walk step and at a stage change. Since \(D_j<\exp(1/16)\), we have \(D_jb<4/5\); the upward drift is greater than \(1/10\). Expected steps in a reached stage are at most \(10K_j\), by stopping the drift sum first at a bounded time and then passing to the limit. A stage continues with probability at most
\[
 (1+2^{-j-5})^{-K_j}\le\exp(-512/33)<e^{-15}.
 \tag{12}
\]
Thus the process terminates almost surely, its bounded martingale gives success probability \(b\), and its expected number of \(z\)-coins is an absolute constant. All its auxiliary probabilities are written rationals. The bit length of \(D_j\) is polynomial in \(j+1\); even implementing the barrier coin by \(K_j\) independent rational tests is paid by the geometric stage-survival bound. Consequently the expected auxiliary bit cost is finite and polynomial in the input bits. This is an exact positive factory, with no numerical approximation to \(x,y\) or inversion of a rare endpoint probability.

Combining the race and odds walk proves the forward claim, with \(O(L)\) expected original-\(n\) source calls and polynomial expected additional work. All calls are fresh and independent. The expected-cost calculation remains valid when one source call has variable cost, since its fresh randomness is independent of the decision to invoke that call.

After an endpoint head, draw an independent factored divisor from (9). The joint output then satisfies
\[
        \Pr(\text{endpoint head and returned divisor }m)
                            =\frac{B_m^{-J}}{\tau(n)}.
 \tag{13}
\]
This is the actual hidden-grid law on the all-zero event. No grid is promised on a tail, and the output is a compact event and divisor, not a numerical list of \(J\) zero words.

## 5. Same-modulus converse and observation scope

The sampler (9), requiring no oracle, has
\[
                    \Pr_{\nu_J}(m=1)=\frac1{Z_J}.
 \tag{14}
\]
Intersect this indicator with an independent endpoint coin of mean \(x_J\). The result has mean \(1/\tau(n)\), proving the converse at the same \(n\) and the same fixed supplied \(J\). Its expected additional bit cost is polynomial. One may draw (14) first and omit the endpoint call on a failure. For \(J=1\), (14) is just the unit indicator of a uniform residue, recovering the usual zero-flag converse.

The endpoint bit at \(J=0\) is deterministically one. Neither the equivalence nor the conditioned-grid sampler is asserted at \(J=0\); that conditioned grid would be a uniform divisor of \(n\).

The normalized source (9) does not give a nontrivial grid with a uniform positive probability. For distinct primes \(n=pq\), put \(a=(p-1)^{-J}\), \(b=(q-1)^{-J}\). It returns \(m>1\) with probability
\[
                           1-\frac1{(1+a)(1+b)}.
 \tag{15}
\]
On balanced semiprimes this is \(O(n^{-J/2})\) for fixed \(J\); all returned prime labels occur on the explicitly charged rare paths. Conditioning this already normalized output on \(m>1\) would incur its actual event probability unless a different source is acquired.

Finally, separate calls use fresh grids unless an additional coupling is stated. An endpoint bit cannot be treated as an arbitrary threshold of \(K_J\), nor can the returned all-zero-conditioned grid be reused as an unconditioned grid for later count queries. The forward source, the unconditional conditioned-grid sampler, and the same-modulus converse are distinct exact operations. They were developed in joint discussion and use no arithmetic experiment.
