# Square-key equations and a positive fit that must produce a new root

5 December 2026. This note records a bounded mathematical advance toward the classical expected-complexity question. It does **not** prove an expected $L_N[1/4,O(1)]$ factoring algorithm. The positive fit below has not been acquired for a useful affordable feature dictionary. The polynomial and periodic conclusions concern this particular exact fitting method, not arbitrary factoring algorithms or all possible factor exits.

The input in the useful-reader sections is an odd squarefree semiprime $N=pq$, with distinct primes. Neither prime is an algorithmic input. The row-space argument works more generally for squarefree odd $N$, but that does not supply the bounded receiver multiplicity needed for the semiprime reader on arbitrary composites.

## 1. An actual extension of the native-key row learner

The source is the literal set $0\le r<N$, with key $r^2\bmod N$. Let $S$ be its set of keys. Suppose $T$ is an integer matrix of marked histograms, all supported on $S$. Its columns need not have nonnegative entries. Suppose their absolute column sums are bounded by a written $H$, and their Fourier transfers at specified frequencies can be evaluated to requested binary precision at a charged cost.

For a prime $\ell\mid N$, let $S_\ell$ denote the local squares, including zero. This is a proper subset of $\mathbb F_\ell$. The Fourier map from functions supported on $S_\ell$ to their nonzero-frequency values is injective. Indeed, vanishing at all nonzero frequencies would make the extended function constant on $\mathbb F_\ell$, whereas its value is zero outside the proper subset $S_\ell$.

The Chinese remainder theorem identifies $S$ with $\prod_{\ell\mid N}S_\ell$. Unit frequencies correspond to tuples of nonzero local frequencies, up to invertible coordinate scalings. The tensor product of the injective local maps is injective. Consequently the unit-frequency rows of $T$ have exactly the same column relations as $T$. This also applies to one fixed unit multiple of the square support.

The rational row-learning argument in [Positive native-key transport](/Users/sasha/morerumor/POSITIVE_NATIVE_KEY_TRANSPORT.md), under “Learning the simultaneous rational equations,” therefore applies with uniform **unit** frequencies. These are sampled by uniform residues and gcd rejection. A proper gcd can be reported as a factor; the analysis may instead continue the ideal rejection process. No factorization is needed to sample a unit.

For completeness, the two parts of that argument remain valid. The Galois action $\zeta_N\mapsto\zeta_N^u$ is transitive on unit frequencies. If their row rank is $r_0$, a current rank-$j$ span is escaped by a fresh uniform unit frequency with probability at least $(r_0-j)/r_0$: average all multiplicative translates of a fixed $r_0$-row basis. For an order-$j$ minor, every conjugate has absolute value at most $V=d!H^d$, where $d$ is the number of marked columns. A nonzero minor is an algebraic integer of nonzero integral norm. At least half its Galois conjugates exceed $1/(2V)$ in absolute value, since otherwise the product of the conjugate bounds is less than one. Common random multiplicative translates thus permit numerical rank tests with controlled error. The final column relations are rational because the original integer matrix and these Fourier rows have the same kernel. Bounds on minors of the original matrix permit rational reconstruction. This is the same algorithm and error accounting as the cited native-key proof, with the injectivity just proved replacing prime-modulus Fourier invertibility.

The marked sums for polynomial features are genuinely priced. Hiary's [Theorem 1.1, *Annals of Mathematics* 174 (2011), 859–889](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2) evaluates
\[
 K^{-j}\sum_{r=0}^{K}r^j e^{2\pi i(ar+br^2)}
\]
with cost polynomial in $(j+1)\log(K/\varepsilon)$ and the indicated precision. For unscaled integer marks increase precision by $j\log_2 K$ and the necessary additional logarithmic terms. Set $K=N-1$ and use the rational quadratic phase. The zero-frequency polynomial totals and prefix totals are computed by finite differences. Known arithmetic-progression restrictions are handled by substitution and binomial expansion, with every progression and degree charged. This imports an individual-sum algorithm, not an algorithm for an unpriced outer sum over all frequencies.

Two limitations are essential. At a repeated prime power, a complete lift of a unit-square residue modulo $\ell^{e-1}$ is supported on squares modulo $\ell^e$ and is annihilated by primitive frequencies; the injectivity fails. Also, one cannot combine the two square cosets and the uniform arm from the unrestricted signed source and reuse this argument. Its nonzero signed histogram already has zero primitive-frequency transform. A theorem about a single square support is not a theorem about that larger source.

## 2. Requiring a useful partner rather than a defining root

Let $z(s)=(1,s,\ldots,s^7)^T$. Each square-key fiber has at most four physical residues. Choose written integer feature dictionaries $f(r)$ and $g(s)$. Their product transfers, the required receiver powers through degree fourteen, and donor prefix sums must all be priced. With PSD Grams define
\[
 M(r)_{ij}=f(r)^T C_{ij}f(r),\qquad w(s)=g(s)^TDg(s).
\]
Here the block matrix $C$ is PSD, so $M(r)$ is PSD at each physical residue. Impose the exact all-key equations
\[
 \sum_{r^2=a}M(r)=\sum_{s^2=a}w(s)z(s)z(s)^T.                 \tag{1}
\]
The row learner above acquires these rational linear equations under its priced-transfer hypotheses. Mere feasibility is insufficient: the identity matching can return the root already supplied by the donor.

Define $q_r(T)=(T-r)(T-(N-r))$. Let $Q_r$ have six rows, the coefficient vectors of $T^j q_r(T)$ for $0\le j\le5$, each padded to length eight. Use the normalization
\[
 \sum_{r=0}^{N-1}\operatorname{tr}(Q_rM(r)Q_r^T)=1.          \tag{2}
\]
This is linear in the Gram unknowns and uses donor feature products multiplied by powers of $r$ only through degree four. Its summands are nonnegative. Positive prefix selection therefore returns $r$ with positive summand, without division by an unknown matching probability. Select a row vector $a^T$ of $Q_r$ for which $a^TM(r)a>0$.

Write $a_0=r^2\bmod N$ and let $H_{a_0}$ be the right side of (1). Positivity gives $0\preceq M(r)\preceq H_{a_0}$. Hence every column, and therefore $M(r)a$, lies in the span of the at most four actual vectors $z(s)$ at that key with positive receiver weight. The eight entries of $M(r)a$ are moments of at most four distinct integer nodes. The exact Hankel/Vandermonde argument in the native-key note recovers all nodes of its minimal representation by rational linear algebra and univariate factorization.

At least one recovered node lies outside $\{r,N-r\}$. Otherwise $a^TM(r)a$ would be zero, since the polynomial represented by $a$ vanishes at both defining nodes. A nonunit donor cannot have positive summand: its fiber is just $\{r,N-r\}$, or the singleton $\{0\}$, on which every row polynomial vanishes. Thus the chosen donor is a unit. A recovered nondefining root $s$ satisfies $s^2=r^2\bmod N$ but $s\not\equiv\pm r\bmod N$; $\gcd(s-r,N)$ is a proper factor.

This is an actual **sufficient fitting criterion**. It can be searched by the rational diagonally-dominant LP cone in the native-key construction, or a supplied rational PSD fit can be checked and used. A real PSD feasibility theorem with this new normalization would need its own size bound or a supplied norm cap; the old trace-normalized bounding argument must not be imported silently. No feasible useful dictionary is claimed here. The semiprime promise and all transfer and prefix costs remain part of the statement.

## 3. Why low-degree polynomial fits cannot meet (2)

Suppose every entry of
\[
 H(X)=M(X)-w(X)z(X)z(X)^T
\]
is a polynomial of degree at most $D<p+q-2$. There are $q-1$ nonzero multiples of $p$ and $p-1$ nonzero multiples of $q$ in the physical residue interval. These are distinct. Each has exactly the two-root fiber $\{r,N-r\}$. Equation (1) therefore implies that every entry of $H(X)+H(N-X)$ vanishes at these $p+q-2$ points. The degree bound makes it identically zero.

For every $1\le r<N$ it follows that
\[
 M(r)+M(N-r)=w(r)z(r)z(r)^T+w(N-r)z(N-r)z(N-r)^T.
\]
All four matrix terms here are PSD. The range of $M(r)$ is consequently contained in $\operatorname{span}\{z(r),z(N-r)\}$. At zero, (1) directly says $M(0)=w(0)z(0)z(0)^T$. Every summand of (2) is zero. This rules out the useful exact fit for this dictionary; it does not bound other ways of finding factors or the separate early-gcd exits of the row-learning algorithm.

The degree includes the receiver powers: if $M$ has entry degree $D_M$ and $w$ degree $D_w$, one may take $D=\max(D_M,D_w+14)$. The nonlinear moment decoder is fully included in this argument. It is not an independent-receiver concentration argument.

For rational entries with a common denominator $B$ nonzero at all physical residues, write $H=A/B$. The same conclusion follows if $\deg A+\deg B<p+q-2$, by applying the zero count to
$A(X)B(N-X)+A(N-X)B(X)$. This is an obstruction, not a claim that such rational marked transfers are cheaply computable.

## 4. Small periodic features do not remove this obstruction

Suppose on each residue class $t\bmod L$ the entries of $H$ equal polynomials $h_t(X)$ of degree at most $D$, and $\gcd(L,N)=1$. On that class the reflected expression is
$h_t(X)+h_{N-t\bmod L}(N-X)$. It vanishes at at least
\[
 \left\lfloor\frac{q-1}{L}\right\rfloor+
 \left\lfloor\frac{p-1}{L}\right\rfloor
\]
distinct nonunit nodes. If this number exceeds $D$, each reflected polynomial is identically zero, giving the same PSD conclusion. Thus periods and degrees both bounded by $\exp(O(Q_N))$, where $Q_N=(\log N)^{1/4}(\log\log N)^{3/4}$, do not help for large semiprimes. A proper gcd of $L$ and $N$ already supplies a factor; $N\mid L$ costs a period of at least $N$.

There is also a version without a small common period. Expand the reflected entries as $\sum_{\omega\in\Omega}\omega^r P_\omega(r)$, with $R=|\Omega|$ and degrees at most $D$. If $\omega\mapsto\omega^p$ is injective on $\Omega$, restriction to the nonzero multiples of $p$ is a recurrence of order at most $R(D+1)$ with nonzero leading and constant coefficients. Its first $q-1$ values are zero. If $q-1\ge R(D+1)$, it is identically zero; distinct exponential-polynomial modes are independent, giving every $P_\omega=0$. Coprimality of $p$ to all supplied periods guarantees the needed injectivity. This covers sums of small-period features even when their least common multiple is large, provided the expanded mode count is charged. These conclusions concern exact fits only.

## 5. What remains to acquire

The next positive step would be an actually priced feature family outside the preceding restrictions, together with a proof that (1)–(2) is feasible in the searched cone at quarter-exponent written cost. Pointwise feature evaluation alone is not enough. For example,
\[
 \sum_{r=0}^{N-1}\operatorname{Jacobi}(r,N)^2=\varphi(N),
\]
and for a known unit $s$,
\[
 \sum_{r=0}^{N-1}\operatorname{Jacobi}(r^2-s^2,N)^2=(p-2)(q-2).
\]
Their exact aggregate pricing already determines $p+q$ and hence the factors. Declaring these marks available would assume the missing operation.

No statement here proves positive joint matching and saved-root mass for the original factoring source, nor an all-input expected exponent improvement. No source or factoring instances, numerical search, build, or Git mutation were used. The manuscript review remains a separate completed task. Historical stopped tasks and partials were not accessed. The row extension was checked by the continuity reviewer; the polynomial and periodic identities by the norm-family reviewer; the useful normalization by the positive-fit reviewer and its independent finite checker. This written synthesis still requires a whole-file receiving review.
