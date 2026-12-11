# Native Quaternion Sources and Factor Recovery

Semiprime Research Project — Thanksgiving, 2026

Research update: 11 December 2026.

The current eight-page [preprint PDF](https://github.com/sashakolpakov/wimmelbilder/blob/main/manuscript/native-quaternion-sources-and-factor-recovery.pdf) and [LaTeX source](https://github.com/sashakolpakov/wimmelbilder/blob/main/manuscript/native-quaternion-sources-and-factor-recovery.tex) give complete arguments for the latest results, with explicit dependency contracts. The [reference manuscript](https://github.com/sashakolpakov/wimmelbilder/blob/main/manuscript/conditional-annihilators-and-feedback.md#ms420-native-joint-sources-and-factor-revealing-selection) contains the same update as MS420. The historical selected article is preserved separately.

The all-input classical expected L_N[1/4,O(1)] factoring target remains open. Exact positive joint sampling is acquired; the stronger normalization and promised compression operations described below are receivers, with acquisition at the target cost still missing.

The [recovery archive](https://github.com/sashakolpakov/wimmelbilder/blob/main/research/2026-12-11-native-recovery/README.md) contains frozen sources, review receipts and the interruption audit. All 301 Markdown files explicitly named in the eight workers’ public handoffs were found. This does not certify unsaved work or every historical source.

## MS420. Native joint sources and factor-revealing selection

This update consists of ordinary mathematical proofs, not new Lean certificates or numerical experiments. Write $L=\lceil\log_2(2N)\rceil$ and $Q_N=(\log N)^{1/4}(\log\log(N+3))^{3/4}$. The objective is complete expected bit work $\exp(O(Q_N))$, including rejected attempts, conditioning, reconstruction and verified recursive splitting.

### An acquired positive joint law

For supplied units $c_i,d_i$ modulo odd $N$, let
\[
T_i=\{(x,y)\in\{0,\ldots,N-1\}^2:x^2+d_i y^2=c_i\pmod N\}.
\]
For a fixed number $r$ of operands and a rational complex polynomial $F$ of degree at most $D$ in each of their $2r$ canonical coordinates divided by $N$, an exact factor-or-sample procedure acquires the law proportional to $|F|^2$ on $\prod_iT_i$ in expected $\operatorname{poly}(D,L,\text{coefficient data})$ work, or reports EMPTY when its finite mass is zero. Numerical degree is charged; the exponent depends on fixed $r$.

The unit-conic source gives uniform proposals. For a primitive frequency, the exact Gauss reduction is
\[
\sum_{T_i}e_N(hx+ky)=\left(\frac{-d_i}{N}\right)
\operatorname{Kl}_N\left(-c_i,-(h^2+d_i^{-1}k^2)/4\right).
\]
Trial division through a polynomial cutoff either finds a factor or makes the retained frequencies primitive. The all-modulus Weil bound and discrepancy inequality compare the finite polynomial Gram with the box Gram; an explicit complementary gate enumerates only when $N$ is itself polynomially bounded in the charged parameters. If $Z=\int_{[0,1]^{2r}}|F|^2$, the large branch proves
\[
2^{-r}Z\le\mathbb E|F|^2\le(3/2)^rZ,
\qquad \sup|F|^2\le(D+1)^{4r}Z.
\]
The exactly computable rational box integral therefore supplies a rejection envelope, with at most $2^r(D+1)^{4r}$ expected proposals. No finite weighted-normalizer oracle is assumed. The [complete source](https://github.com/sashakolpakov/wimmelbilder/blob/main/research/2026-12-11-native-recovery/sources/joint-polynomial-tilts-of-native-residual-norm-tori-discussion.md) gives the all-input gates and bit bounds.

The completed residue tuple can subsequently be coupled to exact native norm-one lifts and norm-$N$ normalizers, or a proper factor. Its law is not asserted to remain unchanged after conditioning on a residue-dependent factor exit. On balanced squarefree inputs, the density envelope also shows that fixed-$r$, quarter-budget polynomial weights cannot amplify the specified trace or norm-gcd events, whose uniform probability is $O(1/p+1/q)$, to the required rate. This is a scoped limitation of those events, not a lower bound for all joint operations.

### A promised compression with a private-root readout

The exact native norm lift acquires $\gamma$ of a supplied positive unit norm $b$, or returns a factor. Thus two quaternion rows $A=(1,\gamma)$ and $B=(0,\gamma)$ have real Gram $\bigl[\begin{smallmatrix}b+1&b\\b&b\end{smallmatrix}\bigr]$. A one-row compression with the same real Gram and native-unit denominators would give the pure quaternion $\overline{A'-B'}B'$ of norm $b$. The five-variable norm-lift theorem does not supply that trace-zero condition.

There is an explicit all-input benchmark. First remove factors two and three and handle primality and exact prime powers. On the remaining input, acquire $u^2+v^2=-1\pmod N$ by the modular norm source and put
\[
C=\begin{pmatrix}1&0&0\\0&1&0\\-u&-v&N\end{pmatrix},
\qquad G=C^{\mathsf T}C.
\]
Then $G$ has Smith invariants $(1,N,N)$, determinant $N^2$, a written rational isometry to the standard three-square form, and
\[
x^{\mathsf T}Gx=-(v x_1-u x_2)^2\pmod N.
\]
Its pure lattice is closed under the quaternion cross product. Privately choose a unit $r$ with $1-r^2$ a unit, and publish only the positive CRT lift $b\equiv-r^2\pmod N$, $b\equiv1\pmod8$. The corresponding public two-row pair has a one-row native compression of polynomial bit height: the three-square theorem gives global existence, and compatible smooth native targets plus congruence repair give the denominator and height promise. These are existence arguments, not acquired witnesses.

Any public compression would produce $s^2=-b=r^2\pmod N$. Conditional on its public transcript the private signs of $r$ remain independent, so $\gcd(s-r,N)$ and $\gcd(s+r,N)$ split an input with at least two distinct prime factors with probability at least one half. All other work is polynomial. The [complete promised receiver](https://github.com/sashakolpakov/wimmelbilder/blob/main/research/2026-12-11-native-recovery/sources/promised-native-one-row-compressions-and-private-root-recovery-discussion.md) proves the exact order, all-power Smith calculation and height promise. The compression algorithm remains missing.

### Three distinct rational-filter interfaces

After removing factors two and three, consider the explicitly split conic $T:x^2-y^2=4\pmod N$, parametrized by $x=t+t^{-1},y=t-t^{-1}$ for units $t$. Let $\tau=[2+2^{-1}]_N$ and, on canonical integer traces, set
\[
W_\varepsilon(x)=\frac{\varepsilon^2}{\varepsilon^2+(x-\tau)^2},
\qquad\varepsilon=N^{-2}.
\]
The critical fiber has $C_N=2^{\omega(N)}$ points. Its raw sum and normalized expectation satisfy
\[
Z=\sum_TW_\varepsilon=C_N+\delta,\quad 0\le\delta\le N^{-3},
\qquad\mu=\mathbb E_TW_\varepsilon=Z/\varphi(N).
\]
For squarefree semiprimes, $4\le Z<4+14\varepsilon^2$ makes the raw sum easy to approximate by four. This does not acquire $\mu$ or a conditional sample.

For every odd $N$, $E=\varphi(N)/2^{\omega(N)}$ is an integer. An approximation to $\mu$ with absolute error at most $1/(64N^2)$ determines $E$ by rounding its reciprocal. The known integer $2^L E$ is a multiple of $\varphi(N)$ and gives full factorization through the repeated-square splitter. An exact draw proportional to $W_\varepsilon$ also factors: it lands on the critical fiber with probability $1-O(N^{-3})$, and mixed CRT root choices split with probability at least one half after prime-power preprocessing.

Conversely, supplied factors give an exact sampler in polynomial expected work. Use the envelope $1_{\rm critical}+\varepsilon^2$, a mixture of uniform critical roots and uniform torus points with respective masses $C_N$ and $\varepsilon^2\varphi(N)$, and the exact rational acceptance test. Acceptance is at least $C_N/(C_N+\varepsilon^2\varphi(N))$. The [full proof](https://github.com/sashakolpakov/wimmelbilder/blob/main/research/2026-12-11-native-recovery/sources/a-rational-critical-trace-filter-and-its-two-normalization-interfaces-discussion.md) keeps raw summation, normalized expectation and conditional sampling separate.

### Evidence and the remaining theorem

The [source manifest and review index](https://github.com/sashakolpakov/wimmelbilder/blob/main/research/2026-12-11-native-recovery/INDEX.md) bind the files used here. The interruption audit recovered saved work absent from the latest parent handoff and completed the missing final-byte review of the rational filter's all-input extension. The [PR #4 audit](https://github.com/sashakolpakov/wimmelbilder/blob/main/local-research/reports/post-merge-audit.md) separately records the exact certificate results and limits of author-reported numerical evidence; no missing raw experimental records were reconstructed.

An actual all-input supplier must still acquire a useful relation, the promised compression, the normalized rational expectation, or another sufficient output in expected $\exp(O(Q_N))$ total work. Bounded witness existence, cheap pointwise weight evaluation, raw mass and a conditional receiver do not establish that bound.

