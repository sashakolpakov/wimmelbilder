# Fixed probes and factor probability in common-carrier slates

The acquired common-carrier source has an exact orientation law, but its short transverse relations have a small probability of producing a new mixed scalar square root. This note proves an explicit bound for probes fixed before a fresh carrier. It includes prime powers in the modulus, the bias from completing the prime slate, fixed probe menus, and repeated fresh draws. It does not cover probes synthesized from the current carrier by a new arithmetic operation or constructions with different, large carrier coefficients.

## 1. The experiment and the public probe check

Use the [common-carrier source](common-carrier-prime-slates-with-exact-orientation-laws.md). Its odd input is \(A>1\), its conductor is \(n=A^2\), and
\[
 T_n=\{z\in(\mathbb Z[i]/n)^\times:z\bar z=1\},\qquad
 G=T_n/\{\pm1\},\qquad g=[1+iA].
\]
A raw carrier \(a_{\rm raw}\) is uniform on \(T_n\); the source obtains it as \(u/\bar u\) from a uniform Gaussian unit. Its class is \(a\). An optional probe \(h_{\rm raw}\in T_n\) is fixed before this draw. The source may choose \(h'=h+\varepsilon a\), \(\varepsilon\in\{0,1\}\), while acquiring the prime slate.

There are \(m\) positive slots, with \(m\) odd. A word has positive-slot popcount \(s\), weight \(x\), closing bit \(c\), and probe bits \(d,e\), when present. Write
\[
 t=d-e,\qquad
 j=s-mc+\varepsilon t.
\]
Its raw readout is
\[
 \Gamma=a_{\rm raw}^{\,j}h_{\rm raw}^{\,t}
                           (1+iA)^{x-cT}\pmod{A^2}.           \tag{1}
\]
Without probes put \(t=0\), \(\varepsilon=0\). Then \(|j|\le m\); with probes \(|j|\le m+1\). Feasibility means \(\Gamma^2=(-1)^\eta\) globally for one bit \(\eta\). The residue \(\Gamma/i^\eta\) is then a scalar square root of one. The readout is useful when this scalar has different signs at different prime bases of \(A\), so its gcd with \(A\) after subtracting one is proper.

The case \(j=0\) must be treated separately. Reduce the supplied probe modulo \(A\). If
\[
                       h_{\rm raw}^2=(-1)^\eta\pmod A,       \tag{2}
\]
then \(h_{\rm raw}/i^\eta\) is scalar modulo \(A\) and squares to one. Testing (2), reading the scalar, and taking its gcd with \(A\) are polynomial operations. If its signs are mixed, the probe already gives a factor before any carrier or prime is sampled.

If that check gives no factor, a feasible word with \(j=0\) gives none either. For \(t=0\), (1) reduces to one modulo \(A\). For \(t=\pm1\), its reduction is \(h_{\rm raw}^{\,t}\), and feasibility requires (2). A scalar square root of one modulo an odd prime power is uniquely \(+1\) or \(-1\); lifting from \(A\) to \(A^2\) cannot create new sign choices at the same prime bases. Thus a useful \(j=0\) word merely repeats the probe's already available factor. This also covers the cancellation \(s-mc=-\varepsilon t\). In the no-probe case, \(j=0\) gives only the empty and full words.

The bounds below concern **new** useful readouts after this public probe check.

## 2. Exact local probabilities, including prime powers

For the proof only, write \(A=\prod p^{e_p}\), with odd primes \(p\), and put
\[
             \nu_p=p^{e_p-1}\left(p-\left(\frac{-1}{p}\right)\right),
 \qquad
             B_A(J)=\sum_{j=1}^{J}
                       \prod_{p\mid A}\frac{\gcd(2j,\nu_p)}{\nu_p}.
                                                               \tag{3}
\]
No factorization of \(A\) is required by the source or by the probe check.

The norm-one group modulo \(p^{e_p}\) is cyclic of order \(\nu_p\). At a split prime it is the unit group of \(\mathbb Z/p^{e_p}\). At an inert prime, reduction gives the cyclic order-\((p+1)\) norm-one group in \(\mathbb F_{p^2}\), and its principal-unit kernel is cyclic of order \(p^{e_p-1}\). The two orders are coprime. Equivalently, the latter kernel is the trace-zero line under the odd-prime logarithm, truncated modulo \(p^{e_p}\).

Reduction \(T_{A^2}\to T_A\) is onto, by these local descriptions. Therefore a uniform raw carrier reduces to independent uniform elements in these local cyclic groups. For a fixed nonzero integer \(j\), fixed \(t\in\{-1,0,1\}\), and fixed global sign \(\sigma\), the equation
\[
                    a_{\rm raw}^{\,2j}
                        =\sigma h_{\rm raw}^{-2t}\pmod A     \tag{4}
\]
has probability either zero or exactly
\[
                     \prod_{p\mid A}
                               \frac{\gcd(2j,\nu_p)}{\nu_p}. \tag{5}
\]
Indeed a power map on a cyclic group has kernel of size \(\gcd(2j,\nu_p)\), and every nonempty fiber has that size.

The axis factor \(1+iA\) in (1) reduces to one modulo \(A\). Hence every feasible word satisfies (4), with \(\sigma=(-1)^\eta\). Dropping the weight and popcount conditions only enlarges the event. Union over the two signs, the two signs of \(j\), and, when present, the three values of \(t\), gives
\[
 \Pr(\text{some new useful word in a fresh raw carrier})
 \le
 \begin{cases}
       \min(1,\,4B_A(m)),&\text{without a probe},\\
       \min(1,\,12B_A(m+1)),&\text{with one fixed probe}.
 \end{cases}                                                  \tag{6}
\]
This bounds the existence of any useful word, so it also bounds one uniform conditional orientation sample. Enumerating every word cannot evade it. The bound allows every \(\varepsilon\) the acquisition routine might select: all resulting coefficients \(j\) were already included.

## 3. Conditioning on an acquired prime slate

The published prime source draws a new uniform carrier in each outer attempt. It caps all prime searches, and its probability of completing an attempt is at least \(3/8\). This uses one common annulus and the favorable exceptional-character half, not an assumption that each arbitrary target class has a prime-density lower bound.

Let \(S(a_{\rm raw})\in[0,1]\) be the completion probability conditional on a raw carrier, with all other input fixed. Restarting unsuccessful attempts gives the returned raw carrier distribution proportional to \(S(a_{\rm raw})\) times uniform measure. Since \(\mathbb E S\ge3/8\), its density relative to uniform measure is at most \(8/3\). This remains true when prime acquisition chooses between the two probe shifts. Thus (6) implies
\[
 \Pr(\text{some new useful word in a returned slate})
 \le
 \begin{cases}
       \min(1,\,(32/3)B_A(m)),&\text{without a probe},\\
       \min(1,\,32B_A(m+1)),&\text{with one fixed probe}.
 \end{cases}                                                  \tag{7}
\]
No independence between the carrier and the completed primes is asserted or needed.

Actual Gaussian generators realizing the same specified classes differ in their raw ratios by global signs. They therefore cannot change whether the scalar readout has mixed local signs. The conditional uniform norm law remains exact, but prime realization cannot add a new signature to (1).

## 4. Semiprimes and paid repetitions

For \(A=pq\) with distinct odd primes,
\[
 \nu_p\nu_q\ge(p-1)(q-1)\ge4A/9,\qquad
 \gcd(2j,\nu_p)\gcd(2j,\nu_q)\le4j^2.
\]
Consequently
\[
                         B_A(J)\le \frac{9J^3}{A}.           \tag{8}
\]
In particular, with one fixed probe, (7) is at most
\[
                         \min(1,\,288(m+1)^3/A).             \tag{9}
\]
The statement does not require the primes to be balanced; balanced inputs are a useful comparison with the all-input target.

A menu of \(R\) probes fixed before a raw carrier, none already useful under (2), multiplies the raw bound by at most \(R\), by the union bound. This is a statement about checking the one-probe laws from that menu. It does not assume that an arbitrary slate with all \(R\) probe pairs has a polynomial enumeration. Separate acquired-slate calls have the corresponding bound (7).

The same estimates hold conditionally on prior history when each new probe or fixed menu is chosen before its next independent raw carrier. Thus \(K\) fresh raw draws and menus of size at most \(R\) have success probability at most \(12KR B_A(J)\), if all effective coefficients are bounded by \(J\). If \(K\) is a stopping time with finite expectation, replace \(K\) in this bound by \(\mathbb E K\): sum the conditional success indicators over draws. Likewise \(K\) separately completed calls have upper bound \(32KR B_A(J)\), with an expected-call version under the same before-carrier restriction. These estimates include probes selected from earlier failed draws; they do not include probes selected from the current carrier.

For \(L=\log(2A)\), \(Q_A=L^{1/4}(\log L)^{3/4}\), and \(K,R,J\le\exp(O(Q_A))\), (8) gives
\[
                   \Pr(\text{new useful readout})
                         \le\exp(-L+O(Q_A))                  \tag{10}
\]
on distinct-prime inputs, unless the bound is replaced by the trivial one. This is much smaller than \(\exp(-O(Q_A))\). In the published binary-depth range, \(m=O(\log(2+T))=O(L)\). All these conclusions allow testing every enumerated word, rather than paying for only one random orientation.

## 5. The boundary of this statement

The proof uses a nonzero **numerically bounded** carrier coefficient and a right-hand side in (4) fixed before that carrier. An adaptive public probe can destroy the latter condition. A different construction may also encode large binary coefficients of the carrier while retaining a paid enumeration. Neither is covered by (6) merely because its input has short written length.

For example, a probe deliberately set equal to a known carrier power changes the exponent in (4); if it cancels the carrier completely, the resulting identity alone contributes no mixed sign. More generally, a large binary exponent leads to the actual local factors \(\gcd(2j,\nu_p)/\nu_p\), not to the short-\(j\) estimate (8). Obtaining useful local annihilation from such exponents is an additional arithmetic problem, rather than a consequence of the orientation enumeration.

The conclusion concerns the mixed scalar-root readout of the specified common-carrier law. It does not exclude independent gcd exits, a newly acquired useful adaptive probe, a different slate equation, or another factoring method. In particular it is not a lower bound for general algorithms. It shows that the current fixed-before-carrier source, even with its exact prime setup and full word enumeration, does not itself provide the required useful-factor probability on balanced inputs.
