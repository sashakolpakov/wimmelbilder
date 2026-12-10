# Prime progressions and joint prime lifts from a fixed zero-free half-plane

This note prices two different prime suppliers: an exact uniform prime in a specified reduced progression at polynomial numerical height, and a short joint prime lift of a uniformly sampled unit square. The second conditions the square and prime together; it is not a completion oracle for every fixed square. Both preserve an already sampled private square-root fiber when the stated conditioning depends only on the public square. No global number-field square or factor-producing incidence is inferred.

The analytic literature input is OpenAI, [The Quasi-Riemann Hypothesis, 30 September 2026, Theorem 1.1, printed page 4](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf). Its precise conclusion is that ALL Dirichlet \(L\)-functions have no zero in \(\Re s>7/8\), uniformly in conductor and height; the principal pole at one is allowed. The PDF is 1588969 bytes, SHA-256 8fe93046f8cf5ef1ba5969c89addc02d76311adc4ee907509ff9cd96f7ec99e7. This note audits consequences of that theorem, not its 199-page proof. [Tao's 19 October discussion](https://terrytao.wordpress.com/2026/10/19/a-sketch-of-the-proof-of-non-existence-of-siegel-zeroes/) describes the uniform Dirichlet conclusion as established while explicitly distinguishing the ongoing digestion of the analytic arguments.

A convenient additional primary statement is [the 5 October companion, Corollary 1.2, printed page 2](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf). Its PDF is 784503 bytes, SHA-256 f919b57829b178c8e60e7c17b018cf773e7907cf642ef5a3347d8a826e8dbf18. Both files are bound to the displayed repository commit. No arithmetic experiments are used.

## 1. A uniform effective prime-progression consequence

The companion states
\[
 \sup_{\substack{1\le Q\le x\\(a,Q)=1}}
 \left|\pi(x;Q,a)-\frac{\operatorname{li}(x)}{\varphi(Q)}\right|
       \le C_0 x^{11/12}\log x,\qquad x\ge2,                 \tag{1}
\]
with an absolute effective constant. Subtract the estimates at \(X,2X\). There is an absolute effective \(C_1\) such that
\[
 \pi(2X;Q,a)-\pi(X;Q,a)
 \ge\frac{X}{\varphi(Q)\log(2X)}
                      -C_1X^{11/12}\log(2X).               \tag{2}
\]
For example it suffices that
\[
 X^{1/12}\ge2C_1Q\log^2(2X),\qquad X\ge2Q.                \tag{3}
\]
There is an absolute effectively computable integer \(A\ge1\) for which
\[
                       X=A(Q+2)^{32}                     \tag{4}
\]
satisfies (3) for EVERY \(Q\ge1\). Indeed the ratio of the left side to the right side in (3) is bounded below by a positive absolute constant times
\(A^{1/12}/(\log(2A)+1)^2\), using the bounded functions
\(\log^2(Q+2)/(Q+2)^{5/3}\). Increase \(A\) until this explicit inequality holds. The cited effective constant, not a conductor-dependent threshold, is the only constant needed.

Thus
\[
       \#\{p\in(X,2X]:p\equiv a\bmod Q\}
                    \ge\frac{X}{4\varphi(Q)\log X}.       \tag{5}
\]
One may instead use \(X=Q^C\) for all \(Q\ge2\), after increasing the absolute effective exponent \(C\); (4) records a simpler finite-input convention.

Choose uniformly among the integers in \((X,2X]\) congruent to \(a\bmod Q\), and accept exactly those certified prime by a deterministic polynomial-time primality test. There are at most \(2X/Q\) candidates. Hence acceptance is at least
\[
                   \frac{Q}{8\varphi(Q)\log X}
                         \ge\frac1{8\log X}.              \tag{6}
\]
Every accepted prime is exactly uniform on that finite prime set. Sampling the progression index uses ordinary finite uniform bits; each proposal has \(O(\log(Q+2))\) bits and polynomial bit work. Expected total bit work is polynomial in \(\log(Q+2)\). Neither factoring \(Q\), computing \(\varphi(Q)\), nor evaluating an \(L\)-function is part of the algorithm.

The constant \(A\) is effective rather than numerically optimized here. If one does not hardcode it, a fully specified alternative tries \(X_j=2^j(Q+2)^{32}\), with \((j+1)^2\lceil\log_2(2X_j)\rceil\) proposals at stage \(j\), and stops at the first prime. Once the absolute threshold stage is reached, (6) makes the remaining tail summable with polynomial expected bit work. This alternative has its literal stage-mixture law; it is NOT described as uniform on one fixed interval.

## 2. A smooth character estimate with no hidden conductor constants

For the joint supplier we need a character estimate, not a summation of progression errors over all residues. Set
\[
 w(u)=
 \begin{cases}(u-1)^2(2-u)^2,&1\le u\le2,\\0,&\text{otherwise}.
 \end{cases}
 \qquad \int w(u)\,du=1/30,\quad 0\le w\le1 .
\]
For every character \(\chi\bmod Q\), including imprimitive and principal ones, the quoted zero-free theorem implies the effective uniform estimate
\[
 \sum_{n\ge1}\Lambda(n)\chi(n)w(n/X)
   =\mathbf1_{\chi=\chi_0}\frac{X}{30}
                   +O(X^{15/16}\log(Q+2)).                \tag{7}
\]
Here the implied constant is absolute and effective.

For completeness, the required classical analytic interface is [Montgomery--Vaughan, Multiplicative Number Theory I, Lemma 11.1, printed page 359](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf). It gives the local partial-fraction formula for \(L'/L\), uniformly for all characters and \(5/6\le\sigma\le2\), with error \(O(\log(Q(|t|+3)))\). The number of zeros in its fixed-radius disk is \(O(\log(Q(|t|+3)))\), by the same effective Jensen estimate: the Euler product bounds \(L(3/2+it,\chi)\) below, and partial summation of the bounded periodic character sums gives polynomial \(Q(|t|+3)\) growth on a larger fixed disk. For the principal character remove the pole before applying Jensen.

On \(\sigma=15/16\), every zero has horizontal distance at least \(1/16\) by Theorem 1.1. The pole at one has the same fixed distance from this line. Therefore
\[
 \left|\frac{L'}{L}(15/16+it,\chi)\right|
                   \ll\log(Q(|t|+3)).                    \tag{8}
\]
Imprimitive omitted Euler factors have their zeros on \(\Re s=0\); their logarithmic derivatives in this strip are also \(O(\log(Q+2))\). There is no exceptional-zero term, unknown conductor cutoff, or height cutoff.

The Mellin transform \(\widehat w(s)\) decays as \(O((1+|t|)^{-2})\) uniformly on the fixed strip, by two integrations by parts. Begin the absolutely convergent Mellin integral for \(-L'/L\) on \(\sigma=2\), and shift to \(15/16\). The horizontal integrals vanish by (8), and the only crossed pole is the principal one, with residue \(X\widehat w(1)=X/30\). Integrating (8) proves (7). This is a direct consequence audit; it does not use any character-dependent constants from intermediate stages of the cited QRH proof.

## 3. An actual short joint prime lift

Fix once and for all an even integer \(D\) and a unit \(r\bmod D\). Supply odd \(N>1\), coprime to \(D\). Draw a uniform unit \(Y\bmod N\), put \(y=Y^2\bmod N\) in \(\{1,\ldots,N-1\}\), and choose the unique
\[
 k\in\{D+1,\ldots,2D\},\qquad
                  \ell=kN-y\equiv r\pmod D.              \tag{9}
\]
Then \(DN<\ell<2DN\), and \(\ell\) is a unit modulo \(DN\). Test \(\ell\) for primality and redraw the WHOLE \((Y,y,\ell)\) on failure. The law is an explicit joint rejection source.

Let \(\omega=\omega(N)\). The unit squares modulo odd \(N\) form a subgroup of size \(\varphi(N)/2^\omega\); the kernel of squaring has size \(2^\omega\). The candidate \(y\)'s are therefore uniform on that subgroup, and (9) is a bijection between them and the integers in \((DN,2DN)\) satisfying
\[
             \ell\equiv r\bmod D,\qquad
                    -\ell\in(\mathbb Z/N)^{\times2}.      \tag{10}
\]
Exactly \(2^\omega\) quadratic characters modulo \(N\) detect this subgroup. Each has conductor dividing \(N\), even for prime-power factors.

Use character orthogonality for (10), weight by \(w(n/(DN))\), and apply (7) to each product of a character modulo \(D\) and a quadratic character modulo \(N\). Every product has modulus \(DN\), and coprimality gives exactly ONE principal product. The result is
\[
 \sum_{\substack{n\equiv r\ (D)\\-n\in(\mathbb Z/N)^{\times2}}}
       \Lambda(n)w(n/(DN))
  =\frac{DN}{30\varphi(D)2^\omega}
                      +O_D(N^{15/16}\log(N+2)).           \tag{11}
\]
The error does not acquire a factor \(2^\omega\): the same number of terms is averaged by the orthogonality denominator. The relative error does contain \(2^\omega\).

Uniformly \(2^{\omega(N)}=N^{o(1)}\), effectively. For any fixed \(\delta>0\), split primes at \(2^{1/\delta}\) to obtain \(2^\omega\le C_\delta N^\delta\), with an effective absolute \(C_\delta\). Take \(\delta<1/16\). Prime powers with exponent at least two contribute at most \(O_D(\sqrt N\log^2(N+2))\). Thus, for an effective threshold depending only on the FIXED \(D\), the number of primes satisfying (10) is at least
\[
                         c_D\,\frac{N}{2^\omega\log N}.   \tag{12}
\]
Divide by the exact candidate count \(\varphi(N)/2^\omega\). The rejection probability of success is at least \(c_D/\log N\). All proposed integers have \(O(\log N)\) bits, so the source has expected polynomial bit work. The character family, \(\omega(N)\), and \(\varphi(N)\) are used only in the proof, never enumerated or computed by the sampler.

For the finitely many inputs below the effective threshold, a direct factorization is a bounded-size factor exit. One may instead enumerate the exact finite source and return EMPTY if its prime set is empty, but that is a different stated interface. The all-input factoring application uses the former convention.

Uniform units can themselves be acquired by gcd rejection. A proper gcd is a verified factor; otherwise rejection from all residues has inverse-polynomial acceptance. Conditional on the unit branch, the above law is exact.

## 4. The retained private-root law

For a fixed public square \(y\), its \(2^\omega\) unit roots are equally likely under the original uniform-unit draw. Primality of (9) depends ONLY on \(y\) and \(N\). Hence after acceptance, conditional on the accepted public \((y,k,\ell)\), the private \(Y\) is still exactly uniform on that entire square-root fiber. The accepted \(\ell\) is uniform on the prime subset (10).

This does not assert polynomial expected completion for each PREWRITTEN \(y\) inside \((DN,2DN)\). That set can contain no prime for a particular \(y\). The source redraws \(y\) when it rejects. If fixed-\(y\) completion is required, use Section 1 with the reduced CRT class modulo \(DN\) at its larger polynomial height. That sampler also preserves any preexisting conditional private fiber, because its prime law depends only on the public \(y\).

For any later exact public predicate or field choice based only on this public parent, the same conditional-root statement persists. Conditioning on the actual successful gcd with \(Y\) is private-dependent and is not identified with the public-predicate law.

## 5. Two useful arithmetic specializations

For \((D,r)=(40,39)\), (9) is the interval \((40N,80N)\) source with \(U=-\ell\equiv1\bmod40\). For \((D,r)=(200,79)\), it gives
\[
 \ell\in(200N,400N),\quad
 U=-\ell\equiv1\bmod8,\quad U\equiv21\bmod25 .
\]
After factors two and five are removed, both are reduced-progressions sources. The second choice gives \(v_5(U-1)=1\) without an additional residue rejection.

In either case, \(\ell\equiv-y\bmod N\), \(\ell\equiv3\bmod4\), and \(\ell\equiv4\bmod5\). Quadratic reciprocity for the Jacobi symbol gives
\[
 \left(\frac N\ell\right)
 =\left(\frac\ell N\right)(-1)^{(N-1)/2}
 =\left(\frac{-y}N\right)\left(\frac{-1}N\right)=1,
 \qquad \left(\frac5\ell\right)=1.                         \tag{13}
\]
Thus \(N/5\) has a square root modulo the KNOWN prime \(\ell\). It can be computed in expected polynomial bit work by the ordinary prime-field algorithm; its smaller representative fixes any internal tie. This calculation does not factor \(N\).

If a separate large square denominator is desired, Section 1 also supplies a known prime \(c\equiv1\bmod200N\). Then \((N/c)=(5/c)=1\), and a root of \(N/5\) lifts uniquely to \(c^2\) after its sign is fixed. CRT combines the roots modulo \(\ell,c^2\) with an odd parity. Both primes have \(O(\log N)\) bits, and they are distinct by their residues modulo 200. This is an optional larger-height supplier, not needed for the adjacent-point construction.

The prime supplier repairs an actual arithmetic acquisition step. It does not prove that a subsequent field-square list is nonempty, produce a new independent modular square root, or establish the target factoring runtime.

