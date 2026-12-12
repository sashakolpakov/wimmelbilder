# Directions of hidden prime-padding moments and factor lists

Alexander Kolpakov — Thanksgiving 2026

The sign of a hidden padding mean contains enough information for factor recovery, even when its magnitude is unavailable. The reduction compares a table of directions with two explicitly computable multiplicative templates. Additive Fourier truncation leaves an absolute constant many possible factor residues at each auxiliary prime. The same argument tolerates a constant fraction of incorrect directions and absolute mean errors of order the auxiliary prime to the power minus three halves.

The constant list permits auxiliary primes of order the original bit length. Actual prime pads then address the hidden mean on integer inputs of the same logarithmic size. The reduction preserves a uniform quarter-exponent supplier bound. A separate exact sampler below prices the remaining mean through a rare factoring branch; that invoice does not currently supply the quarter bound at the informative auxiliary primes.

## The hidden mean and its multiplicative template

Let \(n\) be odd and composite, \(p\) its least prime, \(q=n/p\), and \(L=\operatorname{bitlen}(n)\). For a prime \(\ell\equiv3\bmod4\), \(\ell\nmid n\), let \(\chi\) be the Legendre character, extended by zero, and \([x]\in\{0,\ldots,\ell-1\}\) the ordinary representative. Write \(m=(\ell-1)/2\). The weighted hidden-pad mean on an integer \(M\) is
\[
 A(M,\ell)=\frac{-\chi((1+p)Q)}{W_M(\ell-2)}
       \sum_{\chi(t)=-\chi(M)}[t]\chi(t+Q^{-1}),
 \qquad Q=M/p,\quad
 W_M=\sum_{\chi(t)=-\chi(M)}[t].                         \tag{1}
\]
Here the least prime of \(M\) is assumed to remain \(p\). This is the mean obtained by drawing the public prime-pad coordinate with probabilities proportional to \([t]\), using either of its two prime residue preimages, taking the fixed-deletion bit, and discarding that coordinate. The construction and the stronger scalar accuracy used for exact integer rounding were established in the [first-moment source](https://github.com/sashakolpakov/wimmelbilder/blob/972263ed26d73203c8aa9a745a4ced6683be5e45/research/2026-12-12-183000-265107Z-hourly-807d4cafc48c/the-first-moment-of-a-hidden-prime-padding-residue.md).

For \(\delta\in\{1,-1\}\), define the public integer table
\[
 G_\delta(y)=\sum_{\chi(v)=-\delta}[yv]\chi(1+v),
       \qquad y\in\mathbb F_\ell^\times.                 \tag{2}
\]
If \(M=nr_0\), every prime factor of the known pad \(r_0\) exceeds \(n\), and \(y=r_0^{-1}\bmod\ell\), substitution in (1) gives
\[
 \operatorname{sgn} A(nr_0,\ell)
  =-\chi(1+p)\operatorname{sgn}G_{\chi(p)}(q^{-1}y)       \tag{3}
\]
when \(\ell\nmid p+1\). The orientation is fixed throughout the arm, independently of the outer residue.

The elementary first-moment identity also gives
\[
 G_\delta(y)\equiv-\delta m^2y\pmod\ell,
 \qquad G_\delta(y)+G_\delta(-y)=\ell(\delta-1)/2.         \tag{4}
\]
Thus no template value is zero. The only native zero-direction exception is the whole arm \(\ell\mid p+1\), where \(q\equiv-n\bmod\ell\). We append this public residue to every local list.

## Uniform moments and a bounded Fourier approximation

All norms and expectations here use uniform probability measure on \(\mathbb F_\ell^\times\). Put
\[
 w_\delta(v)=1_{\{\chi(v)=-\delta\}}\chi(1+v),\qquad
 \phi(z)=\ell^{-1/2}\sum_v w_\delta(v)e_\ell(zv).
\]
The additive expansion of the representative function is
\[
 \frac{[x]}\ell=\sum_{k\bmod\ell}c_k e_\ell(kx),\qquad
 c_0=\frac{\ell-1}{2\ell},\quad
 |c_k|=\frac1{\ell|1-e_\ell(-k)|}\le\frac1{4|k|}
                                                               \tag{5}
\]
for centered nonzero frequencies. Hence
\[
 F_\delta(y):=G_\delta(y)/\ell^{3/2}
                         =\sum_k c_k\phi(ky).
\]
The complete hybrid character bound gives \(|\phi(z)|\ll1\) for \(z\ne0\). For nonzero \(j,k\), exact additive orthogonality gives
\[
 \mathbb E_y\phi(ky)\overline{\phi(jy)}
 =\frac1{\ell-1}\sum_v w_\delta(v)w_\delta(kv/j)
       -\frac{(\sum_vw_\delta(v))^2}{\ell(\ell-1)}.        \tag{6}
\]
At \(k=j\), this is \(1/2+O(1/\ell)\). If \(k\ne j\) and \(\chi(k/j)=-1\), the product sum is zero. For a square ratio other than one, expanding the coset indicator produces a quadratic and a cubic character polynomial with distinct relevant roots; their sum is \(O(\sqrt\ell)\). Thus every off-diagonal overlap is \(O(\ell^{-1/2})\). These are elementary cases of the classical Weil bound. [Cochrane–Pinner, equation (1.3)](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf#page=1).

The nonzero additive coefficient energy tends to \(1/12\), since the mean of \(([x]/\ell)^2\) tends to \(1/3\) and \(c_0^2\) tends to \(1/4\). Their absolute sum is \(O(\log(2\ell))\). Also \(\sum w_\delta=(\delta-1)/2\), so the zero-frequency contribution is \(O(\ell^{-1/2})\). Equation (6) therefore proves
\[
              \mathbb E F_\delta^2=\frac1{24}
                          +O\!\left(\frac{\log^2(2\ell)}{\sqrt\ell}\right).
                                                               \tag{7}
\]

There is a uniform fourth-moment bound as well. In a signed dyadic block \(D\le|k|<2D\), the coefficient absolute sum is \(O(1)\) and squared sum is \(O(1/D)\). The block has \(L^\infty\) norm \(O(1)\), squared \(L^2\) norm \(O(D^{-1}+\ell^{-1/2})\), and consequently \(L^4\) norm
\[
                         O(D^{-1/4}+\ell^{-1/8}).
\]
Summing over the dyadic blocks is uniformly bounded. Interpolation with (7), and absorption of finitely many smaller primes using (4), gives effective absolute constants such that
\[
 \|G_\delta\|_4\ll\ell^{3/2},\qquad
 \mu_\delta:=\mathbb E|G_\delta|\gg\ell^{3/2}.             \tag{8}
\]

For each fixed \(\theta>0\) there is a real approximation \(G_{\delta,H}\) satisfying
\[
 \|G_\delta-G_{\delta,H}\|_2\le\theta\mu_\delta/2,
 \qquad
 \max_\psi|\widehat G_{\delta,H}(\psi)|\le C_\theta\ell,  \tag{9}
\]
where the multiplicative Fourier transform is normalized by \(\ell-1\). To prove this, keep only the additive frequencies \(|k|\le H\), with \(H\) a sufficiently large fixed integer. Equations (5)–(6) bound the squared normalized tail by
\[
                  O(H^{-1}+\ell^{-1/2}\log^2(2\ell)).
\]
For a nonprincipal multiplicative character, the transform of each \(\phi(ky)\), \(k\ne0\), is a Gauss factor of unit magnitude times
\[
              \frac{\psi(k)}{\ell-1}\sum_vw_\delta(v)\psi(v).
\]
The sum is half a difference of two Jacobi sums, of magnitude at most \(\sqrt\ell\). Thus each retained multiplicative coefficient is \(O_H(\ell^{-1/2})\) in the normalized template, or \(O_H(\ell)\) in the original table. The principal coefficient is included: its full-table value is exactly \(\ell(\delta-1)/4\), and the truncated value is also \(O_H(\ell)\). Conjugate additive frequencies make the approximation real. For the finitely many smaller primes one can keep the whole table and enlarge the absolute constant. The approximation proves a list bound; its numerical construction is not needed by the decoder.

## Constant lists from bounded direction tables

Let \(V(y)\) be any real table with \(|V(y)|\le1\). Put
\[
                 B_\delta(s)=\mathbb E_y V(y)G_\delta(sy).
\]
By Cauchy–Schwarz, (9) changes every shifted correlation by at most \(\theta\mu_\delta/2\). Parseval for the approximation gives
\[
 \sum_{s\ne0}|\mathbb E_y V(y)G_{\delta,H}(sy)|^2
                       \le(\ell-1)C_\theta^2\ell^2.     \tag{10}
\]
It follows from (8) that only an absolute constant \(A_\theta\) of the shifts satisfy \(|B_\delta(s)|\ge\theta\mu_\delta\), for each fixed \(\theta>0\). Trying both templates doubles this constant. Correlations and thresholds are computed exactly from the public integer tables in polynomial time in the numerical \(\ell\).

For a complete correct direction table, the true correlation has magnitude \(\mu_{\chi(p)}\). A sufficiently small absolute fraction \(\rho\) of arbitrary wrong entries can be tolerated: the loss is at most \(2\rho^{3/4}\|G_\delta\|_4\), by Hölder. The bound (10) still applies to every bounded table, whether or not it was supplied correctly. The exact projective stabilizer of the sign template is therefore bounded by an absolute constant as a special case.

We will actually observe only one member of every antipodal pair. Define the positive, explicitly computable number
\[
 R_\delta=\frac1{\ell-1}
       \sum_{\{y,-y\}}\min\{|G_\delta(y)|,|G_\delta(-y)|\}.
\]
Equation (4) implies
\[
                   R_\delta\ge\mu_\delta/2-\ell/4.       \tag{11}
\]
The true retained correlation is at least \(R_\delta\), regardless of which member of each pair is observed. In particular \(R_\delta\gg\ell^{3/2}\) for all sufficiently large primes; it is strictly positive at the remaining primes by (4). Use the exact threshold \(R_\delta/2\), rather than assuming a particular small-prime ratio to \(\mu_\delta\). The resulting two-template lists still have an absolute constant size, by (9)–(10) and direct absorption of the finite initial range.

The list consists of \(s^{-1}\) for all retained shifts \(s\), together with \(-n\bmod\ell\). It contains the native \(q\bmod\ell\) whenever the retained directions are correct, including an exceptional arm dividing \(p+1\).

## Actual outer prime addresses and the oracle invoice

Use the input-only law that prescribes the first prime \(3\bmod4\) at least \(4\operatorname{bitlen}(M)+3\). For an arm \(\ell\ge16L+100\), put \(h=(\ell-3)/4\). For each unordered pair \(\{y,-y\}\), generate a uniform prime in
\[
 r_0\equiv\pm y^{-1}\pmod\ell,qquad
                 2^{h-1}\le nr_0<2^h.                  \tag{12}
\]
Retain its actual residue, set the corresponding entry of \(V\) to the supplied direction, and set the other entry to zero. The prime exceeds \(n\), preserving the least prime; the input-only rule selects exactly \(\ell\).

The two residue progressions in (12) are counted exactly and sampled with their proper integer masses, followed by deterministic primality rejection. At the prime modulus \(\ell\equiv3\bmod4\), the only possible exceptional real character is odd. Its terms cancel between the two classes. The effective AP prime theorem therefore gives a pair count asymptotic to \(2U/((\ell-1)\log U)\), where \(U=2^{h-1}/n\) and \(\log U\asymp\ell\). Expected proposals are \(O(\log U)\), with polynomial bit cost. The bounded initial range can be handled directly. No balance between the two accepted classes is assumed or needed. [Effective AP theorem, Exercise 55](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) and [AKS](https://annals.math.princeton.edu/2004/160-2/p12).

A direction supplier with success probability at least \(1/2+\varepsilon\) at every nonzero hidden mean can be amplified at each generated input. An alternative sufficient contract is an independent sign-valued supplier with
\[
       |\mathbb E Y-A(M,\ell)|\le(1-\varepsilon)|A(M,\ell)|.
                                                               \tag{13}
\]
On a nonexceptional input its mean has the correct direction and magnitude at least \(c\varepsilon/\ell^3\), because the numerator in (1) is a nonzero integer. Thus \(O(\ell^6\varepsilon^{-2})\) calls, times a logarithmic simultaneous-error allowance, amplify all needed directions. Condition (13) is a fractional improvement over the fair-bit TV error for each input separately. It is not an average over the secretly selected pads.

A coarser absolute numerical guarantee also suffices: at every generated input, an estimate of \(A(M,\ell)\) with error at most
\[
                              c\ell^{-3/2}               \tag{14}
\]
works for a sufficiently small absolute \(c>0\). A wrong estimated sign can then occur only when \(|G_\delta|\le Cc\ell^{3/2}\), since \(W_M(\ell-2)=O(\ell^3)\). The resulting loss in the retained correlation is \(O(c\ell^{3/2})\), below half of \(R_\delta\). Independent approximate bits with a sufficiently smaller mean error than (14) implement the same estimate using \(O(\ell^3)\) samples times the logarithmic failure allowance. This is much coarser than the \(\ell^{-3}\) scale needed to round the integer numerator, and is still an explicit supplier accuracy requirement.

Choose primes \(\ell\equiv3\bmod4\) in a band \([X,2X]\), starting above \(16L+100\). An arm dividing \(n\) gives a factor immediately. Let \(A\) be the maximum computed list size and \(P\) the product of the arms. Double the band until \(P>n^{A+1}\). For a total failure allowance \(\alpha\), allocate \(\alpha/2^{j+1}\) to attempted band \(j\ge0\). The absolute list bound and the fixed-progression prime number theorem guarantee termination with \(X=O(L)\), even on incorrect supplied tables. This stopping rule needs no advance numerical knowledge of the large absolute constants.

Pad the local root products to a common monic degree \(A\), combine coefficients by CRT modulo \(P\), and apply the monic integer small-root theorem. On simultaneous supplier success, \(q<n<P^{1/A}\) is a root modulo every arm. Verify every returned candidate by division into \(n\), and repeat after a failed verification. This covers repeated native prime factors. Removing powers of two, testing primality and recursing gives complete verified factorization. [Cohn–Heninger, Theorem 1.1 with \(\beta=1\)](https://arxiv.org/pdf/1008.1284#page=2).

All actual oracle inputs and public inner prime pads have \(O(L)\) bits. The additional work is polynomial in \(L\) and \(\varepsilon^{-1}\). A uniform \(L_n[1/4,O(1)]\) supplier therefore preserves that bound, also for \(\varepsilon^{-1}=L_n[1/4,O(1)]\). The same reduction applies when \(\ell\) is an external index. No native factor is used in the public address construction or list decoder.

## An exact sampler with a rare factoring branch

There is a useful unconditional cost formula on the algebraic law (1) at any binary supplied prime \(\ell\ge7\), \(\ell\equiv3\bmod4\), \(\ell\nmid n\). The hybrid completion above gives
\[
      |G_\delta(y)|\le\ell^{3/2}(2+\log\ell),\qquad
      |A(n,\ell)|\le C\frac{\log(2\ell)}{\ell^{3/2}}.   \tag{15}
\]
For example \(W_n\ge(\ell^2-1)/8\). The complete Gauss and mixed quadratic bounds give \(|\phi(z)|\le2\) at nonzero \(z\), so (5) provides the explicit rational upper gate
\[
 g=\min\left\{1,\frac{64(1+\operatorname{bitlen}\ell)}
                           {\ell\lfloor\sqrt\ell\rfloor}\right\}.
\]
It is computed using integer arithmetic, with no factor of \(n\).

With probability \(1-g\), return a fair sign. On the independent gate, factor \(n\), find its least prime, evaluate the exact rational (1) by tabulating the \(\ell\) residues, and return a sign of mean \(A(n,\ell)/g\). The result has exactly the required mean and hence exactly the required one-bit law. If verified factorization has expected cost \(\mathcal F(n)\), the expected work is
\[
 \operatorname{poly}(\log n,\log\ell)
   +O\!\left(\mathcal F(n)\frac{\log(2\ell)}{\ell^{3/2}}\right).
                                                               \tag{16}
\]
The \(O(\ell\operatorname{polylog}\ell)\) table cost is paid only on the gate and is absorbed into the polynomial term. This samples the algebraically specified bit without physically generating the potentially enormous prime pad. It gives a factor of roughly \(\sqrt\ell/\log\ell\) over the generic \(\mathcal F(n)/\ell\) fixed-deletion gate. At the factor-informative primes \(\ell=O(L)\), this remains only a polynomial discount on known factoring costs; it does not supply the quarter-exponent oracle used above.

## Finite scope

Independent exact controls are recorded separately with their preregistrations. The first suite checked 4,768 direct template entries at 24 primes through 211, including nonvanishing, antipodal symmetry and projective sign matches. It found only the identity stabilizer for \(\delta=-1\), and \(\{1,-1\}\) for \(\delta=1\), with no matches between the two templates. These are observations on the registered finite set, not a uniqueness theorem. Another 732,648 literal native terms covered 832 outer residues on 38 input/arm pairs, including 18 flat exceptional outer records.

Full-pattern blind tests on 88-bit and 239-bit inputs used respectively 16,612 and 127,962 modeled directions. The former included three deliberately forged exceptional arms, corrected by a continued-fraction calculation; both fixtures recovered verified factors through their observed singleton square-residue lists. A separate antipodal test used 8,306 worst-member directions on the 88-bit fixture and recovered its factors. Its 239-bit counterpart used only eight arms and 1,232 directions, checked local square lists, and did not attempt global recovery. At \(n=35,\ell=83\), an actual paired prime sampler certified 41 outer primes after 220 odd proposals, retaining one actual class per antipodal pair. The native directions in these tests were supplied using known factors.

The antipodal census verifies (11) exactly. At \(\ell=11\) and \(23\), the worst-member fractions for \(\delta=-1\) were \(5/21\) and \(109/443\), both below one quarter. This is why the algorithm uses the exact public threshold \(R_\delta/2\). A distinct fourth-moment audit covered 28 primes through 1019, both templates and four prescribed words: 38,944 integer correlations and 9,680 off-diagonal weight checks. Its exact interpolation and finite fourth-power correlation inequalities all passed. The observed largest lists at threshold \(\mu_\delta/2\) had sizes 42 for a constant word, 12 for native words, and 9 after the registered sign flips; no tested Legendre word reached the threshold.

All three recorded JSON outputs were independently replayed byte-for-byte. The programs grade algebraic laws and particular blind reconstruction paths. They do not implement a native direction supplier on unfactored inputs or benchmark the general small-root algorithm. A separate contemporaneous additive-carrier argument also obtains a constant list for these sign templates; the proof here uses the uniform fourth moment, additive spectral truncation, and the paired prime-address construction.
