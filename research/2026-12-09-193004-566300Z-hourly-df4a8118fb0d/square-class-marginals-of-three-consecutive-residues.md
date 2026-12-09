# Square-class marginals of three consecutive residues

Fix an odd modulus \(n>1\). For three input words \(Y_0,Y_1,Y_2\bmod n\), let \(E\) be the event \(Y_i=x+i\bmod n\) for some \(x\). The output considered here is the triple under this conditioning with each coordinate multiplied by a fresh, independent uniform unit square. This retains the three square classes jointly. It also determines the conditional law of any statistic invariant under these three multiplications.

On an odd modulus with sufficiently large prime factors, an ordinary sampling oracle for **any** jointly square-invariant unit-triple law suffices for this output, even if the three inputs and their CRT components are dependent. Here square-invariance means invariance under an independent unit-square multiplier in each coordinate. The algorithm needs constant expected oracle calls and polynomial expected bit work. For three independent inputs from the raw quadratic-character law the construction extends to every odd modulus. It includes zero components, supplies the scaled probability \(n^2\Pr(E)\) as the mean of a calibrated coin times a known factor, and can return the common start on prescribed factored CRT components. For squarefree \(n\) with supplied \(\omega(n)\), even the histogram of the local sign patterns and the three ordinary Jacobi symbols have an exact sampler using no input oracle. The two-site construction supplies actual addresses for two prescribed unit classes. [Adjacent unit classes](adjacent-unit-classes-on-one-fixed-quadratic-value-law.md)

## Counting three signs at one prime

For an odd prime \(p\), set \(s(t)=(\chi_p(t),\chi_p(t+1),\chi_p(t+2))\), with \(\chi_p(0)=0\). Write \(N_p(s)\) for the number of \(t\bmod p\) with that pattern and \(T_p=\sum_t\chi_p(t(t+1)(t+2))\). For \(s\in\{-1,1\}^3\),
\[
 8N_p(s)=p-\sum_{i<j}s_i s_j+s_0s_1s_2T_p
       -\sum_{j=0}^2\prod_{i=0}^2(1+s_i\chi_p(i-j)).
\]
Indeed the product indicator works off the three excluded sites \(t=-j\). Each single character sums to zero. For distinct shifts the two-character sum is \(-1\), by dividing one linear factor by the other off its root and summing the character over all field elements except one. At each excluded site at most two factors differ from one, so the last sum is between zero and twelve. A pattern having a zero at index \(j\) occurs once if its other signs equal \(\chi_p(i-j)\) and otherwise never occurs. The three excluded sites are distinct even at \(p=3\).

The elliptic curve \(y^2=z^3-z\), with \(z=t+1\), has \(p+1+T_p\) points including infinity. Hasse's bound gives \(|T_p|\le2\sqrt p\). Schoof's algorithm suffices to obtain the trace at a named prime \(p>3\). An elementary alternative with cost \(O(\sqrt p\,\operatorname{poly}(\log p))\) also fits the gates below. Put \(h=(p-1)/2\). By Euler's criterion and summation of powers over the field, \(T_p\bmod p\) is the negative of the coefficient of \(z^{p-1}\) in \(z^h(z^2-1)^h\). The exponents are between \(h\) and \(3h\), so no other multiple of \(p-1\) contributes. This coefficient is zero for odd \(h\) and \((-1)^{h/2}\binom h{h/2}\) otherwise. The factorials modulo \(p\) are units. They are computed by product trees and multipoint evaluation on blocks of \(\lceil\sqrt p\rceil\) consecutive factors. For \(p>16\) the signed residue of \(T_p\) is unique in the Hasse interval. Direct enumeration covers the smaller primes. [Schoof, *Elliptic curves over finite fields and the computation of square roots mod p*](https://cr.yp.to/bib/1985/schoof.pdf) · [Block products over a binary modulus](coarse-conditional-bins-of-a-raw-quadratic-character-law.md#two-independent-samples-of-sparse-prime-marks)

In particular \(|8N_p(s)/p-1|\le 2/\sqrt p+15/p\) for every unit pattern. Over \(p^e\), each start modulo \(p\) has \(p^{e-1}\) lifts. A unit of a specified sign belongs to a single unit-square orbit containing \(\phi(p^e)/2\) elements.

## A product coin with a public normalization

Let \(L=\lceil\log_2(2n)\rceil\), take \(C=64\), and put \(U=2^{2\lceil\log_2(64 C L)\rceil}\). Call the product of the whole prime powers of \(n\) with bases \(p>U\) its rough component. Its complement can be factored by trial division up to \(U=\operatorname{poly}(L)\). Suppose a named rough prime gives an exact rational \(w_p\) with \(|w_p-1|\le C/\sqrt p\) in \(O(\sqrt p\,\operatorname{poly}(L))\) work and polynomial output bit length. The weight may depend on written inputs.

Use dyadic bands \(2^j<p\le2^{j+1}\) from \(2^j=U\) to \(2^j<n\). Put \(d_j=C2^{-\lfloor j/2\rfloor}\), \(E_j=(1+d_j)^L\), and \(W_j=\prod_{p\text{ in band},\,p\mid n}w_p\). Then
\[
       0\le 1-W_j/E_j\le 1-((1-d_j)/(1+d_j))^L\le2Ld_j.
\]
Open the band with probability \(2Ld_j\). On opening, find every prime divisor in the band and report failure with probability \((1-W_j/E_j)/(2Ld_j)\). On closure report success. A complete deterministic search up to \(\min(2^{j+1},n)\) costs \(O(2^{j/2}\operatorname{poly}(L))\) by block products and gcds, and at most \(L\) named weights require evaluation. Each band therefore costs polynomial expected time. The rationals used below, including the products \(E_j\) and their product \(E_*=\prod_j E_j\), have polynomial bit length. Exact rational coins use uniform random integers. [Complete band search](coarse-conditional-bins-of-a-raw-quadratic-character-law.md#two-independent-samples-of-sparse-prime-marks)

Accept on success in every independent band. The resulting probability is \(\prod_{p>U,\,p\mid n}w_p/E_*\). Since \(\sum_j Ld_j\le4CL/\sqrt U\le1/16\), one has \(E_*\le e^{1/16}\), and the failure probability of the entire draw is at most \(1/8\). The envelope is computable even for bands with an unknown number of primes. Repetition estimates the mean of this coin to relative error \(\epsilon\) with failure probability \(\delta\) in \(O(\epsilon^{-2}\log(2/\delta))\) independent trials for \(0<\epsilon,\delta<1\).

## A correlated input on a rough modulus

Suppose every \(p\mid n\) exceeds \(U\) and the given law \(\nu\) has the stated independent-square invariance on unit triples. Within each square-class orbit its conditional law is uniform, regardless of its orbit probabilities. All orbits have size \(\phi(n)^3/8^{\omega(n)}\). For a sampled triple \(\mathbf y\), let \(s_p=(\chi_p(y_i))_{i=0}^2\). The starts in its orbit number \(\prod_{p^e\parallel n}p^{e-1}N_p(s_p)\). Hence
\[
 n^2\Pr_\nu(E\mid\text{orbit of }\mathbf y)
   =\prod_{p\mid n}w_p,\qquad
 w_p=\frac{8N_p(s_p)}{p(1-1/p)^3}.
\]
The local bound above gives \(|w_p-1|\le C/\sqrt p\) on these primes. Apply the product coin to the proposed \(\mathbf y\), returning it on acceptance and drawing a fresh proposal on rejection. The accepted orbit weights are exactly tilted by \(\Pr(E\mid\text{orbit})\). The uniformity within each accepted orbit is precisely the result of independently scrambling the three coordinates of a physically adjacent triple with unit squares. The mean of the acceptance bit times \(E_*\) also gives \(n^2\Pr_\nu(E)\). This procedure needs neither a factor count nor an inventory of orbits. For arbitrary correlated inputs, removing small CRT components would require access to the resulting conditional prior to restore their correlation.

## Independent raw inputs on every odd modulus

Now give each of three independent inputs the CRT-product law whose point mass at \(z\bmod p^e\) is \(p^{-e}(1+\chi_p(z)/2)\). At \(e=1\) this is the raw split-quadratic value law. The displayed formula specifies the higher-digit extension used here. For \(s\in\{-1,0,1\}^3\) put \(A(s)=\prod_i(1+s_i/2)\). Under physical adjacency, the local pattern and the absolute event probability satisfy
\[
 Q_p(s)=\frac{N_p(s)A(s)}{Z_p},\qquad
 Z_p=\sum_s N_p(s)A(s)=p-\frac34+\frac18T_p,\qquad
 n^2\Pr(E)=\prod_{p\mid n} Z_p/p .
\]
Indeed a common start has local weight proportional to \(A(s(t))\), constant on each fiber over \(t\bmod p\). Summing the product over all starts gives the pair-character contributions \(-3/4\) and the cubic term. CRT makes the conditioned components independent. All \(Z_p\) are positive. On the known small component compute its product of \(Z_p/p\) exactly, and on the rough component use the product coin with \(w_p=Z_p/p\). Multiplying its mean by \(E_*\) and the known small product gives the scaled event probability, including when the latter product is small. This numerical relative calibration requires no ordinary raw draws. [Squarefree raw law](two-adjacent-quadratic-values-on-a-three-prime-modulus.md)

For the representative sampler let \(B(s)=A(s)/8\) on unit patterns and zero elsewhere. This is the law of three independent signs with negative probability \(1/4\). For rough primes, on every unit pattern one has
\[
 \frac{Q_p(s)}{B(s)}=\frac{8N_p(s)/p}{Z_p/p}\ge1-\frac{C}{\sqrt p}.
\]
This follows from the explicit bounds on \(N_p\) and \(T_p\). In band \(j\) give each prime independently a flag of probability \(d_j\). On flagging \(p\), draw its pattern with law \((Q_p-(1-d_j)B)/d_j\), an exact nonnegative rational table of total one on at most 27 entries. On an unflagged prime use \(B\). Their mixture is \(Q_p\), including the mass at each exceptional root.

To obtain the flags without a factor list, open the band with probability \(L d_j\). Given the listed primes on an opening, put \(q_j=1-(1-d_j)^{\#\text{primes in band dividing }n}\) and flag a nonempty subset with probability \(q_j/(Ld_j)\). If selected, choose the first flagged prime with weights \(d_j(1-d_j)^{i-1}/q_j\) in the ordered list, then mark later primes independently. This gives the independent product law without retrying a rare subset. The search and tables obey the same polynomial expected cost as the product coin. At every small prime sample the original \(Q_p\) directly.

On a small or flagged prime power, sample a start with the selected pattern. For a zero pattern the residue is the specified \(-i\bmod p\). At small primes one can list matching residues. At large primes a selected unit pattern has \(N_p(s)/p\ge1/16\), so uniform rejection costs at most 16 trials in expectation. In each case draw the higher digits of the start uniformly and multiply its three shifted values by independent uniform unit squares. This returns a common start on each such named component jointly with its three physical representatives. The flags are auxiliary variables and can be correlated with the returned patterns. At \(p=3\) every start has one zero coordinate modulo 3, as the direct table requires.

On the remaining whole-power product \(M\), all signs use \(B\). From an ordinary raw-law sampling oracle on the **original** \(n\), take three independent draws, reduce them modulo \(M\), and retain the triple when all are units there. Their conditional CRT law is the required independent product of uniform units of the three selected sign classes with signs distributed as \(B\). The retry probability is at most \(3\sum_{p\mid M}1/p\le3L/U\). No draw is needed for \(M=1\). Combine the coordinates by CRT. Thus the full representative law on every odd \(n\) costs polynomial expected bit work plus a constant expected number of ordinary raw draws. With a supplied list of whole prime powers and prescribed starting residues there, one can instead fix these starts, scramble their three sites directly, and apply the same algorithm to the complementary component by reducing the original input draws. CRT independence justifies this additional conditioning for raw inputs.

For the unprescribed raw law one can also require three consecutive ordinary representatives of the original sites, without a modular wrap. Discard a draw whenever either the second or the third masked word is zero modulo the entire modulus. Multiplication by units preserves exact zero, so these are precisely the starts at \(-1,-2\). At any one base \(p\) the conditional probability of a reduction outside those two residues is at least \((p-2)/(27p)\), since all local point weights lie between \(1/8\) and \(27/8\). This gives acceptance at least \(1/81\).

If only the histogram of local sign patterns is wanted and \(r=\omega(n)\) is supplied, fill the remaining \(r-\#\{\text{small or flagged bases}\}\) slots with independent \(B\)-patterns, using no raw-law oracle. On squarefree \(n\) the histogram gives the three Jacobi symbols of the actual adjacent sites by multiplying the corresponding signs, including zero. For an actual named start the absolute conditional point density is \(n\Pr(x\mid E)=\prod_{p\mid n}A(s_p(x))/\prod_{p\mid n}(Z_p/p)\). The denominator has the calibrated coin above. At every sufficiently large prime, both all-positive and all-negative patterns occur by the count estimate; their numerator weights differ by a factor of 27. On a squarefree modulus made up of at least two such primes, impose the all-negative pattern at two of them and the all-positive pattern everywhere else. CRT gives a unit triple with the same three positive Jacobi symbols as an all-positive choice and a point density smaller by a factor of 729. A supplied relative evaluator of the three original point weights can be combined with the denominator estimate by multiplication and division. The near-one product bound for the averaged counts does not extend to those pointwise weights. The construction returns common starting digits on the explicitly sampled or prescribed components and the joint square-class observation on the entire modulus.

## Two readings of the actual start law

Let \(\mu\) be the mass function of one raw input and \(D(x)=n\Pr(\text{start}=x\mid E)\). For consecutive starts,
\[
                \frac{D(x+1)}{D(x)}=\frac{\mu(x+3)}{\mu(x)} .
\]
Both internal site weights \(\mu(x+1),\mu(x+2)\) are positive and cancel, including at nonunit sites. The same identity holds for the nonwrapping start law when both starts are in its support.

Given arbitrary units \(a,b\bmod n\), put \(S=\gcd(n,15^L)\) and \(M=n/S\). The prime powers in \(S\) are known. On \(M\), use the uniform two-site conic construction to draw \(z,z+1\) in the respective unit square classes of \(a/3,b/3\), where division is modulo \(M\). Set \(x=3z\bmod M\) and \(x=1\bmod S\). On \(M\), \(x,x+3\) have the desired classes. At \(3,5\), when present, the two endpoint residues \(1,4\) are both squares. [Two-site construction and exact odds correction](adjacent-unit-classes-on-one-fixed-quadratic-value-law.md)

One can require \(0\le x\le n-4\) in canonical representatives, making the two starts and both physical triples nonwrapping. The value \(n-3\) is already excluded because \(x+3\) is a unit. If \(M\le1001\), trial division of \(M\) and the known factors of \(S\) give the desired comparison and sign counts directly. If \(M>1001=7\cdot11\cdot13\), it has a prime \(p\ge17\) or a repeated prime power. The first gives at least \((p-5)/4\ge3\) distinct admissible starts modulo \(p\) by the conic count. A repeated prime \(p\ge7\) gives at least \(p\) distinct lifts of an admissible start. Thus the uniform construction has at least three possible global starts. Rejecting the two remaining boundary addresses \(n-2,n-1\) costs at most three expected attempts.

For a unit \(y\), let \(w(y)\) count its negative local signs and \(w_S(y)\) count only those at bases of \(S\). The known multiplier \(c=3^{w_S(a)-w_S(b)}\) lies in \([1/9,9]\). Now
\[
               c\,\frac{D(x+1)}{D(x)}
                 =\frac{\mu(b)}{\mu(a)}
                 =3^{\,w(a)-w(b)} .
\]
An exact conditional sample of the actual start on the ordinary two-position interval \(\{x,x+1\}\) therefore implements the raw comparison of \(a,b\). Retain the upper answer with probability \(\min(1,c)\), the lower with probability \(\min(1,1/c)\), and repeat on rejection. Acceptance is at least \(1/9\). Comparing a unit to 1 decides its quadratic residuosity with constant error using a fixed number of comparisons. Separately, suppose a callable evaluator gives each of the two written point densities within a fixed multiplicative factor \(\gamma<3^{1/4}\). Their corrected ratio is within \(\gamma^2<\sqrt3\) of the displayed power of three, so rounding its base-three logarithm recovers the entire integer \(w(a)-w(b)\). Rational outputs can be compared to the half-integer power thresholds by squaring. Taking \(b=1\) reads \(w(a)\) with two such estimates, on the event that both estimates meet their accuracy guarantee.
