# The first informative coarse character at the half-input shift

The objective is still a complete expected \(L_N[1/4,O(1)]\) factoring
algorithm. This note tests whether the newly acquired coarse samplers
provide the informative part of the half-input angular law. They do not
yet provide it. It identifies an explicit constant-size acquisition
problem, not a lower bound on other algorithms.

Use the prime-row notation from
[the exact coarse sampler](exact-coarse-angular-readings-at-the-half-input-shift.md).
Let \(N=pq\), with odd primes \(p\le q\), and
\(d=(N-1)/2\). On the dominant residue of the prime row, the angular
label satisfies \(2k+1=pj\), for signed odd j. Its conditional law is
\[
 w_p(j)=\frac{4\cos^2(\pi/(2p))}{\pi^2(j-1/p)^2}.
\]
This branch has mass \(\alpha=1-1/p\); the complementary branch has
mass \(1/p\). The reference law is
\(w_0(j)=4/(\pi^2j^2)\), also of total mass one.

## All odd characters vanish; no even character vanishes

Let \(\chi\) be a Dirichlet character modulo a public integer m,
extended by zero at nonunits. Assume \((m,N)=1\). Put
\[
 \lambda_\chi=\sum_{j\text{ odd}}w_0(j)\chi(j).
\]
If \(\chi(-1)=-1\), pairing j with -j gives
\(\lambda_\chi=0\). If \(\chi(-1)=1\), the two terms j=1,-1
already have total mass \(8/\pi^2\), and both have character value one.
All remaining character values have modulus at most one. Consequently
\[
 \Re\lambda_\chi\ge\frac{16}{\pi^2}-1>0.62.
 \tag{1}
\]
In particular no even character is lost by the odd-alias kernel. More
explicitly, absolute convergence of the defining series gives
\[
 \lambda_\chi=\frac8{\pi^2}
                  \bigl(1-\chi(2)/4\bigr)L(2,\chi)
 \qquad(\chi(-1)=1).
\]
This identity is descriptive; evaluating the public constant does not
give the unknown factor character.

Multiplication by p changes the reference moment to
\(\chi(p)\lambda_\chi\). The pointwise ratio estimate in the exact
coarse-sampler proof is
\[
 1-4/p\le\alpha w_p(j)/w_0(j)\le1+1/(p-1).
\]
Thus the L1 difference between the dominant-branch measure and the
reference is at most \(4/p\). Adding the minor branch proves, for the
complete prime-row law D and \(p\ge3\),
\[
 \left|\mathbb E_D\chi(2k+1)-\chi(p)\lambda_\chi\right|\le5/p.
 \tag{2}
\]
For an odd character the only possible signal in this mean is therefore
an \(O(1/p)\) correction. For a nontrivial even character the reference
already has a constant signal depending on \(\chi(p)\). The principal
character is even but, since \((p,m)=1\), has no unknown sign.

## Modulus five gives an explicit test

Let \(\chi_5(a)\) be 0 on multiples of five, +1 at residues 1,4,
and -1 at residues 2,3. It is even. The reference residue probabilities
for j, grouped into the three classes \(\{0\},\{\pm1\},\{\pm2\}\), are
\[
 R_0(0)=1/25,\quad
 R_0(\{\pm1\})=\frac{4(3+\sqrt5)}{25},\quad
 R_0(\{\pm2\})=\frac{4(3-\sqrt5)}{25}.
 \tag{3}
\]
To obtain them, each residue a modulo five selects one odd residue b
modulo ten. The sum of \(w_0(10t+b)\) over integer t is
\(1/(25\sin^2(\pi b/10))\), by the same squared-sinc summation used
for the lift. The elementary values of \(\sin(\pi/10)\) and
\(\sin(3\pi/10)\) give (3). Therefore
\[
 \lambda_{\chi_5}=\frac{8\sqrt5}{25}
                  =\frac8{5\sqrt5}>0.715.
 \tag{4}
\]
If \(p\equiv\pm1\pmod5\), multiplication by p leaves (3) unchanged.
If \(p\equiv\pm2\pmod5\), it interchanges the two nonzero classes.
These two reference distributions have total variation distance
\(8\sqrt5/25\). Computing the reference probabilities does not decide
which ordering belongs to the input.

At coherent-bank length \(B\ge16H\), the nondivisor mass is at most
\(S_0=\zeta(2)/384\). Hence its normalized full angular mean differs
from the prime-row mean by at most \(2S_0/(1+S_0)<0.009\).
Together with (2), this gives a uniform constant gap between the two
possible signs once the finitely many small primes have been tested.
Alternatively the paid background subtraction in
[the correlation reduction](background-subtraction-for-folded-angular-bits.md)
removes that contribution. Acquiring this mean to constant accuracy is
still missing. One modulus alone is not asserted to factor N; the
informative family of coarse readings is the target of the existing
CRT reductions.

## Why a rare correction of the same reference is insufficient

Consider specifically a sampler which outputs the fixed reference (3)
unless a divisor probe succeeds, and on success uses an arbitrary
correction distribution. If the probe succeeds with probability beta,
its output law is \((1-\beta)R_0+\beta S\), within total variation beta
of \(R_0\). When \(p\equiv\pm2\pmod5\), the required prime-row law is
within \(5/(2p)\) of the swapped reference by the L1 estimate above.
The triangle inequality therefore requires
\[
 \beta\ge\frac{8\sqrt5}{25}-\frac5{2p}.
 \tag{5}
\]
When the shell containing p has size \(\Theta(p)\), the existing
constant-number-per-shell probes have hit probability \(O(1/p)\), so
they cannot supply this extension through the same no-hit reference.
A short truncated final shell can have a much larger hit probability;
no uniform \(O(1/p)\) claim is made for such shells. This does not exclude a
new public-input computation selecting the correct reference, a different
proposal, or direct arithmetic evaluation of the required mean.

Likewise two individually exact odd-character samplers do not imply an
exact joint sampler. Their product is an even character; (1)--(2) show
that its reference moment can depend on p by a constant. Sharing random
seeds merely chooses a coupling and supplies no proof that it is the
joint angular coupling. Any proposed combined reader must establish that
joint law or price its bias.

Status: the informative even-character acquisition remains open. The
next useful construction must produce the sign in (2), or equivalent
residue information, from N with its full expected cost charged.

## A two-correlation benchmark for acquisition

For the coherent bank of length B, let \(C_B(\tau)\) be its normalized
angular autocorrelation, as in the correlation reduction. Its Fourier
expression is \(\mathbb E e(k\tau)\). The elementary quadratic Gauss
identity at modulus five gives the exact expression
\[
 \mathbb E\chi_5(2k+1)=\frac2{\sqrt5}\left(
   \Re[e(1/5)C_B(2/5)]-\Re[e(2/5)C_B(4/5)]\right).
 \tag{6}
\]
Indeed \(\sum_{v=1}^4\chi_5(v)e(yv/5)=\sqrt5\chi_5(y)\);
pair v with 5-v and substitute \(y=2k+1\). Thus a proposed acquisition
method can first be tested at just two fixed rational shifts, rather
than at a growing grid. The correlations still sum over all spatial
rows. Equation (6) supplies no shortcut for that sum.

One possible shortcut considered was to express the arithmetic sum
through coefficients of modular forms. The checked coefficient algorithm
does not remove the cost: Theorem 1.1 explicitly requires the coefficient
index in factored form, and Remark 1.4 explains how removing that
requirement would give semiprime factoring through Eisenstein
coefficients. [Bruin, Computing coefficients of modular forms, pp. 20--21](https://www.numdam.org/item/10.5802/pmb.a-133.pdf#page=2)
No coefficient-evaluation theorem without that input has been established
or imported here. This is a failed applicability test for that specific
shortcut, not a proof that direct arithmetic correlation methods cannot
meet the target.

## Exact prime-row character, with a uniform gap

The direct cyclic-correlation calculation in
[the nondivisor estimator](direct-nondivisor-angular-correlation-estimator.md)
also sharpens (2) for this character. Suppose p>5, so p is at least
seven. At both shifts \(2/5,4/5\), the two cell increments m,m+1
are nonzero modulo p. Removing the two forbidden cells therefore
multiplies the full-cell correlation by exactly \((p-2)/(p-1)\).
Put \(u=\pi/(5p)\) and
\[
 \Delta_p=\frac{3\cos(2u)-2\cos(3u)-\cos(4u)+4\cos u}{5}.
\]
Substitution into (6), distinguishing the two unit sign classes
modulo five, gives the exact identity
\[
 \mathbb E_D\chi_5(2k+1)=\kappa_p\chi_5(p),\qquad
 \kappa_p=\frac2{\sqrt5}\frac{p-2}{p-1}\Delta_p.
 \tag{7}
\]
There is no residual term with unknown sign in (7).

For completeness, when p is 1 modulo five the phase-adjusted cell
values at the two shifts are respectively
\((3\cos(2u)-2\cos(3u))/5\) and
\((\cos(4u)-4\cos u)/5\). Negating p modulo five leaves both values
unchanged, and multiplying its residue by two interchanges them.
This proves the stated character factor. To bound the amplitude, set
\(c=\cos u\). Elementary cosine identities give
\[
 5\Delta_p-4=2(1-c)(4c^3+8c^2+c-4)\ge0.
\]
Indeed \(c\ge3/4\), and the cubic is positive there and increasing.
Consequently
\[
 \kappa_p\ge\frac8{5\sqrt5}\frac{p-2}{p-1}
            \ge\frac4{3\sqrt5}>0.596.
\]
For \(B\ge16H\) at the semiprime height, the full normalized angular
mean therefore has the same sign as \(\chi_5(p)\) and magnitude at least
\[
 \frac{4/(3\sqrt5)-S_0}{1+S_0}>0.58,
 \qquad S_0=\zeta(2)/384.
\]
Trial division handles p=3 or 5. Thus constant-error acquisition of
the two correlations would decide this factor class on every remaining
semiprime, not only asymptotically large p. This improves the precision
requirement of the benchmark; it still supplies no such acquisition.

Finally, varying the coherent length B alone leaves every divisor-row
contribution unchanged, since \(D_B(Na/h)=1\) whenever h divides N.
For fixed H,d,tau, any linear combination of raw correlations whose
coefficients sum to zero therefore cancels the entire divisor part.
The acquired nondivisor differences cannot initialize a telescoping
scheme for the unknown constant. A continuation argument must separately
pay for an initial full correlation or another informative statistic.

## Relation to a fixed-base residuosity decision

On distinct-prime semiprimes \(N=pq\) coprime to ten, quadratic
reciprocity gives \((5/p)=\chi_5(p)\) and similarly for q. If the
public Jacobi symbol \((5/N)\) is +1, these two signs agree. By CRT,
\[
 5\text{ is a square modulo }N
 \quad\Longleftrightarrow\quad\chi_5(p)=+1.
\]
Thus the sign of the mean in (7), and of the full mean under the stated
large-B bound, decides this fixed-base quadratic-residuosity question.
When \((5/N)=-1\), five is already known to be a nonsquare modulo N;
the angular sign additionally identifies which local sign belongs to
the smaller prime.

This is an interpretation of the missing observable, not a proof that
this fixed-base problem is equivalent to general factoring or to the
general quadratic-residuosity problem. A possible higher-reciprocity
shortcut was checked against Hittmeir's introduction and residue-symbol
reductions: the paper explicitly supplies no efficient evaluator for
the required higher rational residue symbols. Its reductions therefore
do not acquire this observable. [Hittmeir, Computational aspects of rational residuosity, §§1 and 6](https://arxiv.org/html/1604.07791v3)
No target-cost acquisition was obtained from this attempted import.

## Character selection does not require ordering the factors

There is a more appropriate test for a proposed character-selected prime
row than demanding information about the smaller prime. Let N=pq with
distinct primes, and let chi, psi be quadratic Dirichlet characters whose
conductors are coprime to N. Suppose chi(N)=-1. Exactly one factor r has
chi(r)=+1, so this defines a consistent factor label without comparing
p and q. Put S_eta=eta(p)+eta(q). The exact indicator identity gives

    psi(r) = (S_psi + S_(chi psi))/2.

If psi(N)=+1, then S_(chi psi)=0 and psi(r)=S_psi/2.
If psi(N)=-1, then S_psi=0 and psi(r)=S_(chi psi)/2.
In either case the surviving character eta has eta(N)=+1. For psi=1
or psi=chi this only returns the already fixed value +1. Other choices
can supply new information if their surviving moment is actually acquired.
The character product need not be primitive; only multiplicativity and
the nonzero values at p,q enter the proof.

These are identities of factor values, not assertions about a sampled
Fourier distribution. A proposed sampler must still establish the actual
joint or conditional law and account for its noise multiplier and cost.
In particular, a separately available chi reading and psi reading do not
establish the conditional reading at the same selected row. Conversely,
an acquired informative selected-row reading should not be dismissed
merely because it does not identify the smaller prime. No such new
moment acquisition is established here.

## A uniform residue-law gap and a modulus-sixteen test

Let R_a be the law of a*j modulo a public m, where a is a unit modulo
m and j has the reference law w_0 above. If a is not congruent to
either b or -b modulo m, then

    TV(R_a,R_b) >= 16/pi^2-1 > 0.62.

Indeed the event {a,-a} has R_a mass at least 8/pi^2 from j=+-1.
Under R_b those two j values are outside that event, so its mass is at
most 1-8/pi^2. Conversely R_a=R_(-a) by sign symmetry. Thus the
stabilizer of the entire reference residue law among unit multipliers
is exactly {1,-1}. This holds for composite and even moduli as well;
when there are no two distinct sign classes the separation statement
is vacuous. For actual prime-row laws the same argument and (2)'s
underlying L1 bound give the lower bound
16/pi^2-1-5/(2p)-5/(2q) for two differing classes attached to primes
p,q. This compares probability laws, not computational inputs.

A concrete next test for character-selected sampling is m=16.
Let chi_2(a)=(2/a), the even quadratic character modulo eight on odd
integers. If chi_2(N)=-1, the unique selected prime r with chi_2(r)=+1
has one of the two folded classes

    r mod 16 in {1,15}  or  {7,9}.

The selection predicate alone fixes neither class. Their reference
residue laws differ by the constant gap just proved. An exact sampler
of the selected folded residue modulo sixteen would therefore acquire
a new bit, provided its actual marginal and full acquisition cost were
proved. By contrast modulo eight the predicate already fixes the only
allowed folded class {1,7}; reproducing that reference law supplies
no additional factor information.

This identifies a specific test for the proposed sampler. It neither
provides the sampler nor bounds what other algorithms can compute
from the full integer N.

For precision, the modulus-sixteen bit is an order-four character
reading. The unit group modulo sixteen is generated by -1 and 3;
define xi(-1)=1 and xi(3)=i. Then xi^2=chi_2. On the selected
factor r, xi(r) is +1 for {1,15} and -1 for {7,9}. Every quadratic
character modulo sixteen is trivial on 9=3^2 and therefore factors
through modulo eight. Thus none of those quadratic characters
distinguishes this pair of folded classes. This statement is about
characters of this modulus, not all quadratic symbols of arbitrary
public numerators.

The full two-prime window also retains the same bit without a row
selection. Put z=xi(N), so z is i or -i when chi_2(N)=-1, and put
epsilon=xi(r) in {+1,-1}. The other factor has character z*epsilon,
and hence

    xi(p)+xi(q) = epsilon*(1+z).

Its reference angular moment is therefore
lambda_xi*epsilon*(1+z)/2. Its modulus is at least
(16/pi^2-1)/sqrt(2), by (1). This is a nonzero constant signal in
the reference law. The finite-prime corrections and background must
still be charged as in (2); the identity supplies no evaluator.

The exact two-prime modulo-four sampler in
`two-prime-angular-readings-modulo-four.md` was read in full for this
comparison. Its common hit probability controls each retained prime's
correction, and its no-hit branch uses only the supplied unordered
multiset of sign classes. That construction does not provide the
unknown modulus-sixteen multiset. Its separately prepared joint
quadratic readings have known local signs; they do not establish this
order-four reading. This is a scoped algebraic review, not a claim of
independent implementation validation.

## Testing a direct divisor-coefficient acquisition

For the same order-four character, define a_xi(n)=sum_{d|n} xi(d).
On the distinct-prime inputs above, multiplicativity gives exactly

    a_xi(N)=(1+xi(p))(1+xi(q))=(1+z)(1+epsilon).

Thus this coefficient is either zero or 2(1+z). The two values are
2*sqrt(2) apart; an absolute complex error strictly below sqrt(2)
would suffice to distinguish them. Merely naming the twisted divisor
coefficient, its Dirichlet series, or its multiplicativity does not
evaluate it at the unfactored index N.

A separate literature check found the stated deterministic bound
2^{O(n/sqrt(log n))} for n-bit inputs in
[Shunia, abstract, Hexagon 2610.00711v1](https://hexagonmath.org/2610.00711v1).
Only the abstract and stated input-size bound were checked, not the
underlying tensor-contraction theorem or the proof. Even if that bound
is supplied in full, it does not reach this project's target:

    (n/sqrt(log n)) / (n^(1/4)*(log n)^(3/4))
        = n^(3/4)/(log n)^(5/4) -> infinity.

An upper bound of that size neither proves a lower bound nor excludes
a faster specialized coefficient algorithm. No such algorithm was
obtained in this check.
