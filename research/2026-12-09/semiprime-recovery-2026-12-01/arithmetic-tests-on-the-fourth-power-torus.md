# Arithmetic tests on the fourth-power torus

The target is still complete classical expected `L_N[1/4,O(1)]`
factoring. This note tests arithmetic access to the group in
[the selected-prime bit construction](the-selected-prime-bit-modulo-sixteen.md),
beyond its abstract involution oracle. It gives a charged smooth-order
algorithm and a separate approximation theorem for fresh, low-degree
coordinate-Jacobi readings. Neither establishes the target on every
input, and neither is a lower bound for arbitrary arithmetic on the
sampled coordinates.

Let `N=rs` with distinct odd primes, `(2/r)=+1`, `(2/s)=-1`. In
`A=(Z/NZ)[i]`, let `T` be the norm-one group and `C=T^4`. Put

    m_ell = (ell-(-1/ell))/4,  ell in {r,s}.

Then `C_ell` is cyclic of order `m_ell`; `m_r` is even and `m_s` is
odd. The sampler of the linked construction gives an exact uniform
element of `C` in expected polynomial bit work.

## An actual powering algorithm and its exact success probability

For an odd positive integer E supplied in binary, sample `c` uniformly
from C, compute `v=c^E=a+bi`, and return `gcd(a-1,N)` when proper.
Over either prime field, a norm-one point with a=1 has b=0. Thus this
gcd is proper exactly when v is the identity at one prime and not at
the other. The two local identity probabilities are

    rho_ell = gcd(E,m_ell)/m_ell.

Independence under CRT proves the exact factor probability

    rho_r + rho_s - 2 rho_r rho_s.                         (1)

One invocation costs `poly(log N,log E)` bit operations. In particular,
choose an integer B>=3 and the public odd exponent

    E_B = product_{odd primes l<=B} l^{floor(log_l N)}.

Its bit length is `O(B log N)` by the elementary bound on the number
of factors, and sieving and powering cost `B poly(log N)` bit work
when B<=N. If m_s is B-smooth, then `rho_s=1`. Since E_B is odd and
m_r is even, `rho_r<=1/2`; (1) gives success at least 1/2. Repetition
therefore finds a verified factor in expected `B poly(log N)` work
on that explicitly stated class.

This is the fixed norm-one-group form of the p-1/p+1 smooth-order
method. Taking `B=L_N[1/4,O(1)]` does not prove the needed smoothness
for every input. Changing the random element leaves the two group
orders fixed. The smooth-order limitation is also described in
[Rivest and Silverman, section 8](https://people.csail.mit.edu/rivest/pubs/RS01.pdf#page=13).
No all-input guarantee is obtained here.

Every nonidentity element of 2-power order in C has s-component 1,
because C_s has odd order. Its real coordinate therefore supplies
the proper gcd in (1). Finding such a low-order element through
coordinates or low-degree torsion equations would be an actual
factoring step; the uniform sampler alone does not find it at a
proved target rate.

## The elementary quadratic character is already exhausted

For a norm-one element u=a+bi over F_ell with a!=-1, u is a square
in T_ell precisely when `2(a+1)` is a square in F_ell. Indeed, if
`u=(x+yi)^2` with x^2+y^2=1, then `a+1=2x^2`; conversely a square
root x of `(a+1)/2`, together with `y=b/(2x)`, constructs the root.
The exceptional element u=-1 is also a square because `i^2=-1` and
i has norm one. For the Hilbert-90 parametrization `u=z/conj(z)`,
this torus character equals the quadratic character of `Norm(z)`.
At a split prime this follows from the ratio of the two nonzero
components. At an inert prime it follows by exponentiating in the
cyclic multiplicative group of F_(ell^2).

Hence the public Jacobi symbol of `Norm(z)` supplies the product of
the two local characters. On C both local square characters are +1.
The exceptions `a+1=0` expose a factor: they can occur at r but not
at s, since -1 is not in the odd-order group C_s. This character
formula does not compute the sign of inversion on C.

The ambient linear determinant does not give the required restriction
either. Conjugation on A acts as `(a,b)->(a,-b)`, with determinant
-1. As a permutation of the N^2 coordinate pairs its sign is
`(-1)^{N(N-1)/2}=(-1/N)`, a public value. On T itself, inversion
has four fixed points and `|T|=16m_r m_s` points, so its sign is
`(-1)^((|T|-4)/2)=+1`. On T^2 it still has four fixed points and
`|T^2|=4m_r m_s`, again giving sign +1. The nonconstant sign first
appears on the fourth-power image C. Applying a determinant or
permutation-sign identity to either of these larger domains therefore
computes a different, constant or public sign; no formula evaluating
the restriction to C has been obtained in this calculation.

## A fresh coordinate-Jacobi reading has a public reference law

Here is a more general test of this proposal. Before drawing the
fresh sample c, supply a polynomial `f(X,Y)` over Z/NZ of total
degree at most d>=1. The output under consideration is only

    J = Jacobi(f(Re(c),Im(c)),N) in {-1,0,+1}.                (2)

There is a deterministic algorithm, polynomial in d and log N and
the written coefficient size, which either finds a proper factor
or supplies a public reference law for (2). The reference is a
constant in {-1,0,+1} or a fair sign. Put D=8d and, for ell=r,s,

    z_ell = min(1,(D+1)/(ell-1)),
    b_ell = min(1,((D-1)sqrt(ell)+3)/(ell-1)).

If no factor is returned, the total variation distance between (2)
and its reference is at most

    z_r + z_s + b_r b_s/2.                                 (3)

The unknown primes occur only in this proved error bound, not in
the reference algorithm. On balanced inputs (3) is
`O((d+d^2)/sqrt(N))`. Thus target-size degree and target-size many
fresh calls have negligible aggregate error. This statement concerns
these specified outputs, not transcripts that also expose coordinates
or reuse one sample for additional arithmetic.

### Rational parameter and the numerator polynomial

The projective parameter t gives

    u(t)=(1-t^2+2it)/(1+t^2),       u(infinity)=-1.

Over F_ell it bijects
`{t in F_ell : 1+t^2!=0} union {infinity}` with T_ell, a set of
size `ell-(-1/ell)`. A uniform u maps by fourth power to uniform C_ell.
Write L=1+t^2. Then the coordinates of c=u(t)^4 have denominator L^4
and numerators

    P=1-28t^2+70t^4-28t^6+t^8,
    Q=8t-56t^3+56t^5-8t^7.

Construct in Z/NZ[t]

    F(t)=L^(4d) f(P/L^4,Q/L^4),       deg F<=D.             (4)

The denominator is an even power. Away from its excluded roots,
the local quadratic character in (2) is therefore the character of
F(t). At infinity, c=1 and the value is f(1,0), also the coefficient
of t^D in the homogenized expression (4).

### Public square classification, with factor exits

If F is the zero polynomial modulo N, (2) is identically zero.
Otherwise take its leading nonzero coefficient a. If gcd(a,N) is
proper, return that factor. Otherwise normalize F to a monic
polynomial F_0=a^(-1)F.

An odd degree makes F_0 a nonsquare over both prime fields. In even
degree 2m, compute the unique monic polynomial G of degree m for
which the coefficients of degrees 2m through m in F_0-G^2 vanish.
The coefficients are obtained successively by division by 2; no
polynomial factorization or prime modulus is needed. Let R=F_0-G^2.
If R=0 modulo N, F=aG^2 at both primes. If R!=0, take any nonzero
coefficient b of R. A proper gcd(b,N) returns a factor. Otherwise b
is nonzero at both primes, so the unique monic square-root candidate
fails at both. F is a scalar times a square over neither algebraic
closure. This classification is valid also when the coefficients
depend on the public input N.

In the scalar-square case the reference is `Jacobi(a,N)`. Outside
the roots of G, its local character is `(a/ell)`; the infinity value
is either zero or has that same character. There are at most D+1
zero-producing projective parameters at each prime, giving total
variation at most z_r+z_s.

In the nonsquare case the reference is a fair sign. The multiplicative
Weil bound gives

    |sum_{t in F_ell} (F(t)/ell)| <= (D-1)sqrt(ell).

Removing at most two excluded parameters and adding infinity changes
the sum by at most three. Thus the local character mean has modulus
at most b_ell. The local zero probability is at most z_ell. CRT
independence gives `|E J|<=b_r b_s` and
`Pr(J=0)<=z_r+z_s`. For a {-1,0,+1}-valued variable of mean mu and
zero probability z, its distance from a fair sign is
`(z+max(z,|mu|))/2<=z+|mu|/2`. This proves (3).
The form of the Weil bound with the scalar-square exclusion is
stated in [Babai et al., Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14).

The coefficient operations in (4) and the square test cost polynomial
work in d and log N using dense representations. Fresh independent
queries with adaptive f chosen from the previous reported outputs
can be coupled to their references with the sum of their conditional
bounds (3), up to any fixed call cap. A deterministic coefficient
gcd that returns a factor is retained as a genuine success in both
experiments. This is an approximation theorem for a specific
arithmetic reading, not a prohibition on other coordinate operations,
high-degree compact expressions, correlated samples or factoring
from the public N.

## An unconditional family missed by the smooth-exponent receiver

The preceding smooth-order requirement cannot be promoted to an
all-input guarantee for this particular receiver. Let l tend to
infinity through odd primes. Linnik's theorem supplies absolute
constants C_0,L>0 for which every primitive residue class modulo M
contains a prime at most C_0 M^L. Only this qualitative polynomial
bound is used; no current record for L is needed.
[Xylouris, introduction](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

Choose primes in the following two classes modulo 16l:

    r = 1 modulo 16l,
    s = 3 modulo 16,    s = -1 modulo l.

The second class exists by CRT. Both classes are coprime to 16l,
so choose their least primes and apply Linnik. They are distinct
because their residues modulo sixteen differ. They satisfy

    (2/r)=+1,  (2/s)=-1,
    l | (r-1)/4=m_r,     l | (s+1)/4=m_s,
    N=rs <= C_1 l^(2L),

for an absolute C_1. Also r>=16l+1 and s>=l-1, so N tends to infinity
and the construction gives infinitely many inputs. They need not be
balanced.

Fix any constant c>0 and allow any smoothness cutoff

    B <= exp(c (log N)^(1/4) (log log N)^(3/4)).

The upper bound on N shows B<l for all sufficiently large members
of the family. Thus the prime l is absent from E_B. In the exact
success formula (1), both local probabilities satisfy

    rho_r<=1/l,   rho_s<=1/l.

One fresh invocation therefore succeeds with probability at most

    2/l <= C_2 N^(-1/(2L)).                                (5)

The same bound holds conditional on earlier results if the cutoff B
is chosen within the displayed range from the previous transcript,
before drawing the current independent uniform c. For any integrable number R of calls
started according to the past, summing conditional success probabilities bounds the chance
of a factor from these gcd tests by `2 E[R]/l`. Thus a target-size
expected number of calls has success tending to zero on this family,
and constant success requires a numerical power of N in the expected
call count.

This is an all-input counterexample to the success claim for the
specified smooth-exponent receiver. It does not bound other
algorithms on these same integers, arbitrary exponents, batch tests
mixing samples, or other uses of coordinates. In particular, this
family is used to reject one proposed completion of the torus
argument, not to assert a lower bound for the factoring objective.

### Adding small-index public cyclotomic exponents

The one-prime family above has l dividing N+1, so it does not obstruct
using that additional public exponent. A second family tests this
specific repair, including all `N^j-1` and `N^j+1` up to a target-size
index J.

Choose distinct odd auxiliary primes l_1,l_2 in [Y,4Y] (Bertrand's
postulate applied twice suffices), and choose a primitive root g_i
modulo each l_i. Use CRT to specify primes r,s by

    r = 1 modulo 16,   r = 1 modulo l_1,   r = -g_2 modulo l_2,
    s = 3 modulo 16,   s = g_1 modulo l_1, s = -1 modulo l_2.

All specified residues are units. Linnik applied at modulus
`16 l_1 l_2` gives distinct primes with

    N=rs <= C_3 Y^(4L),
    l_1 | m_r,    l_2 | m_s,
    N = g_i modulo l_i,   ord_(l_i)(N)=l_i-1.

Again r>=16l_1+1 and s>=l_2-1 ensure an infinite family as Y grows.
If `1<=j<(l_i-1)/2`, neither `N^j-1` nor `N^j+1` is divisible by
l_i: the former would force `(l_i-1)|j`; the latter would force
`j=(l_i-1)/2` modulo l_i-1.

For any fixed target constants, cutoffs B and J of size at most
`L_N[1/4,O(1)]` are eventually less than `(min(l_1,l_2)-1)/2`.
Consequently neither auxiliary prime divides an exponent of the form

    E = E_B * product_{1<=j<=J} (N^j-1)^(a_j) (N^j+1)^(b_j),

where a_j,b_j are arbitrary nonnegative integers. Extra powers of
two also do not affect this conclusion. Such E can be even, but
the exact success formula (1) remains valid for every positive E;
oddness was used only for the earlier sufficient success condition.
Thus `rho_r<=1/l_1`, `rho_s<=1/l_2`, and every fresh receiver call
succeeds with probability at most

    1/l_1+1/l_2 <= 2/Y <= C_4 N^(-1/(4L)).                  (6)

Adaptive choices of these exponents from the previous transcript,
before drawing the current independent uniform c, obey the same
expected-call bound by summing conditional probabilities. Choosing
the exponent after inspecting the current c is outside this claim.
A target-size number of fresh calls still has success tending to
zero. Exponents of bounded multiplicity in the displayed product
have target-size binary length, since `sum_{j<=J} log(N^j+1)` is
`O(J^2 log N)`; the failure is therefore a success-probability issue,
not merely an uncharged written-size issue.

The sampler's own natural gcd exits obey the same scale. It proposes
two uniform coordinates z and tests whether Norm(z) is a unit. At
a split prime ell, exactly `2ell-1` of the ell^2 coordinate pairs
have zero norm; at an inert prime only the zero pair does. Thus a
raw proposal has nonunit norm with probability at most `2/r+2/s`.
The unit-acceptance probability is at least `(2/3)^4`, so the
expected number of proposals per returned c is bounded by an
absolute constant. Counting a proper gcd whenever a rejected norm
exposes one adds at most `O(1/r+1/s)=O(1/Y)` to a call's factor
probability on this family. An execution halted at such a gcd only
reduces its number of proposals. Consequently the `O(1/Y)` bound
also covers this natural implementation of the sampler and receiver,
including these unsuccessful norm proposals.

This family rules out that particular repair of the receiver. It
does not constrain arbitrary other exponents or arithmetic methods,
and no target-cost construction of the counterexample inputs is
needed or asserted.

## Verification and scope

An independent reviewer checked the coordinate-Jacobi proof, including
the projective point at infinity, the polynomial square classification,
the precise scalar-square exclusion in the Weil bound, CRT independence,
and the adaptive fresh-sample scope. Independent finite checks covered
258 polynomial cases on six mixed-character prime pairs (six constant,
six zero, 83 verified coefficient-factor exits, and 163 fair-reference
cases), twelve complete projective charts, and 100 linear tests at
r=1009,s=1013. No inconsistency was found. Those finite checks supplement
the proof; they do not replace its quantified bounds.

A separate reviewer checked the final Linnik constructions, the
cyclotomic-exponent extension, adaptive call accounting, written-size
claim and natural norm-gcd exits. The root review also checked the
ambient determinant and inversion-sign calculations. Both reviews
passed with the stated scope. These are restrictions on the specified
receivers and readings, not a general lower bound for factoring. The
complete expected `L_N[1/4,O(1)]` objective remains unproved.

## Verification

Independent review passed the projective parametrization, square
classification, Weil-bound application, CRT combination and fresh-query
scope. Finite diagnostics covered 258 polynomial cases, 12 projective
charts and 100 further linear readings at r=1009,s=1013 without a
discrepancy. A separate reviewer checked both Linnik constructions,
including the full two-prime cyclotomic-exponent extension, adaptive
call accounting and natural norm-gcd exits. The proofs establish the
stated restricted claims; the finite checks are consistency tests.
None of these claims is a general factoring lower bound.
