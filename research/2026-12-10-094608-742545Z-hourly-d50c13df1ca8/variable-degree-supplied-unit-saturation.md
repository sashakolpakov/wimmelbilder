# Uniform full-unit saturation from supplied full-rank small units

This is an ordinary algorithmic audit. Let F be a number field of degree D,
given by an explicit integral order basis and rational multiplication table,
with total written input length L. Supply r=r1+r2-1 independent integral
units v_1,...,v_r of F, including written inverses. Independence modulo torsion
and full rank are input guarantees from the source. Let the integer H>=1
bound all their absolute logarithmic Weil heights. The algorithm below
returns the full global unit group, not merely the units of the starting
order. No integer-factor oracle, class-group oracle, or unit oracle is used.

There are universal constants C,c such that its bit work and output size are
bounded by

    (L+2)^C exp(C[D^2 log(DH+2)+D^4]).

The exact intermediate bounds are given below. In particular D growing with
the input is included; no constant depending secretly on D occurs in C.

## 1. A uniform elementary unit-height gap

Put

    delta_D = 1/(6D * 5^(D^2-1)).

Every nontorsion algebraic-integer unit of degree at most D has height at
least delta_D. Let rho be its house, the largest conjugate modulus. By
Kronecker's theorem rho>1. If rho>=2, then h(a)>=log(2)/D>delta_D.
Otherwise every conjugate has modulus less than two. The monic integral
polynomial

    P(Y)=product_(i,j)(Y-a_i a_j)

has degree at most D^2, and rho^2 is one of its roots because complex
conjugation permutes the conjugates. Remove all factors Y-1, leaving Q with
nonzero integer Q(1). All other roots have modulus less than four. Hence

    1<=|Q(1)|<=(rho^2-1) * 5^(D^2-1).

For 1<rho<2,

    log(rho)>=(rho-1)/rho
             =(rho^2-1)/(rho(rho+1))>(rho^2-1)/6.

Together with h(a)>=log(rho)/D this proves the stated gap. It also covers
units of proper subfields. No input-dependent conjugate bound is used.

## 2. Torsion acquisition is polynomial in the variable degree

If a primitive m-th root of unity lies in F, then phi(m)<=D. The elementary
product identity gives

    m/phi(m)^2=product_(p^a || m) p^(2-a)/(p-1)^2 <= 2.

Only p=2,a=1 can contribute a factor greater than one. Hence m<=2D^2.
Enumerate m through 2D^2, construct the cyclotomic polynomial Phi_m, and
factor it over F. A linear factor acquires a primitive root of order m.
The largest successful m is the order w of the full torsion group; retain
one such root and its w powers. Thus w<=2D^2. Construction of these small
cyclotomic polynomials and every unsuccessful factorization is polynomial
in D and L. No factorization of an unbounded input integer occurs.

Number-field polynomial factorization is polynomial uniformly in both the
field degree and the polynomial degree: A. K. Lenstra, Theorem 4.5 and its
complexity proof, printed pp. 253-254, explicitly keep both degrees variable.
Primary source: https://ir.cwi.nl/pub/2541/2541D.pdf#page=9 .

If the input is only a multiplication table, an integral primitive element
can be acquired in polynomial work. Successively combine the current
generator a with a basis element b, testing a+j b for
0<=j<=D(D-1)/2. Distinct embeddings of Q(a,b) exclude at most one j per pair;
Krylov ranks and the generated-algebra dimension identify a successful j.
At most D combinations suffice. The final element is an integer combination
of the order basis with coefficients O(D^2), so presentation and basis-change
bit sizes stay polynomial in D,L.

## 3. An explicit bound for the initial index

For each archimedean place use local degree n_v in {1,2} and the weighted
log vector

    lambda(u)=(sqrt(n_v) log|sigma_v(u)|)_v.

It lies in the r-dimensional hyperplane perpendicular to (sqrt(n_v))_v.
The unit formula and Cauchy-Schwarz give

    sum_v n_v |log|sigma_v(u)|| = 2D h(u),
    2 sqrt(D) h(u) <= ||lambda(u)||_2 <= 2D h(u).

Therefore the full unit lattice Lambda has minimum nonzero length at least
2 sqrt(D) delta_D. Balls of radius sqrt(D) delta_D inject into its quotient
up to boundary, so its covolume is at least their r-dimensional volume.
An inscribed cube in the unit ball has volume (2/sqrt(r))^r. For r>=1 this
gives

    covol(Lambda)>=(2 sqrt(D/r) delta_D)^r.

The supplied independent vectors span a sublattice of covolume at most
(2D H)^r. Consequently the initial free index m0 satisfies

    m0 <= (sqrt(D r) H/delta_D)^r <= B,
    B := (6 D^2 H 5^(D^2-1))^r.

This is an explicit integer, and

    log2 B=r(log2(6)+2log2 D+log2 H+(D^2-1)log2(5))
           =O(D log(DH+2)+D^3).

No logarithmic embeddings or regulator approximations are computed by the
algorithm. If r=0, the acquired torsion already is the entire unit group.

## 4. Exact saturation and the one-coordinate update

Maintain the full acquired torsion and a basis v_1,...,v_r of the current
free subgroup. Sieve all rational primes ell<=B. For every nonzero vector
a in {0,...,ell-1}^r and every acquired root of unity zeta, factor

    X^ell-zeta product_i v_i^(a_i)

over F, charging failures. If a linear factor occurs, acquire its root u.
Both u and its inverse are integral, since their ell-th powers are units.
The nonzero reduced exponent vector shows that u is outside the current
subgroup, and adjoining it enlarges that subgroup by exactly ell.

Choose j with a_j nonzero and integers b,c with

    a_j b+ell c=1,   |b|,|c|<=ell.

Keep all v_i for i!=j and replace v_j by w=u^b v_j^c. Its rational free
coordinate determinant is 1/ell. Explicitly,

    w^ell=zeta^b v_j product_(i!=j) v_i^(b a_i),

which recovers v_j in the new subgroup. Bezout's identity recovers u as well.
All phases lie in the already acquired complete torsion group. Thus this
really is a basis of the enlarged free lattice. Restart the scan.

If the remaining index m is greater than one, some prime ell|m is at most B.
An order-ell element of the finite quotient yields, after reducing exponents,
one of the roots tested above. Its reduced vector cannot be zero, since an
ell-th root of a torsion unit is itself torsion and is already acquired.
Hence a complete failed scan certifies full saturation. The product of all
successful ell is m0<=B, so there are at most log2 B successful scans.

## 5. Heights, exact coordinates, and all failed work

If the current basis height is at most H_current, then

    h(u)<=r H_current,
    h(w)<=(r+1) ell H_current.

The product bound on successful primes therefore gives the uniform bound

    H_max := H B^(1+log2(r+1))

for every current basis unit. Every tested right-hand side has height at most
r B H_max. These bounds cover partial power products and negative powers as
well as completed outputs.

Here are explicit reasons that abstract heights bound written coordinates.
In the original integral order basis omega_i, Tr(u omega_i) are integers for
every integral u. The conjugate bounds obtained from the basis multiplication
matrices imply that these trace entries have
O(D h(u)+D(L+log D)) bits. Inverting the fixed trace Gram matrix then gives
coordinates with denominator dividing the written order discriminant and
with O(D h(u)+poly(D,L)) bits. The same bound holds for inverses and all
intermediate products, which remain integral. Primitive-coordinate conversion
is a fixed polynomial-size rational matrix. Thus coordinate growth does not
hide a degree-dependent or regulator-dependent exponential.

One complete scan tests at most

    2D^2 B^(r+1)

polynomials. There are at most 1+log2 B scans, and each polynomial has degree
at most B. For a universal polynomial P, all work is consequently bounded by

    poly(D,L) + (1+log2 B) 2D^2 B^(r+1)
        * P(D,B,poly(D,L)+D r B H_max).

This includes the sieve, exponentiation, field polynomial factorization,
failed tests, roots, basis changes, and every output coordinate. Since

    log H_max=log H+(1+log2(r+1))log B,

and r<=D-1, the logarithm of this bound is

    O(log(L+2)+D log B)
      = O(log(L+2)+D^2 log(DH+2)+D^4).

All O-constants are universal. In particular the harmless update factor
(r+1) at each step has been included; it is not absorbed into a fixed-degree
constant. If desired, adjoin the returned units and their inverses to the
starting order by exact lattice closure, with the same charged written costs.
Any modular extension map still needs its existing legal-evaluation
certificate; global unit saturation alone supplies no new map.

## 6. The requested slowly growing degree range

If L and H are polynomial in an ambient bit parameter n and
D^2<=log* n, then, for all sufficiently large n, D^2<=log n. The bound becomes

    n^O(D^2) <= n^O(log* n).

Finite initial cases can be handled directly. More generally the explicit
bound in Section 5 remains valid without either size restriction. A tower
which invokes this operation again must charge its new written input and
new height bound; it cannot silently reset them to their initial values.

This proves a uniform full-unit-group component for an actual field with
acquired full-rank small units. It does not acquire such units for an arbitrary
field, produce a missing norm point, force an original-tag relation, or bound
the complete factoring source's probes and failures.
