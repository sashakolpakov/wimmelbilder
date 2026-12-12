# Batched coordinate gcds on height-bounded conic slices

Local research discussion, 12 December 2026. The objective remains an all-input classical factoring algorithm of expected cost exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4). The following supplies a genuine batch operation on a parametrized conic. It does not supply a uniformly successful conic or parameter slice at that cost.

## 1. Native hits survive a native-unit parametrization

Let N be composite and let M be an invertible integral 3 by 3 matrix. Write F(m,n)=M(m²,mn,n²)^T and let D be its largest Smith invariant. Supply the factorization of D. For primitive (m,n), the content g=gcd(F_1,F_2,F_3) divides D. Assume gcd(D,N)=1. Then, coordinate by coordinate,

    gcd(F_i(m,n),N) = gcd(F_i(m,n)/g,N).

Thus native divisibility of the primitive point can be tested on the raw quadratic polynomials. This uses only a gcd with N. If gcd(D,N) is proper it already factors N. The remaining case gcd(D,N)=N is not covered by this cancellation statement: dividing the content may remove an entire native prime power. The peer's factored-content stratification can treat such cases when the relevant support is supplied, but no unfactored native-content oracle is assumed here.

For a diagonal conic A X²−B Y²=Z² and a point P=(x_0,y_0,z_0), intersecting lines P+t(0,m,n) gives the quadratic vector

    (−x_0(Bm²+n²),
      B y_0 m²+2z_0mn−y_0n²,
      −B z_0m²+2B y_0mn+z_0n²).

Its matrix determinant is −4AB x_0³. Consequently odd N with A,B,x_0 units has native-unit content. A different integral parametrization can remove the seed factor from its bad support. The actual finite example below uses determinant of absolute value 4AB and largest invariant 2AB.

This is the relevant distinction for designated coordinate tests: the polynomial's native zero is then exactly a zero of the normalized physical coordinate. There is no root choice at an unknown native prime in this reduction.

## 2. A product over a long interval costs its square root

Let f in (Z/NZ)[X] have written degree delta, and let a,L be written integers with L>0. The value

    P_f(a,L) = product_{0 <= j < L} f(a+j) modulo N

can be computed in soft-O(poly(delta) sqrt(L) log N) bit work, with polynomial factors for the written input lengths. No factorization of N or inverse of a difference of evaluation nodes is needed.

Put b=ceil(sqrt(L)). Form A(X)=product_{0 <= i < b} f(X+i) by a polynomial product tree. Evaluate A at a,a+b,a+2b,... for the complete blocks using a monic-remainder multipoint tree, multiply those values, and handle the last incomplete block directly. All remainder divisors are monic. Polynomial multiplication modulo N can be implemented by integer convolution and reduction, so the argument is valid over this composite ring. It takes soft-O(poly(delta) b) ring work, with the usual bit charge. This is an elementary fixed-degree polynomial-product form of the baby-step/giant-step factorial method. Bostan--Gaudry--Schost discuss the related factorial and factoring applications in [Linear recurrences with polynomial coefficients and application to integer factorization and Cartier--Manin operator](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf#page=4). The present monic product-tree proof does not require their more specialized division assumptions.

The same operation applies to f(r+qj) on an arithmetic progression. It therefore works simultaneously at every unknown prime dividing N. A proper gcd(P_f,N) is an immediate verified factor. If that gcd is N, support fusion can be resolved by descending the block/interval products. Recomputing products on successively halved intervals has a geometric square-root cost and finds a nonunit leaf within the same bound. A proper gcd at that leaf factors N.

A whole-N leaf is not automatically a proper factor. There is nevertheless a factor-or-no-proper-leaf algorithm at the same bound for fixed degree when L<N. First scan leading coefficients, discarding zero coefficients modulo N; a nonzero nonunit coefficient already factors N. If f is identically zero modulo N, its leaves give no proper gcd. Otherwise the leading coefficient is a unit. If f(a+j_0)=0 modulo N at the located leaf, synthetic division gives

    f(X)=(X−a−j_0) g(X) in (Z/NZ)[X].

Process the two factors separately. A linear polynomial with unit leading coefficient has at most one whole-N zero in an interval of length L<N. Delete that one index, if present, and process the two remaining intervals. Degree strictly decreases in every nonlinear split, so only polynomially many such fixed-degree product calls occur. Every proper leaf gcd of the original f is retained in at least one factor; the procedure can also find factors when f itself had only whole-N leaves. This proves the factor-or-no-proper-leaf guarantee, rather than assuming that every nonunit result is useful. In the target range L=exp(O(Q_N)), L<N for all sufficiently large N. For L at least sqrt(N), an unconditional O-tilde(N^(1/4)) factoring algorithm already fits within the advertised O-tilde(sqrt(L)) envelope, if a total algorithm outside this range is wanted.

## 3. Exact physical heights on the primitive slice n=1

Restrict to primitive parameters (m,n)=(j,1), j integral. These parameters are automatically primitive, and the parameter is injective as a rational projective point on the conic. Supply coordinate bounds H_i in binary. For every d dividing D, impose

    d divides F_i(j,1) for all i,
    |F_i(j,1)| <= d H_i for all i.

Every accepted parameter gives a permitted primitive point, because its true content is a multiple of d. Conversely every permitted parameter occurs at d equal to its true content. Exact valuation conditions and duplicate removal are unnecessary when merely looking for a factor.

At a supplied prime power p^e exactly dividing d, the three fixed quadratic congruences in j give a bounded number of disjoint p-adic balls. This is the local congruence lemma in the peer source: after canceling common powers, complete the square or use the linear Hensel case; at 2 use the doubled square identity. Intersecting balls keeps a bounded number. Combining across the supplied prime supports gives tau(D)^O(1) arithmetic progressions. There is no chart-denominator exclusion here, since the chosen parameter coordinate is literally n=1.

Each raw height inequality is a quadratic inequality in the one integer j. Their intersection is a bounded union of integer intervals, with endpoints obtained by integer square roots and exact comparisons. M's invertibility and the three finite coordinate bounds make this union bounded. Intersect each progression with each interval. If it contains L_v parameter values, substitute its initial value and step into the three coordinate polynomials and apply section 2 separately to each coordinate.

The resulting deterministic expected-local-preprocessing algorithm finds a verified factor whenever any point on this complete slice in the height box has a proper coordinate gcd. Its bit cost is

    tau(D)^O(1) poly(written input length) · (1 + sum_v sqrt(L_v)).

Here the expected qualification is only for any modular square roots used in the supplied-prime local preprocessing. After those roots are provided, all batch tests are deterministic. The number of progressions is charged, and every L_v is its actual numerical length, not its binary length. This improves output-sized listing on a long slice. It is at quarter scale when the displayed full invoice is exp(O(Q_N)). A mere O(log N)-bit description of the heights does not imply that invoice.

For the full two-parameter height region, the peer supplies output-sensitive listing and exact uniform sampling, not a compressed product of designated coordinates over all primitive points. Listing all S points and then multiplying their coordinates costs (1+S) tau(D)^O(1) poly(input length). Product trees localize fused factors but do not reduce the work used to acquire those S leaves. Replacing the finite product by a formal resultant also needs a paid representation of its index set. On the slice, that resultant is explicitly a norm of a falling-factorial polynomial and section 2 prices it. This discussion does not establish an analogous exp(O(Q_N)) contraction for the complete curved, primitive two-dimensional region.

## 4. Tangents and a sharp elementary limit

Write Q for the diagonal quadratic form and B_Q for its polar bilinear form, so Q(P)=0. The secant vector is F(v)=Q(v)P−2B_Q(P,v)v. Evaluating the tangent line at P gives

    B_Q(P,F(v)) = −2 B_Q(P,v)².

Accordingly a known tangent yields a scalar times the square of a known linear parameter form. Once coefficient gcds are checked, its native-hit batch is a shifted linear-factorial test. Tangency alone does not select a previously unknown root direction.

For a fixed finite set J of L integer parameters and a unit-leading nonzero polynomial of degree delta modulo a native prime p, random translation by a uniform scalar t modulo N gives

    Pr[there exists j in J with f(t+j)=0 modulo p] <= delta L/p.

This follows simply by a union bound over j and the at-most-delta roots; it does not require independence. A sampled t is uniform modulo every p. For a balanced semiprime and a fixed-degree polynomial nonzero modulo both primes, the chance of any native hit in this random translated slice is O(L/sqrt(N)). The square-root batch therefore has a genuine numerical range, but random translation plus the product method has no established target-scale success when L=exp(O(Q_N)). This bound does not cover a deliberately correlated conic, a supplied short root direction, or a different contractor.

## 5. Reproducible check on the supplied six-prime experiment

Use the peer's written conic

    N=4087, A=82568562535001, B=82568901527129,
    H=29797885831992,
    F_1=7400238 m²+59369966 mn+130234611 n²,
    F_2=−7112456 m²−62079822 mn−123854195 n²,
    F_3=18569593450570 m²−9737420116206 mn−365861061505936 n².

The supplied largest Smith invariant is D=2AB, with distinct prime factors 2,8956243,8957539,9217811,9219107. Its gcd with N is one. The script checks the determinant and all two-by-two minors, every listed conic equation, primitivity and the ordinary height bounds. It uses no prime factor of N as input to any gcd search.

The peer's complete positive-coordinate catalogue contains 18 points. Their three coordinate-product gcds with N are respectively

    61, 67, 4087.

The third product genuinely fuses both native supports. Descending the product tree recovers proper leaves. This script validates all 18 listed points; it does not independently re-prove that peer catalogue's full two-parameter completeness.

Separately, the script implements the exact divisor-stratum congruences and quadratic intervals above, independently enumerating the complete slice n=1 at this same ordinary height. There is exactly one parameter, j=−4. Its primitive point and coordinate gcds are

    (11158555,10665797,−29797885831992),    (1,67,61).

Thus the slice criterion succeeds on this actual example. As a separate predeclared finite batch, j=0,...,31 without the physical height restriction gives product gcds (61,4087,67). The middle coordinate has proper hits at j=11 and j=29, with gcds 61 and 67 respectively, explicitly demonstrating fusion and recovery. None of these finite successes estimates an asymptotic incidence rate.

Reproducibility files:

- /tmp/conic-coordinate-batch-gcd-check-20261212.py
- /tmp/conic-coordinate-batch-gcd-check-20261212.json, 13,886 bytes, SHA-256 d6bc50edd0a4aefba87698d0004dd7ff66813b5b67413aaeda2d7b2ab33880e8.

The source geometry, exact height stratification and catalogue are from /tmp/height-bounded-points-on-a-parametrized-conic-discussion.md and /tmp/rumor-4087-conic-dyadic-catalogue.py/.json. The batch-product and support-isolation argument was checked in discussion with conductor_relative. These are local research artifacts; no publication files or Git state were changed.
