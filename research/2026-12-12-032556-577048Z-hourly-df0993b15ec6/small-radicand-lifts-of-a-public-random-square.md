# Small-radicand lifts of a public random square

Local discussion, 12 December 2026. Let N be odd and let a private t be uniform in (Z/NZ)^*. Only c=t² mod N is given to the proposed constructor. Write w=omega(N), G=QR(N), so |G|=phi(N)/2^w, including repeated prime powers. Unit rejection makes this an exact law; a proper gcd found during rejection is already a valid factor. The target remains exp(O(Q_N)), Q_N=(log N)^(1/4)(log log N)^(3/4).

## 1. A small bank of radicands is already a factoring interface

Fix a public bank of at most B written unit residues D, allowed to depend on N but not on private roots. Suppose a fresh call on public c alone returns, with probability at least rho, a bank label D and a rational number f=a/b such that b is a native unit and

    D f² = c modulo N.

The certificate is verified by modular arithmetic. Its numerator is then also a native unit. A proper gcd in a purported numerator, denominator or label is a factor exit. Assume the call and its output have average written cost C under the actual uniform-square input law; no free output or preprocessing is omitted.

Sample independent private t_i, call the constructor on c_i=t_i², and retain successful public outputs. For two equal labels D define

    u_i=t_i/f_i modulo N,    u_j=t_j/f_j modulo N.

Conditional on the entire public transcripts and the public choice of the colliding pair, these are independent uniform roots of D. This follows by the exact 2^w-to-one fibers of unit squaring: the algorithm sees c_i, never the private t_i. No root of D has to be known beforehand. Thus

    Pr[1<gcd(u_i-u_j,N)<N] = 1-2^(1-w).

At every odd prime power, the two unit roots are opposite already modulo the prime, so agreement is either at the full prime power or absent. The formula is valid at all native exponents.

For independent fresh calls the first successful-label collision takes O(sqrt(B)) expected successful outputs. If pi_1,...,pi_B are their label probabilities, the probability of no collision in k draws is k! e_k(pi), maximized by the uniform distribution and at most exp(-k(k-1)/(2B)). The expected total work is O(C sqrt(B)/rho), with dictionary and verification overhead. Wald's nonnegative-cost identity remains applicable if an individual call's cost is correlated with its success: reaching a later call is determined by the earlier calls. The simpler pigeonhole bound B+1 successful outputs is available without using the birthday improvement, under a conditional success guarantee for each new call.

After primality and perfect-power preprocessing, every remaining composite has at least two distinct prime factors, so one collision has splitting probability at least one half. Recursion gives full verified factoring. Consequently B,C,1/rho all at exp(O(Q_N)) would give the required all-input algorithm. This is a precise conditional reduction, not a construction of that supplier. Conversely factors of N give such a source with the single label D=1 and f a modular root of c. Letting f have large integer height does not weaken the reduction, provided its written cost is charged.

The premise that the constructor sees only c matters. The private construction f=t,D=1,Z=t² is immediate, but its output root is the original root. Comparing it to that root gives only global agreement or negation. A lift, field or slope chosen with private t cannot silently replace a public-c-only output in the reduction.

## 2. Counting the actual small-lift event

For a fixed positive bank D_1,...,D_B and a positive height H, the number of possible public residues represented by an integer lift

    0 < Z=D_j f² <= H,    f positive integer,
    Z=c modulo N

is at most sqrt(H) sum_j D_j^(-1/2). Therefore its probability under the actual input law is at most

    (2^w/phi(N)) sqrt(H) sum_j D_j^(-1/2).

The bank need not consist of squarefree labels. Nonunit labels can be removed or give a factor. If the bank is every integer through Dmax, the sum is at most 2sqrt(Dmax). For B,Dmax=exp(O(Q_N)), lifts bounded by N^(2-delta), delta>0 fixed, occur with probability at most N^(-delta/2+o(1)), uniformly over growing odd moduli. Here 2^w=N^o(1) and phi(N)>=N/(w+1); both estimates follow from ordering the distinct prime divisors. This is an existence bound, even if all the labels and square multipliers were granted for free.

For rational f=a/b, (a,b)=1, b>0, |a|<=U and b<=V, each admissible pair and label determines one public c. Hence

    Pr[one such rational multiplier exists] <= 2B floor(U)floor(V)/|G|.

The bound is also valid for any predeclared union of boxes, by summing their areas. A small canonical native residue of f is a different bound: once f mod N is reduced, rational notation does not enlarge the set of residues in that interval.

There is an actual positive certificate algorithm in this range. For each D apply the complete binary-quadratic direction algorithm to

    D a²-c b² = 0 modulo N.

Its discriminant 4Dc is a native unit. It lists every primitive rational multiplier in a supplied box in (1+UV/sqrt(N)) poly(written bits) work, with no native factorization. At UV<=sqrt(N) exp(O(Q_N)) and a target-sized bank, its total work is at target scale. The existence probability in these very boxes is nevertheless at most N^(-1/2+o(1)) by the preceding counting bound. This couples the actual contractor to its actual random-square input law; it is not a statement about every possible root algorithm.

## 3. Input-dependent near-real slopes

A small-area strip centered on sqrt(c/D) is not a predeclared strip independent of c. It asks for small ordinary norm

    D a²-c b²=kN,   |k|<=K,   1<=b<=V,   (a,b)=1.

The same direction algorithm, with dyadic denominator bands and a rational approximation to sqrt(c/D), lists all such points at cost

    (1+K sqrt(N/(Dc))) poly(written bits),

where log V is included in those bits. Indeed the transverse width at b comparable to V0 is O(KN/(sqrt(Dc)V0)), so its area divided by sqrt(N) has the displayed size. This is a genuine paid operation, but neither a solution nor a useful bound on its denominator is automatic.

There is a direct incidence bound for canonical c in [1,N). For fixed nonzero k and b, the equation implies D a²=kN modulo b² and gcd(a,b)=1. At a prime power p^e dividing b, the number of unit roots of this congruence modulo p^(2e) is at most twice gcd(D,p^(2e)), or four times at p=2. If the D-valuation already reaches 2e, all unit classes may occur but their number is still at most that gcd. Otherwise one cancels that valuation and uses the at-most-two unit square roots, with the dyadic exception. Thus the number of possible a-classes is at most 2^(omega(b)+1)gcd(D,b²) <= 2D tau(b).

Since |a|<=sqrt(N/D)b+sqrt(KN/D), summing these classes over 1<=|k|<=K and b<=V bounds the number of c values by

    C D K [V log(2V)+sqrt(N/D) log²(2V)+sqrt(KN/D)].

For k=0, c has the same rational squareclass as D, and at most sqrt(N) positive integer lifts c<N have that fixed squareclass. Divide by |G| and sum over bank labels. In particular B,Dmax,K=N^o(1) and V<=N^(1-delta) give probability at most N^(-min(delta,1/2)+o(1)). This does not exclude very large binary denominator bounds. Existence and acquisition there remain separate questions for the fixed-radicand class-group analysis.

## 4. Rational circles: a real height transfer, with the same sheet

Suppose a public point x²+y²=1 modulo N is already supplied, with x and y native units. Then 1+x is a native unit: if x=-1 modulo a native prime, y would vanish there. Put r=y/(1+x). It is a unit. Gauss reduction of

    Lambda={(u,v) in Z²: u=r v modulo N},   det Lambda=N,

returns a shortest nonzero vector with u²+v² <= (2/sqrt(3))N. If its integer coordinate content has a nontrivial gcd with N, that gcd is proper because both coordinates have magnitude less than N. If the content is a native unit, division by it would remain in Lambda, so shortestness forces the vector to be primitive. Thus the operation returns a factor or a primitive vector.

In the latter case v is a native unit, and so is u²+v², since r²+1=2/(1+x). The rational circle point

    X=(v²-u²)/(u²+v²),    Y=2uv/(u²+v²)

reduces exactly to the supplied x,y. Its primitive integer projective height is at most (2/sqrt(3))N. The coordinate content is 1 or 2. This is a polynomial-bit factor-or-height-O(N) lift without native factorization. It preserves the existing native point; it does not choose an independent root of x².

More generally a primitive rational circle parametrization from (u,v) has height (u²+v²)/g with g in {1,2}. Height at most H therefore supplies only O(H) rational points and only O(H) possible public residues c=X². Under Haar c, a rational circle root at height H occurs with probability O(H/|G|). Short public rational parametrizations produce a restricted law. Choosing a modular parameter with O(log N) bits does not make its unreduced ordinary height polylogarithmic; the quadratic parametrization squares its numerator and denominator sizes. If x,y themselves are private, the Gauss lift uses those private signs and preserves them.

One elementary algebraic test also rules out a proposed fixed-degree shortcut. Let f(c)=P(c)/R(c) be a fixed rational function, with coefficients fixed before c and maximum degree d, and let D be a fixed native-unit label. At an odd prime p, accepted denominators are nonzero. The polynomial

    D P(C)²-C R(C)²

is not identically zero over F_p unless both P and R vanish there: its two sides have respectively even and odd orders at C=0. The latter case has no accepted denominator. It therefore has at most 2d+1 accepted c values. Uniform-square input at p gives probability at most 2(2d+1)/(p-1). A predeclared finite bank of such rational transformations is bounded by the corresponding union bound. This applies to written rational-circle substitutions with their degree charged, not to arbitrary adaptive algorithms or unbounded-degree arithmetic.

## 5. Finite checks and prior scope

At N=143 and D=3, a literal exhaustive finite root map gives every one of the 30 public unit squares a certificate. Over all 120 private units, the hidden roots t/f are 17,61,82,126 with exactly 30 occurrences each. Exactly 7,200 of the 14,400 ordered private pairs produce a proper gcd, confirming the one-half comparison without ever supplying a root of D to the receiver. The root-map construction in this check scans the whole finite residue ring; it is not a target-cost algorithm.

For the already supplied circle point (71,80) modulo 143, r=17. Gauss reduction returns (u,v)=(7,-8), and the primitive rational point is (15,-112,113). It has height113 and preserves both native coordinates exactly. The bank D in {1,3} with positive integer f<=3 reaches only the six public squares 1,3,4,9,12,27 in this example.

Reproducibility: /tmp/small-radicand-public-square-input-check-20261212.py and the matching JSON, 1,165 bytes, SHA-256 d847c991d13757ec976973edffae966a36334f35e99915deba543d6dc7db1e6d.

The constructive direction-listing input is Projective directions of a binary quadratic congruence in rational windows, final 13200-byte source 226c3cad, independently reviewed here. Earlier bounded-carry and rational-Witt notes already distinguish a supplied square multiplier or root from its acquisition. The earlier Vallée audit supplies a genuine small-modular-square source at an N^(2/3) scale, not a compiler from an arbitrary public square to a fixed small radicand with an independent root. The present conclusions concern that input-law and sign distinction; they make no general lower-bound claim.
