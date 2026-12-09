# Residue feature banks and the integer span of false words

This is a limitation of an explicit feature family for the receiver in [Finding a factor pair from the integer span of false-word features](/Users/sasha/rumor/finding-factor-pairs-by-the-integer-span-of-false-readings.md). It is not a lower bound for factoring or arbitrary written feature programs. Everything below is symbolic; no arithmetic target instances are run.

For a legal domain of positive integer pairs, let f(x,y) be an integer feature vector. Let Lambda_A be the integer span of all legal feature vectors and Lambda_F the integer span from pairs with xy!=N. Equality means that this bank supplies no escaping feature, even if genuine pairs exist. We work over the integers, retaining finite-index information. In target-scale comparisons below, Q=Q_N=(log N)^(1/4)(log log N)^(3/4), with natural logarithms; in particular Q_N^2=o(L) for L=bitlen(N).

## A unit-endpoint recurrence

Fix x=a and a legal arithmetic progression y_j=y0+v j, 0<=j<n, with v>0. At most one index j0 can satisfy a y_j=N. Suppose a polynomial in the forward shift E annihilates the vector sequence whenever its complete window lies in the progression:

    P(E) f(a,y_j)=0,
    P(T)=sum_{t=0}^D c_t T^t,  c_D=1,  c_0=+1 or -1.

For D>=1 and n>=2D, every index j0 has at least D progression sites on one side. If j0+D<n, the recurrence starting at j0 expresses f(a,y_j0), using coefficient c0, as an INTEGER linear combination of the next D vectors. Otherwise j0>=D, and the recurrence starting at j0-D expresses it from the preceding D vectors, using coefficient cD=1. When j0 is true, all those other vectors are false. Thus its feature belongs to Lambda_F.

If each true word has such a legal progression, Lambda_A=Lambda_F. The progression need not be discovered for this implication. D=0 with a unit coefficient forces the feature vector to be identically zero, so equality is immediate. A nonzero constant bank instead has the order-one annihilator E-1 and is absorbed as soon as there is another legal value on its row. Unit coefficients at BOTH endpoints remove any possible torsion; a monic recurrence with nonunit constant does not give the same two-sided statement.

## Quasipolynomial blocks

Suppose block i of the feature vector, on each fixed x-row, is polynomial in y of degree at most h_i on each residue class modulo the positive integer m_i. Coefficients can depend on x. The feature values are integers; rational coefficients in the constituent polynomials are harmless. On y=y0+v j the block is a quasipolynomial in j of degree at most h_i and period dividing m_i/gcd(m_i,v), hence period dividing m_i. Therefore (E^(m_i)-1)^(h_i+1) annihilates it. The common product annihilator

    P(E)=product_i (E^(m_i)-1)^(h_i+1),
    D=sum_i m_i(h_i+1),

has leading coefficient one and constant coefficient +1 or -1. It annihilates the concatenated bank and every integer linear readout of it. Its degree is a SUM of numerical periods, not their least common multiple. The polynomial least common multiple of these monic factors can reduce the degree while retaining unit constant, but the product suffices here.

The coefficient absolute sum of the product is at most 2^H, where H=sum_i(h_i+1). Its explicit relation has at most D+1 coefficients with O(H+1) bits each. Large signed outputs or dense Fourier support do not change the integral relation.

## The actual all-small-moduli bank

Let N have L bits and take B=4L+8. For each 2<=m<=B, supply the final pair-residue state (X mod m,Y mod m), or any written signed integer readouts of that state. Concatenate these blocks. In any chosen common order of the physical operand bits, the m-block has m^2 states: a bit of weight 2^j updates the appropriate residue by that weight modulo m. Omitted fixed bits contribute to the initial state. Its transition matrices are integer 0/1 matrices with one successor per state. Total width is sum_{m=2}^B m^2=O(B^3), with O(L) layers and polynomially many written transition entries. The canonical state bank is an actual polynomial-size feature source; any additional output-map dimensions and bit heights are charged. It includes every pass/failure indicator XY=N mod m or XY!=N mod m, as terminal readouts of the pair state.

On a fixed odd-X row, index consecutive odd Y values as y_j=y0+2j. Each block has period dividing m. The product

    P(E)=product_{m=2}^B (E^m-1)

has degree D=B(B+1)/2-1=O(L^2) and unit endpoints. On any axis box whose Y interval contains at least 2D odd sites, every genuine feature lies in the integer span of false same-row features. Lambda_A=Lambda_F for the entire box. The conclusion holds also after retaining fewer coordinates or taking integer linear combinations.

Nevertheless, the UNION of these failure languages recognizes every false L-bit pair. If all m<=B divided XY-N, then lcm(1,...,B) would divide it. For each prime power the binomial valuation formula contributes at most one, so the central binomial coefficient divides this lcm. Consequently

    lcm(1,...,B) >= binom(B,floor(B/2))
                    >= 2^B/(B+1) > 2^(2L) > |XY-N|

for a false pair with 0<X,Y<2^L, a contradiction. No true word fails a modulus test. A union of these languages therefore acquires the false-word lattice for a supplied bank, while their direct-sum residue readings are not themselves a successful bank on broad rows.

## Bounded-degree polynomial readouts of residue features

Adjoin a constant period-one feature block. The h-fold tensor of the common-order program contains every polynomial of total degree at most h in its original feature coordinates as an integer linear readout. For each ordered h-tuple of block labels m1,...,mh from {1,2,...,B}, its tensor block is periodic along a row, with period dividing lcm(m1,...,mh). Multiplying E^period-1 over these blocks gives a common annihilator with unit endpoints and order

    D_h <= sum over ordered tuples product_{i=1}^h m_i
         = (1+sum_{m=2}^B m)^h = B^O(h).

Thus on a row of at least 2D_h sites the ENTIRE tensor bank is absorbed into the false lattice. No polynomial readout of degree <=h, with any integer coefficients or any output modulus, escapes. This follows from an integral relation, not a field-only rank bound. The h=0 tensor is the constant bank and uses order one, consistently with the empty-tuple bound D_0=1.

The actual tensor-program width is at most (1+sum m^2)^h=B^O(h), with its written entries, output dimensions and bit lengths charged. In particular h log L=O(Q) gives both program size and this sufficient annihilator order exp(O(Q)). For Q=o(L), that order is still much smaller than a balanced row length Theta(sqrt(N)). This is a bounded-degree statement with a paid enlarged representation; it is not a claim that arbitrary products are free. The annihilator need not be materialized for the proof.

## Ordinary polynomial weights and affine floor carries

Multiplying a residue block by a written ordinary polynomial in X,Y of y-degree at most e makes it a degree-e row quasipolynomial of the same period. Weighting every m<=B block in this way gives the sufficient common order

    D=(e+1) sum_{m=2}^B m.

Several output weights on one residue block share the bound obtained from their maximum y-degree. They remain constructible common-order programs: maintain the pair-residue state and the ordinary monomials needed by the weights. Updating a bit adds its physical weight to X or Y, and binomial expansion gives integer transition matrices. For degrees at most e in each operand, (e+1)^2 monomial coordinates suffice; coefficients, bit lengths, and the enlarged dimension are charged. In particular weights (XY-N)^j for j<=e fit.

Another explicit family is floor((alpha X+beta Y+c)/m), with fixed integer coefficients and fixed positive denominator m. Track the residue r modulo m and quotient Q of the accumulated affine expression. A bit contributing a signed integer t sends r to [r+t]_m and Q to Q+floor((r+t)/m). An affine lift gives a 2m-dimensional integer program in any physical-bit order, with polynomial bit heights in the written coefficients and L. Each row is degree-one quasipolynomial of period dividing m, so (E^m-1)^2 annihilates it. Direct sums of such floor blocks have order at most twice the sum of their numerical denominators. This does not price a variable denominator or an arbitrary nonlinear joint readout.

## Literal pins on a full cofactor cube

Consider a full physical-bit cube for Y on which every word is legal, for example with fixed leading and odd bits and all remaining bits independent. At a true word, suppose a contiguous run of u free physical bits starts at position a. Fix all other free bits to their true values. The remaining legal Y values form

    Y=Y_base+2^a j,  0<=j<2^u.

Each quasipolynomial block retains degree h_i and a period dividing m_i/gcd(m_i,2^a), so the same upper bound D on common recurrence order holds. If 2^u>=2D, the true feature is again in the false lattice. This applies to the tensor banks as well, using D_h; substituting an arithmetic progression can only reduce their periodic-block periods.

Start with n0 consecutive free physical positions and impose k literal pins among them. At most k+1 free runs remain. For D>=1 put r0=ceil(log2(2D)). A run of length at least r0 exists whenever

    n0-k > (k+1)(r0-1).

The pinned bank then has no escaping true feature, provided the entire cube is legal as stipulated. If k=O(Q), log(D+1)=O(Q), n0=Theta(L), and Q^2=o(L), this condition holds for sufficiently large L. No location or count of true words is assumed.

## Real energy and approximate leverage

There is also a uniform real-energy bound, which does not merely restate exact lattice absorption. Consider n>=2 consecutive sites of any legal arithmetic progression, indexed by j=0,...,n-1. Suppose every scalar reading in the linear span of a bank has the form

    g(j)=sum_{theta in Omega} exp(2 pi i theta j) p_theta(j),

where Omega has D distinct frequencies modulo one, each rational with denominator at most M, and each polynomial p_theta has degree at most h. Complex notation includes real signed readings; coefficients may be arbitrary. There is an absolute constant C such that, if

    n >= C D(h+1)^4 M^2,

then for every site j0 and every such reading,

    |g(j0)|^2 <= [2D(h+1)^2/n] sum_{j=0}^{n-1} |g(j)|^2.       (1)

The zero reading is harmless. No coefficient-height bound or sampling law is used.

Here is a proof with the conditioning cost explicit. Put z_j=-1+2j/(n-1), and let phi_l(z)=sqrt(2l+1) P_l(z) for 0<=l<=h, where P_l is the Legendre polynomial. These functions are orthonormal for dz/2 on [-1,1], and |P_l(z)|<=1 there. Thus the product phi_l phi_k has supremum at most 2h+1. Markov's derivative inequality gives its total variation O((h+1)^3). The equally weighted grid average differs from its dz/2 integral by O((h+1)^3/n), including the two endpoints.

Use the D(h+1) functions exp(2 pi i theta j) phi_l(z_j) as a basis, and let G be their empirical Gram matrix with weight 1/n. For equal frequencies its entries differ from the identity by O((h+1)^3/n). For distinct frequencies with circular separation delta, geometric-series partial sums are O(1/delta); summation by parts bounds a Gram entry by O((h+1)^3/(n delta)). Distinct rational frequencies of denominators at most M have delta>=M^(-2). Hence

    ||G-I||_op <= C0 D(h+1)^4 M^2/n.

Choose C large enough to obtain G>=I/2. At any one site, the squared norm of its basis-evaluation vector is at most

    D sum_{l=0}^h (2l+1)=D(h+1)^2.

Cauchy--Schwarz and G>=I/2 now give (1). This proof also covers h=0. For D=1 there are no off-frequency entries; using M^2 remains a valid overestimate. The Legendre normalization is in [DLMF Table 18.3.1](https://dlmf.nist.gov/18.3#T1); its supremum bound is [DLMF 18.14.1](https://dlmf.nist.gov/18.14.E1) with Jacobi parameters zero. The derivative estimate is [Harris, Theorem 1](https://www.ms.uky.edu/~larry/paper.dir/markov.baks/markov.pdf), rescaled if needed. These analytic bases are used only in the proof, not claimed to be an acquired feature representation.

Apply (1) on each fixed-X row. There is at most one true pair per row. If all row lengths are at least n_min and the same bounds D,h,M satisfy the conditioning threshold, every scalar reading obeys

    sum_true |g(x,y)|^2 <= eta sum_all |g(x,y)|^2,
    eta=2D(h+1)^2/n_min.

For a real vector bank this is equivalently the positive-semidefinite inequality G_true<=eta G_all for its UNNORMALIZED feature Gram matrices, hence G_false>= (1-eta)G_all. It holds for all real linear functionals at once. The same statement holds on a partition into legal arithmetic progressions with these uniform bounds. It is a bound on actual Gram matrices and point leverage, not an algorithm for acquiring them. In particular, adding the Grams from the separate modulus-failure languages counts overlapping false words repeatedly; the union argument for integer spans does not by itself compute the unweighted false Gram.

For a tensor of t residue blocks with m<=B and an adjoined constant block, put S_B=1+sum_{m=2}^B m. Each tensor block has period at most B^t. Across all ordered tensor blocks there are at most D<=S_B^t distinct Fourier frequencies, with denominator bound M<=B^t. If the base readings also have row-polynomial degree at most h_base, the tensor readings have degree at most h=t h_base. Arithmetic-progression restriction only reduces the rational frequency denominators; coincident frequencies can be merged.

Consequently, whenever t log B+log(h+1)=O(Q_N), the conditioning requirement is exp(O(Q_N)), and on broad balanced rows of length Theta(sqrt(N)) the true-energy fraction is

    eta <= exp(O(Q_N))/sqrt(N).

The mathematical energy bound is independent of how the bank is written. Its actual transfer dimensions, output dimensions and coefficient bit lengths remain charged separately; it is not an acquisition theorem for arbitrary polynomial weights. Arbitrary hash-induced deletions can destroy the consecutive progression and its Gram conditioning: ambient interval length alone does not justify applying (1) to the remaining sites. This quantitative conclusion is specific to the stated residue/quasipolynomial family and legal rows, not a lower bound for arbitrary approximate feature programs.

## Scope

The orders depend on NUMERICAL periods and polynomial degrees, not only their bit descriptions. Unbounded products or other joint nonlinear readouts can introduce larger joint periods, degrees, or transfer dimensions; the bounded-degree tensor result prices precisely the stated enlargement. Threshold breakpoints can invalidate a common recurrence across a proposed progression and are not handled here.

Every sampled progression must remain legal. Arbitrary affine binary hashes, constraints coupling X and Y, or clipped intervals cutting a free run are outside the literal-pin argument without a new proof. The result does not constrain all matrix programs, nonlinear geometric features, or other ways to find and verify a factor. It identifies concrete small families that fail the integer-lattice separation criterion on the stated broad domains, not a factoring complexity lower bound.
