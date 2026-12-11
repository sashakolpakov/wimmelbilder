# Joint polynomial tilts of native residual norm tori

LOCAL constructive source. Fix a number r of operands. Let N be odd, and for each i supply units c_i,d_i modulo N. Write T_i for the finite set of canonical pairs (x_i,y_i) in {0,...,N-1}^2 satisfying x_i^2+d_i y_i^2=c_i modN. For a written rational complex polynomial F in the 2r normalized coordinates x_i/N,y_i/N, of degree at most D in each coordinate, there is a classical expected-polynomial-in-(D,logN,coefficient-data) algorithm returning a proper factor of N or an exact draw from the JOINT law proportional to |F|^2 on the product of the T_i. It returns EMPTY if that finite law has zero mass. The polynomial exponent may depend on fixed r. Numerical degree D is charged.

The operation is on actual finite residues. For the native quadratic etale quotient, complete that exact sample first and then attach either a proper factor or written norm-one quaternion lifts and exact norm-N normalizers. This is a coupling with the completed finite sample; no unchanged residue law is asserted after conditioning on the absence of a later factor exit. It is not a polynomial tilt of an unspecified quinary rational-point law. The existing [joint physical shell theorem](/tmp/rumor-joint-polynomial-shell-tilts-and-quaternion-collinearity-discussion.md) concerns standard Hurwitz shells and is not silently transferred through an unknown Hamilton isometry here.

## 1. The exact unmarked finite source

The [unit-conic congruence source](/tmp/ramified-congruence-conditions-on-binary-hermitian-unit-vectors-discussion.md) acquires one point of x^2+d y^2=c and then uniformizes it by multiplication by A/bar(A), for a uniform unit A in (Z/N)[eta]/(eta^2+d). The quotient homomorphism has constant fibers and reaches the entire norm-one group at every odd prime power. Thus it gives the exact uniform law on T(c,d), without factoring N or knowing its cardinality. Unit rejection has expected polynomial cost; a seed point may be arbitrary because the final uniformization removes that dependence. Independent calls give the unmarked product law used below.

For analysis only, the cardinality is

    |T(c,d)|=N product_{p|N}(1-chi_p/p),
    chi_p=(-d/p),       |T(c,d)|>=phi(N)>=N/(L+1),       (1)

where L is the bit length of N. The count follows from p-chi_p points modulo p and p lifts per additional power. The last bound follows by ordering the distinct primes p_j>=j+1, giving product p/(p-1)<=omega(N)+1. No cardinality or factor list is computed by the algorithm.

## 2. Low Fourier modes over the unfactored modulus

For gcd(h,k,N)=1, additive orthogonality gives

    S(h,k)=sum_{(x,y) in T(c,d)} e_N(hx+ky)
      =N^-1 sum_{lambda modN} e_N(-c lambda)
                      G(lambda,h;N) G(lambda d,k;N),   (2)

where G(A,B;N)=sum_z e_N(Az^2+Bz). Every nonunit lambda contributes zero: some prime dividing lambda and N fails to divide h or k, and the corresponding Gauss factor vanishes. For unit lambda, completing squares and multiplying the odd-modulus Gauss factors gives exactly

    S(h,k)=(-d/N) Kl_N(-c,-(h^2+d^-1 k^2)/4).          (3)

The Gauss-product sign is independent of lambda, including at nonsquarefree N. The first Kloosterman parameter is a unit. Hence the all-modulus Weil bound yields

    |S(h,k)|<=tau(N) sqrt(N).                          (4)

This uses the bound analytically, not as a presumed algorithm for evaluating the Kloosterman sum. A primary statement covering all moduli and all parameter valuations is [Iwaniec--Kowalski, Corollary 11.12, equation (11.16)](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14). The vanishing and Gauss reduction in (2)--(3) are explicit, so no primitive-mode condition has been omitted.

Suppose every prime divisor of N exceeds max(H,16). Then every nonzero mode with max(|h|,|k|)<=H is primitive in the above sense. Also

    tau(N)<=N^(1/4),                                  (5)

because e+1<=2^e<=p^(e/4) for p>=17. Combining (1)--(5), each normalized Fourier coefficient in that box has absolute value at most (L+1)N^(-1/4).

The two-dimensional Erdos--Turan--Koksma inequality therefore bounds the anchored box discrepancy Delta of the canonical points (x/N,y/N) by

    Delta<=C[H^-1+(L+1)N^(-1/4) B_H^2],
    B_H=2+bitlength(H).                               (6)

Here and below C is one fixed effective positive integer absorbing the standard two-dimensional constant and the elementary harmonic-frequency sum. It is independent of every input. Its value can be fixed once from the usual trigonometric approximation proof. For the precise discrepancy interface see [Gunturk, Theorem 3.5, equation (3.11)](https://math.nyu.edu/~gunturk/thesis_CSG.pdf#page=25); the reciprocal-frequency sum in two dimensions is O((1+log H)^2). This is a bound for the actual uniform finite measure, not a claim that it is the continuous box measure.

## 3. A relative polynomial Gram bound with a paid gate

For one operand let f be any complex polynomial of degree at most D in each of X,Y, and put

    Z_box(f)=integral_[0,1]^2 |f|^2,
    K_D=(D+1)^4,       V_D=24(D+1)^8.

The tensor shifted-Legendre basis gives

    sup_[0,1]^2 |f|^2<=K_D Z_box(f).                   (7)

Indeed the one-variable reproducing-kernel diagonal is at most sum_{j=0}^D(2j+1)=(D+1)^2. The same expansion and the derivative identity for Legendre polynomials give the Hardy--Krause variation estimate

    Var_HK(|f|^2)<=V_D Z_box(f).                       (8)

For completeness, shifted P_j has sup at most one and derivative sup at most j(j+1). Cauchy--Schwarz in the orthonormal expansion therefore bounds sup|f| by (D+1)^2 sqrt(Z_box), each first derivative by D(D+1)^3 sqrt(Z_box), and the mixed derivative by D^2(D+1)^4 sqrt(Z_box). Applying the product rule to |f|^2 and summing the two boundary derivative integrals and the mixed derivative integral proves (8), with room in the stated constant. Two-dimensional integration by parts against the anchored distribution function then gives error at most Delta times (8).

Choose

    H=max(17,ceil(8 C V_D)),
    A=8 C V_D (L+1) B_H^2.                            (9)

If N<A^4, enumerate the finite torus pairs and their fixed-r Cartesian product, test the norm congruences, and sample the exact rational weights. This costs polynomial work in D,L and the coefficient data because N itself is then bounded by the written polynomial A^4. It detects EMPTY exactly, including a nonzero polynomial that vanishes on the finite set.

Otherwise test divisibility by the primes at most H; this numerical inventory is polynomial in D. A proper divisor is a valid factor output. On the remaining branch N is rough enough for (5), and (6),(9) give Delta<=1/(4V_D). Thus, with the deliberately weaker convenient constants,

    (1/2) Z_box(f) <= E_T |f|^2 <= (3/2) Z_box(f)       (10)

for EVERY coefficient vector f. The gate uses no unknown arithmetic data. Testing primes, and the exact small-N inventory, are substantive charged parts of the all-input contract.

## 4. Exact joint rejection and lifts

Tensoring the positive Gram inequalities (10) across fixed r operands gives

    2^-r Z <= E_(product T_i) |F|^2 <= (3/2)^r Z,
    Z=integral_[0,1]^(2r) |F|^2.                      (11)

The full pointwise envelope is K_D^r Z by the tensor reproducing kernel. Z is an exactly computable rational number from the written coefficients and ordinary box monomial moments. If Z=0, F is identically zero and EMPTY is correct. Otherwise propose independent uniform torus points and accept with the EXACT rational probability

    |F(x1/N,y1/N,...,xr/N,yr/N)|^2 /(K_D^r Z).         (12)

The expected number of proposals is at most 2^r K_D^r. Every coin and polynomial evaluation has polynomial bit cost in the charged numerical degree, fixed r, logN and coefficient data. No exact weighted finite normalizer is evaluated or assumed. Equation (12) acquires a genuinely joint positive law; it is not a sequence of unexplained conditional resamplings.

For the native order, acquire a trace-zero generator eta of E=O/J with eta^2=-d, d a unit. A point on T(1,d) is the unit residue x+y eta. Choose a written lift to O/N O by HNF; its reduced norm is one modulo N because reduced norm factors through E. Apply the [exact native-unit residue lift](/tmp/exact-native-quaternion-normalizers-from-smooth-quinary-targets-discussion.md), holding EACH ACCEPTED residue fixed, to obtain either a proper factor or an exact rational norm-one quaternion v_i with that residue and native-unit denominators. Multiplying by one acquired exact norm-N normalizer j0 gives j_i=j0 v_i. Thus, whenever the lifts are returned, the actual quotients j_i^-1 j_j have exactly the previously sampled relative residues. Keep the completed residue tuple in the output together with its factor-or-lift outcome. Its unconditional joint law is the proved finite law; conditioning on a possibly residue-dependent factor exit is not licensed to preserve that law. The internal lift randomness is otherwise unrestricted.

If canonical trace rather than canonical half-trace is the desired polynomial coordinate, use T(4,d) and lift (x+y eta)/2. Then x is the actual trace modulo N. This avoids treating the wrapped map [2x]_N as a low-degree real polynomial. The corresponding norm-one residue is still held fixed during the exact lift.

## 5. A concrete trace selector and its numerical degree

On the large branch, (7),(11) give for EVERY event A in the finite product

    Pr_F(A)<=2^r (D+1)^(4r) Pr_unmarked(A).             (13)

This bound is uniform over input-dependent coherent coefficients. For a fixed critical trace tau with tau^2-4 a unit, each native local norm-one torus has at most two points of that trace modulo p; all-power fixed-trace fibers have at most two points as well by simple-root lifting. On balanced squarefree N=pq, a full trace value therefore has at most four points among (p-chi_p)(q-chi_q) points. An any-prime trace or norm-gcd incidence has unmarked probability O(1/p+1/q). The same statement applies to a fixed written relative-trace test between two operands: condition on the other operand, and multiplication by its unit residue permutes the uniform torus. Put Q_N=(log N)^(1/4)(log log(N+3))^(3/4). Equation (13) therefore prevents this fixed-r polynomial tilt, at D=exp(O(Q_N)), from making these particular events occur with quarter-scale probability on balanced rough inputs. It is not a statement about every possible use of the resulting tuples.

There is an entirely explicit exact selector, but its NUMERICAL degree is large. In the canonical-trace convention T(4,d), for a named tau in {0,...,N-1}, put

    L_tau(X)=product_(0<=j<N, j!=tau)
                    (X-j/N)/(tau/N-j/N).             (14)

At the finite grid it is one on trace tau and zero on every other trace. The positive weight |L_tau|^2 therefore performs exact trace conditioning whenever that finite fiber is nonempty; otherwise the finite algorithm reports EMPTY. Its degree is N-1, and its coefficient list and the algorithm's numerical-degree price are not quarter-size. In fact, on balanced squarefree N the number of represented canonical traces is at least |T|/4. Any nonzero UNIVARIATE exact selector for one represented trace must vanish at all the other represented traces, so its degree is at least |T|/4-1=Omega(N). This last degree argument is only for a univariate exact trace selector, while (13) is the stated broader positive-joint scope.

For the earlier normalizer coupling, tau=-(A^2+B^2)/(AB) with A,B,A^2-B^2 units. A draw with that trace gives the primitive idempotent (A+B v)/Trd(A+B v) in the residual etale quotient modulo N, not an exact rational quaternion idempotent. Formula (14) shows that this selection format is actually supported, with its full numerical degree and enumeration cost; no cheap equality oracle is inferred. Signed fine aggregate normalizers, rational sharp filters, and alternative incidence contractors remain distinct. All work was symbolic, with no arithmetic experiments, executable mathematical tests, archive edits or Git operations.
