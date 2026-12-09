# Small-modulus four-square completions and quaternionic affine shells

9 December 2026. No arithmetic experiment was used. This supplies an exact constrained-shell operation with a numerical modulus invoice, and a quaternionic application whose cost is polynomial in the numerical squared norm of the constraint. It does not supply the generic long-vector conditional at the all-input quarter-exponent budget.

The geometric dependency is [the four-square flatness source](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md), 16782 bytes, SHA256 `5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa`. Its full four-square terminal is [the exact full four-square terminal](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md), 11557 bytes, SHA256 `75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053`.

The new primary is Sardari, *Optimal strong approximation for quadratic forms*, arXiv:1510.00462v4, Theorem 1.6, equation (1.4), pages 3--4, and proof on pages 27--29: [version 4](https://arxiv.org/pdf/1510.00462v4). The verified primary PDF has 393672 bytes, SHA256 `724288e62b285ead31ad2aa0f039b6f73c56bf585f63a4d56337cff98a0b6205`.

## 1. An actual normalized four-square residue terminal

Given m>=1, an integer four-vector lambda modulo m, and binary n>=0, we can decide emptiness and sample exactly uniformly from

    R(n;lambda,m)={x in Z^4: |x|^2=n, x=lambda modm}        (1)

in expected work polynomial in the numerical m and log(n+2). No factorization of n is used. The numerical dependence on m is part of the theorem.

Put B=8m^2. Enumerate t modulo 8m in each of four coordinates and record |lambda+mt|^2 modulo B. Membership of n modulo B in this image is equivalent to solvability over Z_p for every p|2m. The test costs polynomial in m. At an odd p^nu||m put t=min(nu,min_i v_p(lambda_i)). If t=nu the image is p^(2nu) Z_p; otherwise its condition is n=|lambda|^2 mod p^(nu+t), by dividing by p^(2t) and lifting the primitive norm gradient. At 2 the all-zero class similarly has image 2^(2nu) Z_2. Otherwise divide by 2^(2t) and put k=nu-t. For k>=2 the primitive image is |lambda/2^t|^2+2^(k+1) Z_2. For k=1, if j=1,2,3 coordinates are odd the image condition is n/2^(2t)=j mod4; if all four are odd it is n/2^(2t)=4 mod8. These elementary lifting and parity tests are all determined modulo B. Primes outside 2m impose no local restriction on four squares. The test asserts local feasibility, not small-n global existence.

For odd n there are effective absolute constants C,c>0 such that

    n>=Cm^8 and local feasibility
       => |R(n;lambda,m)|/r4(n)>=c/[m^3(1+log_2 m)].       (2)

This is the uniform-modulus consequence of the cited primary, not a fixed-modulus asymptotic with an uncharged constant. For the fixed four-square form and a fixed real patch, Sardari gives main term S_(lambda,m)(n)n/m^3 and relative error O(m^(3/2)n^(-1/4+epsilon)), uniformly in n,m,lambda. Take epsilon=1/32 and increase C.

Odd common factors of n and m are allowed. Put g=gcd(m,lambda_1,...,lambda_4). Local feasibility forces g^2|n; division by g gives a primitive class modulo m/g. At each remaining odd prime of the modulus its normalized prescribed density is 1, whereas the unrestricted density is at most 1+1/p. If 2 divides m, an admissible odd-n class has prescribed 2-adic density 2 and unrestricted density 1. Jacobi's r4(n)=pi^2 n S(n), and the elementary prime-power comparison of sigma(n/g^2) and sigma(n), give (2). Also n/g^2>=C(m/g)^8. The primary's constants are effective; no exceptional-L-value estimate is used, since the unrestricted four-square singular series is explicit.

For odd n>=Cm^8, one unconditional uniform full-shell draw followed by the residue test has inverse-polynomial-in-m acceptance. Repeating yields the exact uniform conditional. For odd n<Cm^8, enumerate its full four-square shell and filter; this costs polynomial in m and decides emptiness. At n=0 check the unique zero vector.

Even norms reduce by explicit constant-fiber maps. Repeatedly, 8|n forces every coordinate even. Divide coordinates by two and n by four, pulling back the scalar congruence by gcd and exact division. This gives either no class or one class modulo a divisor of m; a large 2-power creates no class inventory.

The remaining norm is 2v or 4v, v odd. At 2v there are exactly two odd coordinates. The three perfect matchings give three disjoint bijections from the norm-v shell: on each matched pair apply H2=[1 1;1 -1]. The unique matching pairs the two odd outputs and the two even outputs. Each matrix has determinant of absolute value4. At 4v the three disjoint bijections are

    x=2y,                 x=H4 y,                 x=D H4 y, (3)

where H4 is the four-by-four Hadamard matrix and D negates its first output coordinate. Their images are all-even, all-odd with sum x=0 mod4, and all-odd with sum x=2 mod4. Inverses and parity prove bijectivity; determinants have absolute value16.

Smith form pulls the target residue through each map to at most16 classes modulo the current m. Test their odd-n local feasibility. When v>=Cm^8 and any is feasible, choose a map uniformly among the three, make ONE full uniform norm-v draw, map it and test the target. The three equal-sized disjoint images give every physical point the same proposal probability, and (2) gives inverse-polynomial acceptance. For small v list all images explicitly. Thus (1) includes exact emptiness before rejection and actual final-point selection.

Two useful consequences follow. Every nonempty fiber in (1) occupies at least c m^(-A) of its full shell for some absolute A,c, uniformly in n: use (2) for large odd cores, and the polynomial full-shell size for small cores. Also, if the odd core of n is at most W, the entire constrained fiber and its cardinality can be listed in polynomial(m,W,log(n+2)) work, regardless of its numerical 2-power.

## 2. The whole constrained-four-square shell

Let F(v) be a written integer-valued concave quadratic on Z^s with positive-definite negative quadratic part. Its completed-square data are rational:

    F(v)=R^2-(v-c)^t G(v-c),              G>0.             (4)

There is an exact uniform sampler, with emptiness detection, on

    {(v,x): |x|^2=F(v), x=lambda modm}                    (5)

in expected work (m(s+1))^(O(s+1)) polynomial in the written bit height. All output bits are charged. An integral affine starting coset may be substituted first. This statement is about the joint law, not normalized completion after an arbitrarily chosen prefix.

First branch v modulo 2B=16m^2 in every coordinate. These are disjoint affine charts. An integer-valued quadratic is periodic modulo B under such shifts, including odd Mahler binomial coefficients, so F modulo B is fixed on each chart. Discard a chart when the finite local image test fails. Every remaining integer prefix with nonnegative residual is locally feasible, a property preserved under later affine restrictions.

Use the dependency's disjoint flatness tree. Negative real radius discards a node; zero radius is checked exactly and never sent to a continuous proposal. At positive dimension let a2 be the minimum 2-adic valuation of F's nonzero Mahler coefficients and put W=R^2/2^a2. Fix an absolute threshold

    W0=C0(m+1)^A0(s+1),                                  (6)

large enough for Section1's large-odd-core bound after all even-map reductions.

When W<W0, enumerate the whole prefix ball. The Mahler full second and mixed differences show that every entry of G/2^(a2-1) is integral. Its nonzero lattice spacing is at least one, and the translated ball has radius squared2W. Packing gives at most (1+C sqrt(W))^s prefixes.

There is an explicit rank-exponential enumeration independent of large coordinate ranges. At every affine restriction the scaled Gram still has integral entries and minimum nonzero squared length at least one. The transference inequality lambda1(Lambda)lambda1(Lambda*)<=s implies that a shortest dual vector has length at most s. Hence the ball meets O(1+s sqrt(W)) integer levels of its primitive dual direction. Acquire that direction by exact SVP, list these levels, and parameterize each by Smith form; recurse through at most s levels. The work is s^(O(s))(1+sqrt(W))^(O(s)) polynomial in the bit height. These are the same paid SVP/SNF primitives used by the dependency. No output-sensitive enumeration black box is required.

Each enumerated residual has odd core at most F(v)/2^a2<=W. Section1 lists all its constrained four-square completions in polynomial numerical W. Keep the resulting full points, or their exact counts and finite lists. This branch is explicit and can certify emptiness; it never enumerates at the original large numerical norm.

When W>=W0, use the original thin/thick rule. A thin node branches into at most128s^2+1 affine hyperplanes and recurses. At a thick leaf the original parity-content proof supplies at least E/16 inner prefixes with

    F(v)>=R^2/(2s),  v2(F(v))=a2,
    E=vol B_s(R(1+1/(128s)))/sqrt(det G).                 (7)

Their odd cores are at least W/(2s), large enough for Section1. All are locally feasible by the initial freeze. Their constrained-completion fraction is at least c m^(-A). This pays the extra residue rejection and proves the thick leaf nonempty, without evaluating a representation number.

At dimension zero use Section1 to discard an empty residue fiber. For a retained positive residual n let W_point be its odd core; at n=0 take W_point=1. Such point leaves may use the ticket below. Small-core point fibers can instead join the exact lists.

## 3. A single global mixture and one completion attempt

Let L be a common bit-length bound for every positive residual on the initial charts; rational real maxima and the written heights supply one. At each thick leaf acquire E<=Ehat<=4E as in the dependency and give it rational weight W Ehat. A retained ticket point has weight W_point and Ehat=1. An explicitly enumerated block of H actual full points has weight H/(24L). Let Z be the sum of these weights. No components means the original shell is empty.

Choose a component proportionally to its rational weight. At a thick leaf make the E/Ehat coin and exactly one expanded-ball proposal with Voronoi rounding. Discard a negative residual. For positive n=2^t o make the original Jacobi ticket of mean r4(n)/(24LW); at zero use1/(24LW). On ticket success make exactly ONE unconditional full uniform four-square draw of n and test the residue. Every failure restarts the entire component mixture. There is no internal retry inside a normalized residue conditional.

Every acceptable full point of this thick leaf has one-attempt probability

    (W Ehat/Z)(E/Ehat)(1/E)
       [r4(n)/(24LW)][1/r4(n)] = 1/(24LZ).              (8)

Ticket point leaves give the same identity with E=Ehat=1. An exact finite block draws uniformly from its H listed points, also giving (H/(24LZ))/H=1/(24LZ). Charts and tree branches are disjoint, so this proves exact uniformity on the entire shell.

The thick-component success probability is at least1/[C L(s+1)m^A], by (7), the original Jacobi lower bound and the residue fraction. A retained ticket point has the same inverse-polynomial type of bound because its fiber is nonempty. Exact finite components succeed immediately. Every mixture therefore has inverse-polynomial acceptance. This charges all retries, final-point selection, and rare work inside the full four-square sampler. The dependency's unchanged exact-bit proof handles geometric proposals and volume coins. Initial charts, flatness tree, small-W enumeration and coefficient heights give

    (m(s+1))^(O(s+1)) poly(written bit height).           (9)

## 4. Quaternionic affine constraints, all cosets included

Identify R^r with r/4 quaternion blocks, and put H(z,U)=sum_j z_j conjugate(U_j). Given integral U!=0, b and T>=0, consider

    H(z,U)=b,          |z|^2=T,          z in Z^r.        (10)

Here r>=8 is a multiple of four. Set S=|U|^2. The real matrix A_U satisfies A_U A_U^t=S I4. Integer linear algebra finds the affine integer solutions or proves none. Its full homogeneous kernel L_U has rank d=r-4 and covolume at most S^2.

Acquire an exact shortest vector w!=0 of L_U in 2^(O(r)) polynomial bit work. Minkowski and the elementary Euclidean-ball volume bound give

    m=|w|^2<=d S^(4/d).                                  (11)

The integral quaternionic line {qw:q in Z^4}, with LEFT multiplication in every block, lies inside L_U and has Gram m I4. Here q ranges over ordinary integral-coordinate quaternions, not automatically the larger Hurwitz order. Let K={z in L_U:H(z,w)=0} and acquire its integral basis B_K; its rank is r-8. Define

    Lambda=m K+{qw:q in Z^4}.

For z in L_U the vector mz-H(z,w)w is integral and lies in K. Hence

    m^2z=m[mz-H(z,w)w]+[mH(z,w)]w belongs to Lambda,

so [L_U:Lambda]<=m^(2d). Hermite/Smith form lists all actual affine cosets at this numerical cost. No shell witness is required.

For a coset representative z_c, every point is uniquely

    z=z_c+m B_K v+qw.                                    (12)

Set rho=H(z_c,w) and X=mq+rho. Orthogonality gives

    |X|^2=F_c(v),                X=rho modm,
    F_c(v)=m(T-|z_c|^2)+|rho|^2
             -2m^2<z_c,B_Kv>-m^3|B_Kv|^2.               (13)

This is an integer-valued concave quadratic with positive metric at positive prefix rank. At rank zero it is one four-square residue terminal. Its completed-square maximum is m(T-|b|^2/S), independent of the coset; thus mT bounds every nonnegative residual. Negative real radius proves the original problem empty.

Run Sections2--3 jointly on all cosets, with one global component list and a common ticket range. Formula(12) is injective by its orthogonal variable summands; affine cosets are disjoint and exhaustive. An accepted X gives the integer q=(X-rho)/m and exactly one original z. We therefore acquire the exact uniform law on ALL of (10), including emptiness, in expected work

    (mr)^(O(r)) poly(written bit height)
       <=r^(O(r)) S^(O(1)) poly(written bit height).      (14)

For U=0, b!=0 is empty; otherwise use the acquired unrestricted integer-sphere source. Every coset, prefix mixture, scalar guard and final coordinate is charged.

There is a computable refinement. Smith form gives D=[Z^4:A_U Z^r] and the exact kernel covolume V=S^2/D. Replacing its upper bound S^2 in Minkowski gives m<=d V^(2/d), and the same algorithm costs r^(O(r)) V^(O(1)) polynomial bit work. This covers large U when its saturated kernel covolume is small; no additional hypothesis about such covolumes is inferred for generic inputs.

## 5. Scope for the shared-frame reverse conditional

This applies to the reverse equation in [the shared quaternion frame source](shared-quaternion-four-frame-shells.md).

After conjugating the unknown quaternion blocks, C(c)^t u=-a0 has exactly form(10). No physical coordinate was added and no zero block was imposed on the supplied long vector. This is a whole reverse conditional whenever its numerical S invoice is affordable, rather than the earlier witness-relative internal subfamily.

At quarter rank r=O(Q/log(Q+2)), Q=(log N)^(1/4)(log log N)^(3/4), (14) fits exp(O(Q)) when log S=O(Q), or more generally log V=O(Q). In particular S=poly(log N), or V=poly(log N), is covered. A generic long tail has S comparable to N, with no small-V guarantee; then (14) has numerical polynomial dependence on N and does not meet the target. The result neither proves that an iterated rank reduction retains affordable S or V nor supplies a useful mixed N-discriminant event. The all-input classical quarter-exponent factoring goal remains open.

The 15146-byte predecessor (SHA256
`f056dd543f8952ff7d6b7c8983c7f28f869c2e8681c030327b63f65f7e6217c8`)
received complete author, ROOT, primary-source, and independent structured-frame
reviews. Subsequent reviewed changes clarify the two-adic density and kernel
notation, add the computable covolume refinement, and specify polynomial size
in log N. The final review draft is 15621 bytes, SHA256
`37a307b0daea4a4a3d066fc1c9cbd73a1e9aa42e06fce9dc5ee40df786dd2b36`.
Publication changes only status, reference links, and this receipt.
