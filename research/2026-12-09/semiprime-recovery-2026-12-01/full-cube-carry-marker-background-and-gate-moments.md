# The full-cube carry marker: a paid background and the retained endpoint term

This temporary note concerns the actual local carry tests in `/Users/sasha/rumor/semiprime-recovery-2026-12-01/mixed-defect-certificates-for-endpoint-carry-counts.md`, lines 7–22. It extends that note's legal-carry soft-partition identity (lines 81–98) to the full physical carry domain. No arithmetic target, numerical fixture, or simulation is used. The result computes the entire background of a marked partition, but does not acquire its remaining divisor-count term or prove a quarter-cost factoring algorithm.

## 1. Actual domain and marked transitions

Let N>=9 be odd, let L be its binary length, and put T=2^L. Partition the L public bits of N into m blocks of lengths k_j>=1, with M_j=2^(k_j), K_j=sum_(i<=j) k_i, and

    N=sum_j 2^(K_(j-1)) w_j,       0<=w_j<M_j.

Fix an odd a in a written interval I contained in [3,floor(sqrt(N))]. The physical internal carries z_1,...,z_(m-1) range over ALL integers in [0,T), while z_0=z_m=0. There is no additional simultaneous guard requiring every internal carry to be less than a.

The actual Boolean block check is

    b_j(C,D)=sum_(0<=q<M_j) 1{qa+C-M_j D=w_j} 1{0<=C,D<a}.

For legal C the selector q is unique and the next carry is the permutation

    D=[(C-w_j) M_j^(-1)]_a.

Let P_j^0 be its T-by-T matrix, with rows indexed by the outgoing carry and columns by the incoming carry, padded by zero on all illegal indices. The product P_m^0...P_1^0 sends zero to [-N 2^(-L)]_a. Its (0,0) entry is therefore D_a=1{a|N}. This includes even or zero individual block words.

Give a failed block the mark t_j and a successful block the weight one. Its full physical transition is

    Q_j=t_j J_T+(1-t_j)P_j^0,

where J_T is the all-ones matrix. The true endpoint-conditioned partition is

    Z_a(t_1,...,t_m)=(Q_m...Q_1)_(0,0)
      =sum_(z_1,...,z_(m-1) in [0,T)) prod_j [b_j+t_j(1-b_j)].

## 2. Exact two-state background

Write A=[0,a) and B=[a,T). Over the rationals, decompose the carry-vector space into the span of 1_A,1_B, the legal zero-sum subspace, and the illegal zero-sum subspace. Each Q_j preserves these subspaces. On span{1_A,1_B}, in that ordered basis, it acts by

    M_j(a) = [ 1+(a-1)t_j    (T-a)t_j ]
             [ a t_j        (T-a)t_j ].

Indeed a legal row of P_j^0 has exactly one legal nonzero entry, and an illegal row has none. On the legal zero-sum subspace Q_j acts by (1-t_j)P_j^0; on the illegal zero-sum subspace it is zero.

Set U(a)=M_m(a)...M_1(a) and beta=prod_j(1-t_j). Decompose the endpoint vector as

    e_0=1_A/a+(e_0-1_A/a).

The first summand contributes U_(1,1)(a)/a at the final coordinate zero. The second contributes beta(D_a-1/a). Consequently

    Z_a(t_1,...,t_m)=B_a(t_1,...,t_m)+beta D_a,                (1)
    B_a=(U_(1,1)(a)-beta)/a.                                 (2)

The rational decomposition is only a proof device. Formula (2) is an integer polynomial before any modular reduction. Regard a,T,t_1,...,t_m as indeterminates. At formal a=0, every M_j is upper triangular with upper-left entry 1-t_j. Thus U_(1,1)(0)=beta, and

    B_a belongs to Z[a,T,t_1,...,t_m],    degree_a B_a<=m-1.   (3)

In particular (1) is valid over every coefficient ring after polynomial construction. It does not require inverting a when a is a nonunit in that ring.

For m=1 the formula gives Z_a=t_1+(1-t_1)D_a. If every t_j=1 it gives Z_a=T^(m-1), the size of the physical internal-carry domain. If every t_j=0 it gives Z_a=D_a. These checks include the case with no internal carry.

## 3. Acquiring the full interval background

For the single cyclic marker take t_j=X for every j. Compute the 2-by-2 product over Z[a,X], with T=2^L supplied in binary. Its degrees in a and X are at most m. The numerator in (2) has zero constant coefficient in a; division by a just shifts its a-coefficients. There are O(m^2) coefficient positions per matrix entry, and their bit heights are polynomial in mL+m log(m+1). Successive multiplication by the displayed matrix, affine in each of a and X, therefore costs polynomial bit work in m,L.

Sum B_a(X) over odd a in I by computing the integer power sums sum_(odd a in I) a^r for 0<=r<m. Expanding a=2u+1 and using the telescoping identities for (u+1)^(r+1)-u^(r+1) computes these sums in polynomial bit work in m and the endpoint lengths. All exact divisions by r+1 take place in the integers before reduction modulo the output ring. No modular inverse of r+1 or of a is assumed.

Thus the polynomial B_I(X)=sum_(odd a in I) B_a(X) is actually acquired in polynomial bit work, and

    Z_I(X)=B_I(X)+(1-X)^m D_I(N),
    D_I(N)=#{odd a in I:a|N}.                                (4)

The same construction works for prescribed integer marks t_j, or prescribed rational marks with their coefficient heights charged, by retaining only the polynomial in a. It does not assert polynomial materialization of every coefficient for m independent formal marks.

For H=2^ceil(log2(m+1)), the polynomial Z_I has degree at most m<H. Its image in R[X]/(X^H-1) therefore has the same coefficient of X^0. At X=0 every M_j equals diag(1,0), so B_I(0)=0, and that coefficient is exactly D_I(N). The marker module has rank H=O(m), but its small rank alone does not supply the uncomputed full partition.

## 4. What numerical marker evaluations retain

Take integer marks, or 2-adic integer marks specified to sufficient precision, and put c=v_2(beta)=sum_j v_2(1-t_j), with v_2(0)=infinity. Formula (1), after summing over the same I, gives the following exact statements modulo 2^nu.

* If c>=nu, the actual partition equals the constructed background modulo 2^nu. It contains no residual dependence on D_I(N).
* If c<nu, subtracting the background and dividing by 2^c recovers D_I(N) modulo 2^(nu-c), after inverting the odd part of beta. No stronger count residue follows from this identity alone.
* If every t_j is even, beta is odd. A supplied partition modulo 2^nu then recovers D_I(N) modulo the same modulus with no precision loss.

In particular a common odd marker x=1+2t has c=m v_2(1-x)>=m unless beta=0, so precision nu<=m erases the target contribution exactly. This is an actual all-carry-domain identity, not a general claim that normalized cyclic-marker coefficients require a guard. The formal cyclic marker still retains the target, and even numerical markers would retain it if their partitions were supplied at the stated price.

## 5. Separation from quadratic gate-error readings

The b_j above are whole-block checks, including both local range comparisons. They are not being assumed to be quadratic polynomials in their physical bits. In contrast, a written Boolean gate circuit has quadratic binary errors f_i(w), whose values are lifted to the integers 0 or 1. Its different marker polynomial is P(X)=sum_w X^(sum_i f_i(w)).

For that gate polynomial and 0<=r<=g, the coefficient A_r of u^r in P(1+u) is sum_w binom(sum_i f_i(w),r). Let G_S=sum_w(-1)^(sum_(i in S) f_i(w)), an exact quadratic Boolean Gauss sum. Orthogonality and exchanging the finite subset sums give

    A_r=2^(-r) sum_(t=0)^r (-1)^t binom(g-t,r-t)
                              sum_(|S|=t) G_S.               (5)

Each G_S has polynomial bit cost by binary quadratic-form elimination, as proved in `/Users/sasha/rumor/semiprime-recovery-2026-12-01/affine-quadratic-conditioning-of-multiplication-phases.md`, lines 7–19. Computing each subset once acquires all r<nu moments in [sum_(0<=t<=min(g,nu-1)) binom(g,t)] poly(number of wires,g,nu) bit work, using exact integer numerators and the exact divisions in (5); moments with r>g are zero. At odd x, only r<nu contribute to P(x) modulo 2^nu. This is a paid low-precision source for the gate-error marker. It does not evaluate the whole-block partitions in (1), and neither source supplies coefficient zero of the other marker by a change of terminology.

The new paid component here is B_I. The outstanding arithmetic operation remains acquiring the residual endpoint term in (4), or a different complete contraction within the all-input quarter budget.
