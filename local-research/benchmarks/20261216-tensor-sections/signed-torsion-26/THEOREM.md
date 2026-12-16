# Signed two-torsion tensor and its comparison group

Assume n=pq with distinct odd primes, and choose D=t²−4 of Jacobi symbol −1 and coprime to n. Put L=bitlength(n) and E=2^(L+1)(n²−1)lcm(1,…,4096). At each r|n let χᵣ=(D/r), Gᵣ be the norm-one subgroup of the quadratic étale algebra Fᵣ[I]/(I²−D), and dᵣ=(r−χᵣ)/gcd(r−χᵣ,E). Gᵣ is cyclic of order r−χᵣ. The residual groups Gᵣ^E have odd coprime orders dₚ,d_q. Indeed, any common prime power dividing the two unpowered orders divides n²−1, since p≡χₚ, q≡χ_q modulo that prime power. This removes its entire minimum valuation on passage to the two E-th power groups.

## Curve coordinates and group values

In the rank-two algebra modulo n, sample A,B independently uniformly and condition on A+BI being invertible. This is implemented by testing A²−DB² for a common divisor and retrying a nonunit; a proper divisor is already a verified split. The ratio z=(A+BI)/(A−BI) is uniform on the product of the two norm-one groups. In the split case the quotient on the two multiplicative coordinates is onto, with scalar fibers. In the nonsplit case conjugation is Frobenius and the image of w ↦ w^(1−r) has r+1 elements. Chinese remaindering gives independent native outputs. Equivalently these are uniform Cayley projective directions with the norm poles removed, since all admissible directions have equally many vector representatives at both primes.

Writing z=u+vI gives u²−Dv²=1. The elliptic curve y²=x(x²−2u x+1) has the public rational two-torsion point (0,0), and its two other nonidentity two-torsion abscissas are z and z⁻¹. The curve is nonsingular at r precisely when v≠0 there. The experiment checks these discriminants separately. If v is zero on both sides, the original algebraic group sample is retained and labeled degenerate. Over a nonsingular input the tensor of multiplication by Xᵢ^E in the h coordinate algebras of the complementary torsion pairs has native eigenvalues ∏ zᵢ^(E εᵢ), εᵢ∈{±1}. This is an abscissa multiplication operator on genuine 2-torsion sections.

Globally opposite sign vectors describe reciprocal values with the same identity event. Taking one sign per half as positive gives 2^(h/2−1) half products per side when h is even. With the two relative orientations there are H=2^(h−1) distinct full sign classes. If the two half products have abscissas x_L,x_R and I-coefficients y_L,y_R, the native residues satisfy x_L=x_R exactly when either the two group elements or one and the inverse of the other coincide. For s=±1 the gcd of n,x_L−x_R,y_L+s y_R returns all prime divisors where the full word of orientation s is the identity. Retaining both choices also detects a split when the abscissa equality holds on the whole modulus with opposite native orientations. A determinant shared at both primes alone does not guarantee a proper factor. Each reported word in the benchmark is multiplied out directly in the quadratic algebra and verified by division.

## Fixed-input bound for independent origins

For one sign class its product is Haar in the residual product group. Its probability of equaling the identity at exactly one native prime is

    u = 1/dₚ + 1/d_q − 2/(dₚ d_q).

Any two distinct sign classes are independent: choose an agreeing slot and a disagreeing slot after selecting representatives. The resulting exponent minor is ±2, invertible on both odd native groups. The independent pair is Haar even after conditioning on all the other origins. Writing C for the number of proper classes, E[C]=Hu and E[C²]=Hu[1+(H−1)u]. Cauchy–Schwarz gives

    Pr(C>0) ≥ Hu/[1+(H−1)u].

This holds for every input with the indicated prime factors, with no distributional assumption on those factors. It is an ideal random-stream bound. The finite benchmark fixes a SHAKE seed and does not infer probability from that deterministic replay. Keeping all raw group samples avoids conditioning this bound on nonsingular curves; a proper singularity is independently charged.

## Exact one-origin comparison and joint bound

When every slot is z^(2^i), the possible absolute sign exponents are exactly 1,3,…,B with B=2^h−1. If the residual local orders of z are eₚ,e_q, the comparator succeeds exactly when min(eₚ,e_q)≤B and the orders are not both 1. This follows by taking the smaller odd order as an exponent and using gcd(eₚ,e_q)=1. Consequently when the first retained z is not globally the identity a completely clear trace product certifies eₚ,e_q>B. For independent uniform native components its success probability is

    1 − (1−sₚ)(1−s_q) − 1/(dₚ d_q),
    sᵣ = dᵣ⁻¹ ∑_{e|dᵣ, e≤B} φ(e).

An independent arm and a same-origin comparator can share the very first local group sample without assuming the outcomes are independent. Let m=2^(h−2) for h≥2, and put J_m(x)=mx/[1+(m−1)x]. Condition on the first retained element x. Among the remaining h−1 slots, fix one sign positive to get m pairwise independent Haar products Y; their inverses give the other orientations xY and x/Y. If both local coordinates of x are nonidentity, each has odd order, so xᵣ and xᵣ⁻¹ differ. The two proper-hit events then have intersection probability 2/(dₚ d_q), consisting exactly of the oppositely matched local coordinates. Their union per Y has probability v=2u−2/(dₚ d_q). For x=(1,1) the union probability is u. Repeating the second-moment argument on these m pairs proves

    Pr(both arms fail) ≤ (1−sₚ)(1−s_q)[1−J_m(v)]
                         + (1−J_m(u))/(dₚ d_q).

The first summand is zero when either sᵣ=1, and v is required only on its nonempty branch. The same-origin comparison derives all of its slots from the first honest sample. Thus it has the same native groups as the independent experiment, with a different known success law. Strong success bounds when the residual orders are small say nothing by themselves about the frequency of those orders on the 28 challenges.

For a strictly elliptic independent-arm statement, a singular slot itself reveals a factor unless the original group element was globally +1 or globally −1. These two scalar elements together have raw Haar probability 2/[(p−χₚ)(q−χ_q)]. Thus the probability of a verified setup split or an honest nonsingular h-curve tensor with a proper sign word is at least J_H(u)−2h/[(p−χₚ)(q−χ_q)]. This last correction applies to the independent slots. Any recurrent singularities of the same-origin control are logged separately.

## Selecting a neighboring local group

The run fixes the first eligible trace. In a separate random-trace variant, choosing a public uniform t and imposing the same two Jacobi conditions tests either native torus sign with constant probability on rough inputs. For e,f in {±1}, the number of t modulo r away from ±2 with χ(t−2)=e and χ(t+2)=f is (r−2−eχ(−1)−f−ef)/4. To verify the mixed term, the conic y²=t²−4 has r−1 affine points by factoring (t−y)(t+y)=4, hence ∑χ(t²−4)=−1. The single-character terms follow by removing the two endpoints. For n=pq the two requested Jacobi symbols force e_q=e_p, f_q=−f_p. Thus each orientation of χₚ(D)=eₚfₚ has conditional probability 1/2+O(1/p+1/q), and the trial acceptance is bounded below on rough moduli. This covers a promise on either neighbor without assuming the deterministic first trace selects it. It does not supply such a promise on the challenge panel.
