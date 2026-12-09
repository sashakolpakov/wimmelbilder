# Full two-row Hurwitz frames with odd determinant

9 December 2026. Publication manuscript. For every positive binary integral Hurwitz Hermitian matrix G of ODD Moore determinant delta, this note acquires the exact uniform law on ALL C in O^(2 by 2) with C* C=G in expected polynomial bit work, without factoring delta or the central content. It also gives a literal equal-point raw ticket. The output is Hurwitz-valued; simultaneous physical Lipschitz coordinates, a prescribed-column conditional, and a useful factor statistic are separate questions. No arithmetic experiment was used.

The [central-content source](full-two-row-hurwitz-frames-from-central-content.md),6440 bytes,SHA256 `84adae9aada16f0ad73e8949403ccd414265fe3a7c65f9a037df995281cdaa31`, remains unchanged. We reuse the finite two-plane graph classification and the overlattice-to-frame map of [the small-first-norm source](two-row-hurwitz-frames-with-a-small-first-norm.md),15135 bytes,SHA256 `ccb0c621933a6e13f56d69c89af0ca5e831b0e5962eb1bb79cf604dac8f831c0`. The new operations are an unfactored odd discriminant decomposition and a direct global divisor mixture. Right O-modules are used throughout; h(x,y)=x* y is conjugate-linear in x.

Put G=[[A,q],[conjugate(q),B]], delta=AB-|q|^2>0. Let S=O^2 with this Gram, D=S#/S, and let its perfect Hermitian pairing take values in delta^(-1)O/O. Integer HNF/SNF computes D, its right-O action and its pairing. Its order is delta^4 and delta D=0. These are exact finite modules, not infinite local objects.

## 1. Acquiring the split quaternion chart

Let R=Z/delta Z. The case delta=1 is trivial and may be handled directly. The [primitive-seed source](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md),Section1, acquires a primitive Hurwitz quaternion alpha of norm delta in expected polynomial bit work for EVERY odd delta, including repeated prime factors. It does not require a factor exit. Form the left module

    E=O alpha/delta O.                                  (1)

At each p^e exactly dividing delta, primitivity says that alpha is not in pO. In the split local matrix algebra its Smith invariants are therefore1,p^e. Thus E is free of rank two over R. This is a correctness argument using primes, not an instruction to find them.

An additive SNF of E gives an explicit R-basis: its only nontrivial invariant factors are delta,delta. Left multiplication by the four Hurwitz basis elements gives matrices in M_2(R). The resulting map

    rho: O/delta O --> End_R(E)=M_2(R)                  (2)

is an isomorphism, since locally it is the standard action on the free two-dimensional column module. Its inverse is computed by the fixed-size modular linear system for its four basis images. Quaternion conjugation becomes matrix adjugation, reduced norm becomes determinant, and reduced trace becomes matrix trace. These identities follow locally, or directly from the reduced characteristic polynomial. All written bases and maps have polynomial bit height. Reducing(2) modulo any divisor k of delta gives the corresponding split chart modulo k without factoring k.

## 2. Alternating Smith decomposition of the discriminant

Use(2) to let e_ij denote the four matrix units acting on D on the right. Set V=D e_11. As an additive group it has order delta^2 and at most four generators. For x,y in V, the matrix of their pairing has only its(2,1) entry potentially nonzero, because conjugate(e_11)=e_22. Define beta(x,y) in delta^(-1)Z/Z by that entry. More explicitly, apply rho to delta h(x,y), read its(2,1) entry modulo delta, and divide by delta.

The form beta is alternating: adjugation changes the sign of e_21, and h(x,x) is scalar. It is perfect by the Morita equivalence furnished by the explicit matrix units. An elementary check of perfectness is also available: if beta(x,V)=0, its pairings with V and V e_12 vanish, hence h(x,D)=0 and x=0. Thus finite alternating Smith reduction applies to a fully written finite abelian group and pairing.

Here is a factor-free algorithm for that reduction. Take an element x of maximum additive order b from an SNF basis. Perfectness makes beta(x,.) have exact order b. Bezout applied to its values on the written generators finds y with beta(x,y)=1/b. Since b is the exponent of V, both x,y have order b; they span a nondegenerate (Z/b)^2. For any z, its unique orthogonal correction is

    z_perp=z-[b beta(z,y)]x+[b beta(z,x)]y.              (3)

The bracketed coefficients are integers modulo b. This splits the group exactly, with no division by an untested residue. The remaining group has at most two generators and a perfect alternating pairing, so it is (Z/a)^2 for some a dividing b. Repeat the same operation there. Orders give

    a|b, a b=delta.                                    (4)

A trivial summand a=1 is permitted. Every operation is integer SNF, rational pairing evaluation, or Bezout in rank at most four. In particular no prime decomposition of a or b is used.

For a symplectic pair x,y of order j with beta(x,y)=1/j, put v=x+y e_12 in D. The two cross terms in h(v,v) are respectively e_22/j and e_11/j; the two self terms vanish. Therefore vO is cyclic O/jO with scalar generator norm1/j. Distinct symplectic pairs give orthogonal Hermitian modules. We have acquired, including its actual source coordinates, the exact isometry

    D = (O/aO, generator norm1/a)
          perpendicular (O/bO, generator norm1/b).      (5)

Norm equalities here are in Q/Z, which is exactly the discriminant pairing. The paired generators, their O-actions and the inverse map are verified by finite normal forms. This supplies a global version of local odd-prime diagonalization, without finding its primes and without assuming that the original first norm A is a unit.

## 3. All maximal isotropic labels

Write t=b/a. Define H(1)=1 and, for odd k,

    H(k)=k^3 product_(p|k)(1-p^(-2)).                   (6)

This notation is for the count only; the algorithm will not evaluate its Euler product. For a maximal isotropic right module M in(5), take its intersections K,L with the two displayed cyclic summands. The finite perfect-pairing graph argument shows that the remaining part is the graph of an anti-isometry K_perp/K --> L_perp/L. Conversely these intersections and that anti-isometry determine M uniquely.

Their common quotient is cyclic O/kO for a unique k|a. Put g=a/k. The cyclic ideal classification gives exactly sigma(g) choices for K and sigma(tg) choices for L. Each quotient has generator norm1/k. For example, a Hurwitz quaternion z of norm g represents K by numerator ideal k conjugate(z)O modulo a; conjugate(z) generates K_perp/K. Uniform norm-g quaternions give uniform such ideals with exactly24 unit fibers. The other intersection uses a quaternion of norm tg in the same way.

There are H(k) anti-isometries between the quotients. In the chart(2) modulo k they are matrices of determinant-1, a torsor for SL_2(Z/kZ). Their uniform law is explicitly acquired. Draw a first column(u,v) uniformly until gcd(u,v,k)=1; find Bezout coefficients c,d with uc+vd=1; a uniform second column of determinant1 is (-d,c)+s(u,v), s uniform modulo k. Multiply by diag(-1,1) and invert the chart. The first-column acceptance is product_(p|k)(1-p^(-2))>1/2. At k=1 all modules and choices are trivial.

Thus, conditional on g, independent exact uniform K,L and anti-isometry give every label at that g the same probability, and the number of labels is

    w(g)=sigma(g) sigma(tg) H(a/g).
    F(a,b)=sum_(g|a) w(g).                             (7)

The classification covers all maximal isotropics, including nonfree and nonprimitive strata. A free symplectic orbit alone would miss some of these when delta has repeated prime factors.

## 4. A direct divisor mixture without factoring

Put L_a=bitlen(a)>=1 and L_b=bitlen(b)>=1. A reusable harmonic coin with a public cutoff L chooses j uniformly from0,...,L-1, chooses n uniformly in[2^j,2^(j+1)), and accepts with probability2^j/n. Before any divisibility requirement it has mass1/(Ln) at each n<2^L. Hence, if z<2^L, requiring n|z gives exact probability sigma(z)/(Lz).

One raw attempt consists of the following independent finite operations.

* Use the harmonic proposal with cutoff L_a to propose g, and require g|a. Its mass is1/(L_a g).
* Run a fresh harmonic divisor coin for z=g with cutoff L_a.
* Run a fresh harmonic divisor coin for z=tg with cutoff L_b.
* Put k=a/g, draw U,V uniformly modulo k, and require gcd(U,V,k)=1.

The last probability is H(k)/k^3. Therefore the exact accepted mass of g is

    [1/(L_a g)] [sigma(g)/(L_a g)]
       [sigma(tg)/(L_b t g)] [H(k)/k^3]
       = w(g)/(L_a^2 L_b t a^3).                      (8)

Every coin has a rational implementation and polynomial bit cost. Failed attempts terminate immediately. Neither a divisor list nor sigma nor H is evaluated. The g=1 term alone gives total success at least

    sigma(t) H(a)/(L_a^2 L_b t a^3)
       >=1/(2 L_a^2 L_b).                              (9)

Consequently retrying(8), then making the conditional choices of Section3, gives an exact uniform maximal isotropic module with polynomial expected work. The formula(8) also remains a useful unnormalized equal-label ticket.

## 5. Actual frames, exact point mass and invoice

Lift the selected module M into S# to form the integral unimodular overlattice S'=S+M. A concrete rational realization of S is obtained from quaternions alpha,beta of norms A,delta:

    s_1=(alpha,0),
    s_2=(alpha q/A,beta conjugate(alpha)/A).             (10)

Their Gram is G. HNF writes S' in that realization. The fixed-rank Hurwitz standardization from the cited two-row source maps S' isometrically onto O^2. Apply it to the two original columns and multiply by an independent uniform ambient automorphism. There are24^2 times2=1152 such automorphisms.

Every frame determines its unique pulled-back ambient overlattice. Each overlattice gives exactly1152 frames, because the ordered columns span the full rational quaternion plane and hence have trivial ambient stabilizer. Thus

    #F_2(G)=1152 F(a,b),                                (11)

and the normalized algorithm is exactly uniform on the whole frame set. Combining one attempt(8) with the conditional label and ambient choices gives EACH individual frame the written one-attempt mass

    1/[1152 L_a^2 L_b t a^3]
       =1/[1152 L_a^2 L_b a^2 b].                      (12)

The point ticket has total success(9). This prices final point selection, not just representation numbers or one constructed embedding.

All module dimensions are at most eight over Z. Their moduli divide written integers of polynomial bit length; all normal-form and rational-standardization operations have fixed dimension. Uniform Hurwitz norm draws are polynomial expected bit operations, uniformly over their retained norms at most b. The modular torsor has constant expected retries, and(9) is inverse polynomial. Overall expected bit work is polynomial in the written bit length of G. Every rare branch of the underlying norm sampler is charged by its source. There is no numerical a,b,delta, or content inventory.

The restriction to odd delta is essential to this proof: O/2^eO is not a split matrix ring. The frozen central-content source still supplies its stated dyadic cases. Neither this theorem nor its raw ticket fixes one column of C. Conditioning on a large prescribed column remains a separate normalized fiber operation.

## 6. The diagonal count and its content statistic

For G=N I_2 with odd N, (5) has a=b=N and t=1. The whole frame count and raw point scale become

    #F_2(N I_2)=1152 sum_(g|N) sigma(g)^2 H(N/g),
    raw mass=1/[1152 bitlen(N)^3 N^3].                 (13)

There is a direct physical interpretation of this divisor mixture. For the first column u in O^2 define its O-content by h(u,O^2)=qO and g=|q|^2. Then g|N, and u=w conjugate(q), where w is O-primitive and |w|^2=N/g. Changing q by a right unit and w by that same right unit leaves u unchanged, giving exactly24 decomposition fibers.

For odd n, the full Hurwitz two-quaternion sphere has48 sigma_3(n) points. Indeed Jacobi's eight-square identity gives16 sigma_3(n) integral points. Multiply the two quaternion coordinates independently on the left by uniform Hurwitz units, giving24^2 phase choices per integral source point. Every target pair has exactly one odd-norm quaternion and one even-norm quaternion. For the odd-norm coordinate exactly8 of the24 inverse unit phases give integral coordinates; for the even-norm coordinate all24 do, since an even-norm Hurwitz quaternion is integral. Hence every target has exactly8 times24=192 preimages. The target count is24^2/192=3 times the integral count. The identity r_8(n)=16 sum_(d|n)(-1)^(n+d)d^3 is printed on page2 of [Gritsenko--Wang](https://arxiv.org/pdf/1710.10025). Decomposing by O-content gives P*sigma=48 sigma_3, so the number of O-primitive vectors is

    P(n)=48 H(n).                                      (14)

This follows primewise from the geometric sums and extends multiplicatively. Therefore the number of first columns with content g is48 H(N/g) sigma(g). For each such first column, its orthogonal O-line has a generator of norm N/g; this is the primitive rank-two kernel/coarea identity. It has exactly24 sigma(g) second columns of norm N. Thus under the uniform full-frame law the actual content distribution is

    Pr(content=g)=sigma(g)^2 H(N/g)
                     /sum_(d|N) sigma(d)^2 H(N/d).      (15)

In particular, for squarefree N=pq the local probability that p divides the content is

    eta_p=(p+1)^2/[H(p)+(p+1)^2]
         =(p+1)/(p^2+1).                              (16)

The p and q events are independent by multiplicativity. A proper content gcd consequently occurs with probability eta_p(1-eta_q)+eta_q(1-eta_p), of order1/p+1/q on balanced inputs. The new full-frame supplier therefore does not automatically turn this particular statistic into a useful factor receiver. No claim is made against other statistics or subsequent coupled operations.

Review receipt: author, ROOT and independent structured-frame whole reads passed the complete13888-byte predecessor, SHA2566d7980b130ccbc0b405ed70648368aaebb9e303b28cf5155dce46150e1cc2576. ROOT and the independent reader then checked the complete sole192-fiber clarification to14257 bytes, SHA2563b92b3d351b2e12b9922ef69668ddf917ff11333ddae65f494159fa20b678e65. The independent reader verified all frozen dependency pins and reopened the primary Jacobi identity. Publication changes only the opening status and this receipt. The complete final bytes were read back and local links checked; frozen predecessors remain unchanged.
