# Exact relative Picard classes and native triangle relations

LOCAL symbolic research note. Two supplied primitive integral pure quaternions of the same norm and the same dyadic orientation determine their exact relative quadratic ideal class in polynomial bit work. The output includes a written invertible ideal and its literal quaternion conjugator. Consequently every sampled native triangle gives an explicitly principal compatible ideal relation, without factoring the conjugator norm. This is a positive inverse to the already acquired class action. It does not acquire a class square root, a class-group order, or a useful ramified two-torsion draw.

The relative ideal and its composition law are classical: [Ellenberg–Michel–Venkatesh, Sections 3.4–3.10 and Proposition 3.5](https://math.stanford.edu/~akshay/research/gg.pdf) give the squarefree intertwiner-module construction. ROOT proposed the present algorithmic use. The additions recorded here are its explicit factor-free fixed-rank implementation, the local proof for primitive seeds at odd nonmaximal places, and integration with the actual sampling source. That source is [exact sampling on prescribed and paired three-square shells](/tmp/exact-sampling-on-prescribed-and-paired-three-square-shells-discussion.md), 18915 bytes, SHA256 `d9339c874efe48602fbb32460a6228a8cf736cededa50f5d04512b0a94371072`. All mathematical checks were symbolic; no arithmetic experiment, Git operation, or archive mutation was used.

## 1. Literal inverse action

Let H be the Hurwitz order in the rational Hamilton quaternions. Supply primitive integral pure z and w with z²=w²=−n, n>0. Thus n is 1,2,3,5 or 6 modulo eight. Put K=Q(z) and O=K∩H. In abstract coordinates θ²=−n, the order is Z[θ] if n=1 or 2 modulo four, and Z[(1+θ)/2] if n=3 modulo eight. The last branch has two dyadic orientations: they are the two roots of X²+X+1 obtained by reducing (1+z)/2 in H₂/P₂=F₄. Require z,w to have the same orientation in this branch. At n=2N or 34N with odd N this restriction is automatic.

Choose

    γ=z+w                         if w≠−z;
    γ=v, 0≠v∈Z³, v·z=0           if w=−z.                 (1)

The second choice is made by crossing z with an appropriate coordinate unit. If z has only one nonzero coordinate, take another coordinate unit. In all cases γz=wγ, 0<Nm(γ)≤4n, and its coordinates have O(log(2n)) bits. The antipodal choice is only used when the required dyadic orientations agree.

Compute the rank-two lattice

                     I(z,w)=(Hγ)∩K.                     (2)

This is an exact rational HNF intersection in dimension four. Its abstract coordinates use θ↦z. The claimed output identities are

             I(z,w) is invertible over O,
             H I(z,w)=Hγ,
             γzγ⁻¹=w.                                   (3)

Thus its Picard class acts on the literal seed z to give the literal output w, before any final random Hurwitz-unit conjugation. The construction needs no factorization of n or Nm(γ).

## 2. Local proof, including odd nonmaximal places

At every odd prime ℓ, Hℓ≃M₂(Zℓ). The matrix for z is nonscalar modulo ℓ. Indeed its trace is zero, so a scalar reduction would be zero; that would put the entire pure vector in ℓHℓ and contradict primitiveness. A nonscalar two-by-two matrix over Fℓ has a cyclic vector. Lift this vector to Zℓ: the resulting companion basis is unimodular. The same argument applies to w. Both matrices therefore have a companion basis for T²+n, giving a unit uℓ∈Hℓ× such that uℓ z uℓ⁻¹=w. It follows that

           aℓ=uℓ⁻¹γ∈Kℓ×,
           Hℓγ=Hℓaℓ,
           (Hℓγ)∩Kℓ=aℓ Oℓ.                              (4)

The last equality uses optimality Oℓ=Hℓ∩Kℓ and multiplication by the centralizer element aℓ. This proves local principality even when Oℓ is nonmaximal; no local prime factorization is used by the global algorithm.

At two, H₂ is the maximal order of the quaternion division algebra. Its nonzero left fractional ideals are its valuation ideals. If n=1 or 2 modulo four, K₂ is ramified and O₂ is its maximal order. The valuations of elements of K₂× attain every quaternion-ideal valuation. Choose a₂∈K₂× with the valuation of γ. Then u₂=γa₂⁻¹ is a Hurwitz unit, and (4) follows. This is an existence proof of the local lattice equality, not an instruction to compute a₂.

If n=3 modulo eight, K₂ is unramified and K₂× attains the even quaternion-ideal valuations. Conjugation by a quaternion uniformizer induces the nontrivial automorphism of F₄; unit conjugation acts trivially there. The equality γzγ⁻¹=w and the stipulated matching orientations force the valuation of γ to be even. Again (4) follows. On opposite orientations the parity is odd and the extension equality in (3) need not hold; the unqualified contraction cannot be used as an inverse Picard action there.

Localizing (2) commutes with this finite lattice intersection. Equation (4) at every finite prime proves invertibility and H I=Hγ globally. The actual certificate is checked by HNF equality and I(O:I)=O. These checks and the construction have polynomial bit cost at fixed ranks two and four. The prime-by-prime argument proves their success; the implementation does not enumerate primes. This is consistent with the standard optimal-embedding description in [Voight, Chapter 30](https://jvoight.github.io/quat-book.pdf), but (4) supplies the needed local proof directly.

## 3. Compatible principalizers for any finite native bank

Let z₀,…,zᵥ₋₁ be supplied primitive vectors of norm n in one dyadic orientation. For every named directed edge i→j choose γᵢⱼ by (1) and compute Iᵢⱼ by (2), always pulling the ideal back to the same abstract quadratic algebra θ²=−n. This abstract identification is essential; ideals embedded in different quaternion centralizers cannot simply be multiplied as quaternion lattices.

Composition is literal. Transporting Iⱼₖ from the zⱼ embedding to the zᵢ embedding by γᵢⱼ gives

           H (Iᵢⱼ Iⱼₖ) under θ↦zᵢ
                          =H γⱼₖγᵢⱼ.                    (5)

For a triangle put

                       δ=γₖᵢγⱼₖγᵢⱼ.                    (6)

It commutes with zᵢ, hence belongs to Kᵢ. Contracting (5) back to Kᵢ gives the exact quadratic-ideal equality

                       Iᵢⱼ Iⱼₖ Iₖᵢ=(δ).                (7)

Here δ is expressed in the abstract basis by solving a two-dimensional rational linear system. An arbitrary quaternion-unit choice in an edge generator must be accompanied by the corresponding literal target embedding; equation (7) uses the actual γᵢⱼ satisfying the written intertwining identity. Its numerator and denominator heights are polynomial in the input heights. More generally, every closed path has the principalizer obtained by multiplying its conjugators in reverse path order. Products of path length r have O(r log(2n)) unreduced quaternion bit height, so there is no unpriced compact-principalizer assumption.

An economical bank fixes a root z₀, uses its v−1 tree edges, and adds any desired chords. Each chord supplies one explicit fundamental-cycle relation by (7). For the rank count use one variable per unoriented edge; reverse traversal uses the inverse ideal and γᵢⱼ⁻¹. If a reverse edge is computed separately by (1), retain its explicit principal correction obtained from γⱼᵢγᵢⱼ. For e total unoriented named edges in a connected graph, the formal incidence kernel has rank e−v+1. The cycle construction acquires all these compatible relations in O(e poly(log(2n))) bit work if paths are kept short, for example by a star tree; more general written path lengths are charged explicitly.

This rank is also the precise scope of the automatic relations. If Cᵢ=[I₀ᵢ], then [Iᵢⱼ]=Cⱼ Cᵢ⁻¹. After the cycle relations, v−1 formal vertex classes remain. The finite order of the actual Picard group guarantees additional relations, but the native triangles do not acquire them merely by being numerous. Factoring edge norms, decomposing edges into a common prime-ideal base, discovering support coincidences, or acquiring class powers can give additional data; each is a separate operation. In particular (2) does not output a factorization of Nm(γ).

## 4. The antipodal class is a measured square coset

In a branch where z and −z have the same dyadic orientation, let c(z)=[I(z,−z)]. Under a Picard action C sending z to w, negation is anti-equivariant: a conjugated ideal acts after identifying θ with −z. Consequently

                         c(w)=c(z) C⁻².                  (8)

Thus this polynomial-time operation acquires the entire relative square-class statistic carried by the antipodal intertwiner. It does not normally acquire an element of Pic(O)[2]. Although a perpendicular pure γ has scalar square, applying it twice conjugates the quadratic ideal on the second step; the resulting ideal relation is between an ideal and its conjugate.

Equivalently, the oriented orthogonal-plane class has image in a single coset of 2 Pic(O), with fibers of size |Pic(O)[2]| on the Picard torsor, not on the literal signed coordinate set. This identification and fiber statement appear in the squarefree setting in [Ellenberg–Michel–Venkatesh, Section 4.2](https://math.stanford.edu/~akshay/research/gg.pdf). The identification needed here also follows directly: if I(z,−z) is computed using that same γ=v with v⊥z and v²=−h, then

                  H∩Kv=−h⁻¹ I(z,−z)v.                    (9)

Indeed k∈I means kv⁻¹=−kv/h∈H. Since Kv is exactly the pure perpendicular plane, (9) identifies its norm form with the normalized norm form of I. Together with (8) and the acquired Picard torsor this gives the coset and fiber claim also for the odd nonmaximal orders covered here. With the convention in (3), the covariance is (8). Equal antipodal-class keys for two supplied vectors therefore give a class C with C²=1, which can be tested by definite binary-form reduction. Obtaining useful equal keys at the target budget is not supplied by the inverse action or by (8). Also, at n=3 modulo eight, negation changes the F₄ orientation and is not an action of the same Picard torsor.

## 5. A concrete arithmetic record from a sampled conjugator

For comparison with direct coordinate readouts, write γ=a+v, h=Nm(γ), e=v·z and w=γzγ⁻¹. Quaternion multiplication gives

                h(z·w+n)=2(e²+a²n).                      (10)

At n=2N or 34N this yields h(z·w+n)=2e² modulo N. If γ came from the original class sampler, its ideal norm may already have the sampler's factored support. Formula (10) is then an explicitly verified congruence with one factored multiplier. If γ instead came from (1), its norm is merely a written integer; in the non-antipodal case h=2(n+z·w), e=n+z·w and a=0, so the displayed square identity is tautological. In neither case does (10) supply a factorization of z·w+n or an independent square root of a public residue modulo N. An additional relation that eliminates these remaining arithmetic factors is still needed for this route to yield a factor.

## 6. Exact productive readout after a perpendicular-class match

For an explicit receiver let N be odd composite and n=2N. The literal order has discriminant −8N, which need not be fundamental. Given a written class C with C²=1, reduce its primitive positive binary form. A reduced ambiguous form has b=0, |b|=a, or a=c. The last two cases cannot have discriminant of exact two-adic valuation three: if a=c then (a−b/2)(a+b/2)=2N, impossible by parity; if |b|=a, primitivity and D=a(a−4c) give valuation two or at least five when a is even, and valuation zero when a is odd. Hence the form is [a,0,c] with ac=2N, gcd(a,c)=1 and a≤c. Thus a is a unitary divisor of 2N. Compute gcd(a,N). It is a proper factor unless a=1 or a=2, since a≤√(2N)<N for N>2. These two exceptions are respectively the principal class and the known class of the ramified ideal above two. In particular the class action by a norm-two Hurwitz conjugator is not a productive new ramified bit.

All of this readout is polynomial bit work on the supplied C, including repeated odd prime powers. The unitary decompositions of 2N, identified only by interchanging a and c, give exactly 2^ω(N) distinct reduced diagonal classes. A uniform class in Pic(O)[2] therefore escapes the two known exceptions with probability at least one half when N has at least two distinct prime factors. Pure powers are recognized separately. The paired label 34N has the same receiver after stripping a known factor 17 from N: apply the argument to 17N and test gcd(a,N). At most four diagonal classes involve only the known support {2,17} on one side, while there are 2^{ω(N)+1} classes; the same one-half bound holds. Handle the fixed finite range N≤34 directly.

Equivalently, a uniform second torsor point in a prescribed antipodal-class fiber would suffice, via (2) and (8). The existing source samples the entire torsor; it does not sample that fiber. Completing a fixed binary perpendicular lattice inside Z³ has a discriminant gluing choice: the supplied embedding gives one such choice, while a distinct productive choice remains to be acquired. This is a concrete remaining sampler/relation target, not an additional operation supplied by the present note.

## 7. Odd-index support from a matched primitive-label bank

There is a further acquired Monte Carlo operation, including nonsquarefree inputs. On the nonempty paired shell at n and 17n, retain only primitive vectors and their primitive proper ideal classes from the descriptor stage. Strip powers of four first as in the source; retain these known powers separately. Conditional on each returned label, the written class is exactly uniform in the Picard group of its literal quadratic order. Odd prime powers in that order's discriminant are retained; no maximal-order replacement is made. This is a quadratic Picard-group statement, with no automatic transfer to a higher-degree growing-order or mixed-signature class receiver.

Primitive rejection is inexpensive in the full paired law. For a stripped admissible norm s=d f², where d is squarefree and f is odd, let χ be the fundamental quadratic character of Q(√−d). The order class-number formula applied to h(O)/w(O) gives the following local factor in the ratio of primitive to all representations, at pᵃ exactly dividing f:

       [pᵃ−χ(p)pᵃ⁻¹] /
       [1+Σⱼ₌₁ᵃ (pʲ−χ(p)pʲ⁻¹)]  ≥ 1−1/p.               (12)

This includes χ(p)=0 and the exceptional base fields, because the order unit index cancels in h/w. The contents preserve the Gauss branch. Multiplying (12) gives

      r₃ᵖʳⁱᵐ(s)/r₃(s) ≥∏ₚ∣f(1−1/p)
                        ≥1/(1+ω(f))
                        ≥1/(1+log₂(2s)).                 (13)

For the middle inequality list the distinct primes increasingly and use pᵢ≥i+1. The same lower bound, with the larger size parameter, holds for the mixture. Run fresh IID calls to the paid paired sampler until the content is one. If its unconditioned mean cost is C, the resulting primitive-return sampler has finite mean cost Cₚᵣᵢₘ=C/ρ=poly(log(2n)), where ρ is its acceptance probability. This renewal calculation does not assume that call runtime is independent of its label or content.

Call this primitive-return sampler once to select a label ℓ. Retain its class, and then retain m further classes with the same label from fresh primitive-return calls. If qℓ is the label probability, the conditional mean additional work is m Cₚᵣᵢₘ/qℓ. Averaging over the first random label gives at most

                          2m Cₚᵣᵢₘ.                    (14)

For clarity, the cost of each next call is independent of the event that its preceding calls have not yet stopped; its own cost may be correlated with its own label. Summing expected costs over surviving calls proves (14). This is why fixing one label in advance is unnecessary. Conditional on the selected label, all retained classes are IID uniform in the same G=Pic(Oℓ).

Let H be the subgroup generated by these classes. For any nonzero homomorphism χ:G/2G→{±1}, the probability that m independent uniform classes all lie in its kernel is 2⁻ᵐ. Therefore

             Pr([G:H] is even) ≤(|G/2G|−1)2⁻ᵐ.          (15)

Indeed surjectivity onto G/2G is equivalent to G/H having odd order. A public upper bound log₂|G|=O(log(2n)) follows directly by counting reduced forms of the displayed discriminant, also for nonmaximal quadratic orders. Taking m=C₀ log₂(2n)+b with a sufficiently large explicit form-count constant gives failure at most 2⁻ᵇ and expected polynomial work in log(2n)+b. Nothing requires knowing |G|, its two-rank, or its invariant factors.

The returned ideals retain the source's factored leading coefficients. Enlarging their generated subgroup by any additionally acquired prime-ideal support preserves the odd-index conclusion. The lemma itself uses the whole invertible ideals and therefore does not require an unpriced prime-ideal decomposition at conductor primes. In the squarefree n=2N branch, a proper gcd of a sampled leading coefficient with N can already be returned; on the coprime branch the known norm factorization can be resolved into its ordinary local ideal factors. The same assertion is not silently transferred through unknown conductor primes for arbitrary powers.

This is a probabilistic odd-index support guarantee, not a certificate of that index, a relation-lattice presentation, or a principalization theorem. In particular the compatible native cycles of Section 3 still leave their vertex classes unresolved. The specific nonmaximal receiver of Section 6 applies to discriminants −8N and −136N; (15) does not extend it to arbitrary other orders or fields. A useful next operation must turn this actual sampled support into the required ramified relation, while paying any additional support resolution and relation acquisition.

The acquired gains are exact physical-to-class transport with compatible principal records, the measured antipodal square-coset map, and a polynomial-cost matched-label bank generating an odd-index subgroup with high probability. The outstanding all-input step is to use these records to acquire a productive ramified relation at exp(O((log N)^(1/4)(log log N)^(3/4))) expected cost. No such step, and no general obstruction to it, is asserted here.
