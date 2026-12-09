# Integralization with factored small-prime denominators

9 December 2026. Given a rational vector of integer squared norm and a supplied factorization of its denominator, this gives an explicit orthogonal integralization algorithm whose cost is polynomial in the numerical prime bases. It does not factor an unknown denominator, acquire a new norm representation, or supply a mixed discriminant action. No arithmetic experiment was used.

## 1. Output and invoice

Supply v=beta/D in Q^n, beta integral, with |v|^2 an integer, and

    D=2^(e_2) product_(p odd) p^(e_p)

with its prime bases and exponents. Let B bound the total written input length. There is a deterministic exact algorithm producing an orthogonal rational matrix R and Rv in Z^n, with all denominators of R supported on the supplied primes and2. Its bit work, output heights, and written transformation length are polynomial in

    n, B, 1+sum_(p odd) e_p p^5.                       (1)

Here p^5 is a NUMERICAL charge. A known factorization with a very large prime does not make (1) polynomial in log p. Before processing p, cancel common p-content from beta and D; every nontrivial step below therefore has a primitive numerator modulo p.

The algorithm uses finite-field orbit search in five coordinates, a rank-at-most-four integral unimodular neighbor, and final dyadic denominator reduction. Exact lattice basis arithmetic and fixed-rank shortest-vector computations are used only in rank at most four in the neighbor step.

## 2. A finite orbit with an explicit search cost

For n=5 let G_5 consist of coordinate sign changes, swaps, and the matrix H_4/2 on any four coordinates, where H_4 is a four-by-four Hadamard matrix. [Li--Ross--Selinger, Theorem3.5](https://arxiv.org/pdf/2106.01175) states that these generate the entire group O_5(Z[1/2]). This is an exact classical matrix statement; its proof reduces denominator exponents column by column.

For every odd prime p, the reductions of this group are transitive on the nonzero vectors of F_p^5 with any one prescribed squared norm. We justify the specific reachability needed here.

First the finite group Spin(sum5)(F_p) is transitive on such vectors. Witt extension gives an orthogonal map between two nonzero equal-norm vectors. Its determinant and spinor norm can both be corrected in the stabilizer of the target. If that target is anisotropic, its nondegenerate rank-four orthogonal complement represents every nonzero field element. If it is isotropic, choose a hyperbolic pair through it; the remaining nondegenerate rank-three space represents every nonzero field element. One or two reflections in this complement give the needed determinant and spinor-norm correction. An even reflection product with square spinor norm lifts to Spin by its Clifford product. This also covers norm zero, with the zero VECTOR excluded.

Second, the spin group of the positive rational form sum5 is connected, simply connected and absolutely almost simple. It is noncompact over Q_2: the form has the isotropic vector

    (1,1,1,2,sqrt(-7)),

since -7 is a square in Z_2. The strong-approximation theorem [Kneser--Platonov, as stated in Rapinchuk, Theorem2.3](https://library.slmath.org/books/Book61/files/70rapi.pdf), applied with S={infinity,2}, therefore permits any prescribed integral p-adic spin reduction while imposing integrality at every other odd prime. At odd p the unimodular spin group is smooth, so its finite-field elements lift p-adically. The resulting rational orthogonal image lies in O_5(Z[1/2]). This proves finite residue reachability. No effective archimedean strong-approximation algorithm is invoked.

For navigation, breadth-first search the orbit of the supplied vector in F_p^5 under the fixed generators G_5. There are at most p^5 states, with a constant number of edges per state. It returns an actual generator word of length at most p^5-1 reaching any desired reachable vector, in polynomial bit work in p^5 and log p. Thus the existence theorem is used only to certify that this finite search succeeds.

Every field element c has a primitive representation by sum4 over F_p: that four-dimensional form is split, so a hyperbolic plane already represents c with a nonzero vector. Consequently the search can stop at a state whose fifth coordinate is zero and whose first four coordinates are not all zero.

## 3. Concentrating the numerator and removing one odd prime

Suppose p divides the current denominator, and the current integral numerator beta is nonzero modulo p. If n>=5, choose four pivot coordinates containing a nonzero residue. For each remaining coordinate, use the five-coordinate search on that coordinate and the pivot. Its norm can be arbitrary modulo p. A successful word zeros the external coordinate and retains a primitive four-coordinate pivot. Earlier external zeros are untouched. After all n-4 blocks, an explicit dyadic orthogonal matrix G has concentrated the numerator modulo p into four coordinates.

Write gamma=2^a G beta with gamma integral, choosing a from the actual word. Then gamma is still primitive modulo p, every external coordinate is divisible by p, and

    |gamma|^2=4^a |beta|^2 is divisible by p^2.

It follows that the first four coordinates b_0 also have |b_0|^2 divisible by p^2. For n<=4, set G=I, a=0 and gamma=b_0=beta, and omit the five-coordinate stage. The same construction below works in its rank d=n<=4. If n=1 a nontrivial primitive odd-prime case is impossible.

In the block of rank d<=4 choose b congruent to b_0 modulo p^2, with coordinates in a fixed interval of length p^2. It is primitive modulo p and has |b|^2=0 modulo p^2. Form

    L_0={z in Z^d: b dot z=0 modulo p},
    Lambda=L_0+Z(b/p).                                 (2)

The lattice L_0 has index p in Z^d. The new generator b/p has order exactly p modulo L_0: pb/p=b lies in L_0 and primitivity excludes smaller positive multiples. Moreover its squared norm is an integer and its inner products with L_0 are integers. Hence Lambda is positive integral and unimodular. It contains b_0/p because b_0=b+p^2t and pt belongs to L_0.

Every positive integral unimodular lattice of rank d<=4 is isometric to Z^d by a constructive short-vector argument. Minkowski's ball bound gives squared minimum strictly below2 in these ranks, so integrality supplies a vector of norm1. Its inner products with all lattice vectors are integers, and it splits off an orthogonal Z summand. The orthogonal complement is again integral unimodular. Repeat to obtain an orthonormal basis E of Lambda. Exact shortest-vector search in these fixed ranks and Smith/Hermite form price the construction polynomially in the basis bits.

There is no large input-coordinate height in (2): b was reduced modulo p^2, and a basis of p Lambda is computed from integer columns of polynomial size in p. All basis bits are polynomial in log p. The orthonormal basis vectors lie in p^(-1)Z^d; their coordinates have absolute value at most1, so their written heights are also O(log p). Put P=E^t on the block and the identity elsewhere. Then P is orthogonal, its denominators divide p, and

    delta=P gamma/p is integral.                       (3)

Outside the block, (3) uses the already imposed p-divisibility. Inside, gamma_block/p belongs to Lambda and E^t maps Lambda to Z^d. Therefore

    P G v=delta/(2^a D/p).                             (4)

One odd-prime denominator exponent has decreased, and only powers of two have been introduced in compensation. Every step returns an actual rational orthogonal matrix, not just an existence certificate.

## 4. Heights, dyadic cleanup, and fixed frames

The concentration word has O(n p^5) generators. Its dyadic denominator exponent is at most that length, and applying it increases the numerator bit length additively by a polynomial in n,p^5 and the prior bits. The neighbor adds no prime except the p being removed. Across all odd-prime steps, their number is at most sum e_p, and the total added dyadic exponent is O(n sum e_p p^5). Common-content cancellations can only shorten this process. Matrix multiplication, exact verification, and the rank-four basis operations therefore obey (1).

After all odd primes have been removed the current vector is dyadic and still has integer squared norm. Write it as beta/2^s. If s>0, then |beta|^2 is divisible by4, so the number of odd coordinates is a multiple of four. In each four-entry odd block choose signs making all four entries equal to1 modulo4, and apply H_4/2. All resulting entries are even; previously even entries outside these blocks are unchanged. This lowers the common denominator exponent by one. Iterate, handling the zero vector immediately. There are at most the accumulated number of dyadic stages, with polynomial work per stage. This final step is the elementary denominator reduction underlying the cited generator theorem; it does not require the norm to equal1.

For any FIXED number s of supplied orthonormal rational vectors with factored common denominator, apply the same procedure to the first vector, send its resulting integral unit vector to a coordinate axis, and proceed in the orthogonal remaining coordinates. All later vectors vanish on fixed axes, so every subsequent transformation preserves them. Rank at most four uses (2) directly. Each completed column can at most add its charged odd exponents to those of another column; thus fixed s incurs only a constant-factor iteration of the polynomial height bound. This acquires a rational orthogonal alignment of the whole supplied frame, with support on the same supplied primes and2. It does not acquire the frame itself.

## 5. Arithmetic scope of the transport

The algorithm is useful when the charged numerical prime bases are small enough for the intended budget. For example, bases bounded by a polynomial in rank give rank-polynomial numerical work per denominator digit; bases bounded by exp(O(Q)) give exp(O(Q)) work for a fixed number of frames and polynomial written denominator exponents. Arbitrary binary primes do not satisfy that invoice merely because their factorization is supplied.

If every support prime is coprime to an odd marked norm N, each transformation is integral and invertible at every prime dividing N. It sends the marked vector to its output and preserves the inherited synchronized order-N discriminant identification. It is not a supplier of independent local signs. If a support prime divides N, the corresponding gcd is explicitly available and must be treated as such; this statement does not silently discard that case.

The proposal, the mod-p concentration improvement, and the neighbor construction were supplied by ROOT. The primary-supplier reviewer checked the finite spin orbit, the primary strong-approximation and generator contracts, the rank-four reduction, and the numerical inventory. No uniform random shell law, new frame, or all-input factorization follows from this deterministic integralization alone.

Review receipt: the complete 11068-byte draft, SHA256 `14baf2a5c2e2710632b7518a8262dd631525972a812ce79738418997a6e4401b`, received author, ROOT and independent structured-frame-agent whole-file passes. The independent reader also checked both linked primary theorem contracts. Finalization changes status, removes ambiguous zero-based PDF page labels while retaining theorem numbers and links, and adds this receipt; the mathematical proof is unchanged.
