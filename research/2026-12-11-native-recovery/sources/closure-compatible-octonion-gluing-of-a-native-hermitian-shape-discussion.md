# Closure-compatible octonion gluing of a native Hermitian shape

LOCAL static source. Supply a positive integral Hermitian matrix H=A+theta B in M_3(O), with det H=1, O=Z[theta], theta^2=-n, n=2M and M odd. The free native shape sources acquire this input. There is a polynomial expected-bit algorithm that embeds its ACTUAL Hermitian space and lattice in the standard rational octonions, with an integral norm-one Cayley basis and with theta acting by RIGHT multiplication by a written primitive integral octonion of norm n. The algorithm chooses a closure-compatible gluing. It does not assert this property for an arbitrary previously selected gluing, or infer a factor or new ideal-class relation.

## Multiplication and conventions

Use h(x,y)=bar(x)^t H y, anti-linear in the first variable, and the standard determinant volume form. The Hermitian vector product is

    x cross_H y = H^(-1) overline(x cross_E y),

where cross_E is the ordinary coordinate cross product. On K direct-sum K^3, K=Q(theta), use

    (a,x)(b,y)=(ab-h(x,y), y bar(a)+x b+x cross_H y).       (1)

This is the Hermitian construction of an octonion algebra, with norm a bar(a)+h(x,x), conjugation (a,x)->(bar(a),-x), and identity (1,0). These conventions and the composition theorem are exactly [Petersson, Sections 3.6-3.7, printed p. 4, crediting Thakur](https://www.fieldsinstitute.ca/programs/scientific/11-12/exceptional/Alb.-alg.-Ottawa-2012-Vii-new.pdf#page=4). The theorem is used over Q, where K is etale; no etaleness of the integral order at ramified primes is asserted.

Since H^(-1) is integral over O, the old lattice C_0=O direct-sum O^3 is closed under (1). RIGHT multiplication by theta is coordinatewise theta multiplication. Thus on the old rank-six component it is the complex structure of the [rank-seven gluing source](/tmp/rank-seven-gluing-of-free-native-hermitian-shapes-discussion.md), while it sends 1 to theta and theta to -n. This fixes the side of multiplication throughout.

Write H^(-1)=C+theta D, with C symmetric integral and D skew integral. Reduction modulo n gives

    det A=1,    C=A^(-1),    D=-A^(-1) B A^(-1).           (2)

Modulo theta, (1) becomes the associative rank-four algebra Q_A over R=Z/nZ with product

    (a,u)*(c,v)=(ac-u^t A v, a v+c u+A^(-1)(u cross_E v)). (3)

Its conjugation is (a,u)->(a,-u), and its norm is q(a,u)=a^2+u^t A u. Associativity and composition follow directly from the three-dimensional cross-product identities and det A=1. At odd primes it is the split quaternion algebra. At two its norm polarization is degenerate; the explicit algebra and bilinear form, rather than an etale or Azumaya assertion, are used below.

## Acquiring the appropriate free right ideal

Construct a free rank-two RIGHT ideal W of Q_A which is totally isotropic for the bilinear form diag(1,A), and which satisfies

    bar(W) W=0.                                           (4)

Over Z/MZ, use the paid unit modular norm solver from [mixed and ramified stability](/tmp/mixed-and-ramified-quadratic-stability-in-hurwitz-lattices-discussion.md) to find a primitive vector w of norm zero in the four-dimensional form q. The same diagonalization and unit-vector selections as in the rank-seven source apply, and one coordinate can be fixed to one. Put W=w Q_A and compute its image and a free basis by Smith/HNF operations. Locally the quaternion algebra is a two-by-two matrix algebra, and a primitive determinant-zero matrix over Z/p^a has Smith type (1,0). Its right ideal is therefore free of rank two. This proves the global image is a free direct summand, without acquiring a factorization of M. Its norm is zero, its bilinear pairing is zero because two is invertible, and (4) is the identity adj(X)Y=0 for matrices in one minimal right ideal. These facts hold at every odd prime power, not only over fields.

At two, A is nonsingular symmetric of dimension three. It is congruent to I_3: splitting off a norm-one vector leaves I_2 or the alternating hyperbolic plane, and [1] direct-sum H_2 is congruent to I_3 via the orthogonal decomposition of (1,1,1) in I_3. Every invertible change of coordinates over F_2 has determinant one and preserves the volume convention. In the resulting algebra write the imaginary basis as i,j,k. It has i^2=j^2=k^2=1 and ij=k, jk=i, ki=j; multiplication is commutative in characteristic two. The plane

    W_2=span(1+i, j+k)

is an ideal, has W_2^2=0, and is bilinear-isotropic for I_4. For example multiplication by i fixes its two generators, while multiplication by j or k exchanges them. Their self-products and mutual product are zero. Transport this explicit plane back through the constant-size coordinate change.

CRT combines the odd and dyadic bases into W. It has the three properties above over R. This is a chosen right-ideal ruling, not an independent uniform choice between the two orthogonal rulings at hidden odd primes.

If M=1, skip the odd-modulus construction and use only W_2.

## Exact closure, including the imaginary correction

Lift W by ordinary INTEGER four-vectors w=(c,v), and define

    C_W=C_0 + theta^(-1) W.                              (5)

Different lifts modulo n change (5) by elements of C_0. The old-times-glue and glue-times-old products belong to theta^(-1)C_0. After multiplying by theta and reducing modulo theta, they are respectively w*x and w*bar(x) in (3). Both lie in W because W is a right ideal. This proves closure for mixed products, with no associativity assumption on the octonion algebra.

For two integer lifts w=(c,v), w'=(c',v'), formula (1) gives

    (w/theta)(w'/theta)=-(R_0+theta Q_0)/n,
    R_0=(cc'+v^t A v', -c v'+c'v+C(v cross_E v')),
    Q_0=(v^t B v', D(v cross_E v')).                       (6)

Condition (4) and (2) imply R_0=0 modulo n. To handle the remaining term, write B=[b]_cross, so Bx=b cross_E x, and put d=c v'-c'v. The vector part of bar(w)*w'=0 is

    v cross_E v'=A d mod n.

Using (2) in the imaginary correction gives the EXACT modular identity

    Q_0=(-d^t A b, A^(-1)(d cross_E b))
        =(0,d)*(0,b) mod n.                              (7)

But (0,d)=c w'-c'w belongs to W, so (7) lies in W. The rational part of (6) is in C_0, and -theta Q_0/n=Q_0/theta is in the glue. This proves C_W C_W subset C_W. The argument includes the dyadic component and arbitrary powers in M; it divides by neither two nor a hidden prime. It also identifies the term that a norm-only gluing argument would have missed.

## Integral Cayley basis and retained embedding

The norm lattice of C_W is the rank-seven gluing lattice orthogonally summed with Z times the identity. Indeed theta^(-1)(c,v) has ordinary coordinates (0,-v,-c)/n in the old rank-seven part. Bilinear isotropy of W makes this lattice integral. Its index over C_0 is n^2, so its determinant is one. The identity remains a norm-one orthogonal direct summand. Apply the exact fixed-dimensional shortest-vector standardization of the rank-seven source to its complement. This acquires an orthonormal integral basis

    1,e_1,...,e_7

and retains all original embeddings. Closure now has a strong finite consequence: the product of two basis units has integral coordinates and norm one, so it is another signed basis unit. Choose distinct imaginary basis units a,b. They generate the quaternion algebra with a^2=b^2=-1, ab=-ba; the four vectors 1,a,b,ab are orthonormal signed basis vectors. Choose another basis unit c perpendicular to their span. The Cayley-Dickson basis

    1,a,b,ab,c,ac,bc,(ab)c

is orthonormal, lies in C_W, and is a signed permutation of the acquired basis. Its multiplication is the fixed standard octonion table, up to the explicitly checkable choice of right/left Cayley-Dickson convention. Thus a finite exact table check supplies an actual algebra isomorphism to the standard integral Lipschitz octonions, not just a norm isometry or an unspecified conjugacy oracle.

Under this isomorphism theta is a written pure integral octonion alpha, Norm(alpha)=n. It is primitive by the free-glue primitivity argument in the rank-seven source. The transported matrix Gamma is exactly RIGHT multiplication R_alpha in the resulting Cayley basis. The original Hermitian lattice O^3, its volume convention, the quadratic subalgebra Q(alpha), and every input embedding remain written inside this standard algebra.

## Invoice and scope

All dimensions are fixed. The modular norm calls, unit-vector retries, integer kernels, Smith forms, rational products, fixed-dimensional shortest vectors and finite table checks have polynomial expected bit cost in log n and the written H. No norm factorization, principalization, regulator, independent hidden-prime ruling choice or large octonion-order search is used. Arbitrary odd powers are allowed. The output gluing is deliberately chosen to satisfy closure; an arbitrary earlier Gamma need not have this property in the same multiplication law.

Every choice depends only on the public canonical shape and fresh public randomness. The private-half transcript remains intact. The result is an acquired algebraic realization, not an additional independent class relation. In particular, a spinor/triality label requires its own fixed normalization before it can be identified with a principal line or a native ramified cut. No factor probability or all-input quarter-cost factoring conclusion is inferred here.

ROOT independently checked the odd-prime closure by a determinant-one first-order Hermitian trivialization and the dyadic ideal construction. The direct identity (7), which avoids that local trivialization, and the exact side-of-multiplication convention were checked in paired discussion. No experiments, executable mathematical tests, archive edits or Git operations were used.
