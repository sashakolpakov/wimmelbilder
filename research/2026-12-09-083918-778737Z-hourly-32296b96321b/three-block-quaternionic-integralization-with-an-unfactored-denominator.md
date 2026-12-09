# Three-block quaternionic integralization with an unfactored denominator

9 December 2026. A supplied rational quaternion matrix with integral Hurwitz Gram matrix can be made Hurwitz-integral by one explicitly computed quaternion-unitary map when its ambient quaternionic rank is at most three. The common denominator is arbitrary and unfactored. One distinguished column can additionally be made integral in ordinary real coordinates while every other column stays Hurwitz-integral. No new norm representation from scratch, higher-rank compiler, or factor readout is asserted. No arithmetic experiment was used.

The fixed-dimensional lattice computations and conventions are the same as in [Quaternion-preserving integralization](quaternion-preserving-integralization.md), 15476 bytes, SHA256 `fc1d3d946fd2a3804e008288c5bd327be3353bb5a6f2157a0234840ebdb5747a`. That source remains unchanged. The proof below replaces its low-rank odd-denominator construction by a perfect nonsymmetric pairing valid at every modulus, and replaces its rank-two reduction by an elementary rank-three packing argument.

## 1. Supplied data and output

Let O be the Hurwitz order, with Z-basis

    1, i, j, omega=(1+i+j+k)/2,

and let O_L be the ordinary integer-coordinate quaternions. Columns form a RIGHT quaternion module, with <x,y>=sum conjugate(x_i)y_i, and matrices act on the left. A quaternion-unitary matrix R satisfies R*R=I and its real action commutes with right multiplication by i,j,k. Coordinatewise conjugation converts the result to the earlier left-action convention.

Supply 1<=d<=3, a written finite column list V in H_Q^(d by k), and a positive integer D with B=DV in O^(d by k). Assume, or check exactly, that

    V*V belongs to M_k(O), equivalently B*B in D^2 M_k(O). (1)

There is a deterministic algorithm polynomial in the complete binary input length that constructs R with

    R*R=I,             RV in O^(d by k).                (2)

No factorization of D is used. The entries of R lie in D^(-1)O and have real-coordinate bit length O(log(2D)). If one column is distinguished, a further diagonal Hurwitz-unit phase makes that column belong to O_L^d; all remaining columns still belong to O^d. For k=1, condition(1) says exactly that the supplied squared norm is an integer, so this gives physical integer-coordinate integralization of a supplied vector in at most twelve real dimensions.

The simultaneous output in(2) is Hurwitz-integral. This note does not claim that all columns can simultaneously be made Lipschitz integral. The distinction is retained even when some entries of their Gram matrix happen to lie in O_L.

## 2. An integer perfect pairing at every modulus

For a quaternion x=x_0+x_1 i+x_2 j+x_3 k put

    f(x)=x_0+x_1=Trd((1-i)x/2),
    P(a,b)=f(conjugate(a)b).                            (3)

The value f(x) is an integer for x in O: the coordinates of x are either all integers or all half-integers. Quaternion multiplication therefore makes P integer-valued on O times O. In the displayed Hurwitz basis its matrix is

    G = [[ 1, 1, 0, 1],
         [-1, 1, 0, 0],
         [ 0, 0, 1, 0],
         [ 0, 1, 1, 1]],        det G=1.              (4)

For example, subtracting the third row from the fourth reduces the determinant to that of [[1,1,1],[-1,1,0],[0,1,1]], which is one. Thus P is perfect modulo EVERY D, including even D. It is not symmetric and symmetry will not be used.

Use the sum pairing on O^d and O^k. Let

    S(a)=Ba,                   T(z)=B*z.

Associativity gives exactly

    P_d(S(a),z)=P_k(a,T(z)).                            (5)

Indeed both sides are f(sum conjugate(a_j) conjugate(B_ij) z_i). In integer coordinates, (5) is S^t G_d=G_k T with unimodular block-diagonal matrices G_d,G_k. Hence T is integrally equivalent to the transpose of S. Their images after reduction modulo D have the same size, by integer Smith form, regardless of ranks or zero divisors:

    |image(S modulo D)|=|image(T modulo D)|.             (6)

This avoids the two-primary defect of the ordinary reduced-trace pairing. It also requires neither scalar primitivity nor a full quaternionic image modulo any prime.

## 3. A simultaneous integral neighbor

Let M=O^d and define the right O-lattices

    L_0={z in M:B*z in D O^k},
    Lambda=L_0+(B/D)O^k.                               (7)

The first index is [M:L_0]=|image(T modulo D)|. The added quotient has order |image(S modulo D)|. To prove the latter statement, Ba/D belongs to M exactly when S(a)=0 modulo D. Whenever this occurs, it already belongs to L_0, because

    B*(Ba/D)=(B*B)a/D belongs to D O^k                 (8)

by(1). Therefore the kernel of a mapping to Ba/D modulo L_0 is precisely the kernel of S modulo D, and (6) gives equality of the two indices.

The cross pairings of L_0 and the added module are in O. Pairings within the added module are

    <Ba/D,Bb/D>=a*(B*B)b/D^2 in O.

Thus Lambda is Hermitian-integral. It has exactly the standard real Euclidean covolume

    covol(Lambda)=covol(O^d)=2^(-d).                  (9)

It contains every column of V and lies inside D^(-1)O^d. These statements use only equal finite indices and integrality; no local splitting, denominator factorization, or classification of quaternion modules is required.

All of(7) is acquired by ordinary integer linear algebra. Express T in Hurwitz Z-coordinates, solve its 4k congruences modulo D by Smith/kernel computations, and add the 4k rational generators obtained from (B/D) times the Hurwitz basis on each coefficient column. Hermite form gives a rational Z-basis of Lambda in real dimension at most twelve. The work and all intermediate heights are polynomial in the written input length. A large numerical D or a large index is never enumerated.

## 4. A unit vector from the actual covolume

We prove directly that every Hermitian-integral right O-lattice of quaternionic rank d<=3 and real covolume 2^(-d) has an orthonormal O-basis. The lattice need not come from(7).

Suppose first that its shortest squared norm is at least two. For any translated open unit ball, write the lattice points relative to its center as v_1,...,v_l. Distinct points have squared separation at least two. If l>0, the identity

    l sum_i |v_i|^2-|sum_i v_i|^2
       =sum_(i<j)|v_i-v_j|^2 >= l(l-1)

implies sum_i(1-|v_i|^2)<=1. The same inequality is immediate for an empty ball. Consequently the nonnegative function F(x)=max(0,1-|x|^2) has every lattice translate sum at most one. Integrating over a fundamental cell, or applying Tonelli to its translate sum, gives

    covol(Lambda)>=integral F
       =2 Vol(B_(4d))/(4d+2)
       =pi^(2d)/(2d+1)!.                              (10)

For d=1,2,3 this exceeds 2^(-d). The largest case is pi^6/5040>1/8, already following from pi>3 and 3^6=729>630. The two smaller inequalities follow from the same elementary bound. This contradicts(9).

Hermitian integrality makes every squared norm a nonnegative integer, so there is a vector v of squared norm one. For any z in Lambda, <v,z> lies in O, and

    z=v<v,z> + (z-v<v,z>)

splits Lambda as the orthogonal direct sum vO plus K=Lambda intersect (vH)^perp. The first summand is isometric to O and has covolume 1/2. Therefore K is Hermitian-integral, has quaternionic rank d-1 and covolume 2^(-(d-1)). Repeating(10) gives an orthonormal O-basis. No O-basis extension, ideal principalization, or unfactored norm equation is needed for this argument.

Computationally, exact SVP in the supplied rational Z-lattice of real rank at most twelve finds the guaranteed unit vector in polynomial bit work. The four rational equations <v,z>=0, imposed in the existing Z-basis, give K by integer kernel computations. Repeat in real ranks at most eight and four. These are a fixed number of fixed-dimensional lattice calls, independent of the numerical D.

Let E be the quaternion matrix of the resulting unit columns. Then E*E=I and Lambda=E O^d. Hence R_0=E* satisfies R_0 V in O^(d by k). Each entry of E lies in D^(-1)O and has quaternion norm at most one, so the real-coordinate entries have denominators dividing 2D and absolute numerator at most 2D. This also proves the output-height bound without a separate condition-number premise.

## 5. One physical column and arithmetic scope

For a distinguished output column q=R_0 v, any coordinate already in O_L needs no change. Otherwise that coordinate is b/2 with all four entries of b odd. Choose a in {+1,-1}^4 with a=b modulo four and put epsilon=a/2. Then epsilon is a Hurwitz unit, and

    conjugate(epsilon)(b/2)=conjugate(a)b/4 in O_L,

since b=a+4t and conjugate(a)a=4. Apply these unit phases diagonally. The resulting R is still quaternion-unitary; its entries are still in D^(-1)O, and every other output column remains Hurwitz-integral. There is no claim that this phase choice makes the other columns physically integral.

At every odd prime not dividing D, both R and R*=R^(-1) are integral and invertible. In the marked-norm applications, if gcd(D,N)=1 with N odd, they carry the inherited order-N marking with the synchronized identification. If D shares a factor with N, that gcd is explicit; no mixed sign or useful factor probability is deduced from the construction.

The operation acts on the supplied columns and preserves their entire quaternionic Gram matrix. It does not acquire such a column list, change its rank, or make a rational transported Gram matrix integral. The fixed ambient-rank hypothesis is essential to this proof: its packing contradiction is only asserted through quaternionic rank three. No higher-rank or all-input factoring invoice is inferred.

Review receipt: the complete 9925-byte draft, SHA256 `8dcfad5c84c0b55f60792f311deb72e4faa73a6bb1c95a116779b7d8fafd434b`, received author, ROOT and independent primary-supplier whole-file passes. The simultaneous-column extension was proposed by ROOT and independently confirmed by primary. Publication changes only the opening status and this receipt; the proof and scope are unchanged.
