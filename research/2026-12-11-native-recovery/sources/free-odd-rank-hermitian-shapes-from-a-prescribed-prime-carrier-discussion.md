# Free rank-three Hermitian shapes from a prescribed prime carrier

LOCAL static source. From three public canonical native quadratic classes, this construction acquires a free O-module of rank three with a positive integral Hermitian matrix of determinant one, or returns a verified factor at a conductor check. The free basis is constructed explicitly, not assumed from a Steinitz-class equality. An integral unitary diagonalization, a public half of an input class, or a useful shape statistic is not supplied. No experiments, executable mathematical tests, archive edits or Git operations were used.

## Input and the determinant-normalizing carrier

Preprocess N to be odd and coprime to 34. Fix the original paired label n=2M, M=N or 17N, and O=Z[theta], theta^2=-n, K=Q(theta). Hold a public primitive reference pole z_0. For three primitive optimal public poles z_i, retain the exact relative ideals I_i and conjugators gamma_i with H I_i=H gamma_i, Norm(gamma_i)=Norm(I_i)=h_i, and gamma_i z_0 gamma_i^{-1}=z_i. These are acquired by the relative-class compiler. The old intertwiner module, in the K-basis given by the three gamma_i, is

    Lambda=I_1^{-1} direct-sum I_2^{-1} direct-sum I_3^{-1},
    h_0=diag(h_1,h_2,h_3),      D=det_O Lambda=product I_i^{-1}.

It is Hermitian selfdual. This is a chart for the actual quaternion lines; the gamma_i are not omitted from the physical embedding.

Apply the acquired [prescribed native ray carrier](/tmp/factored-prime-carriers-in-a-prescribed-native-ray-class-discussion.md) to the class D^{-1}. If needed first make a good representative bD^{-1}, recording b, and absorb b into the resulting principalizer. The output is

    P=(beta)D^{-1},       Norm P=m,

where P is one or two prime ideals with DISTINCT written rational prime norms, all prime to 2M, and m is squarefree and explicitly factored. The exact relative generator beta is supplied. Its cost is expected polynomial for this prescribed field and class individually, as proved by that source's two-arm ray algorithm and principal exceptional cancellation. No genus-uniform sampler is substituted for this fixed-class carrier. Good-representative changes and all generator residues are public.

## The stable odd-rank lattice at a known-factored modulus

Give S=H^3 Gram m I_3 and T=diag(z_1,z_2,z_3). At every ell dividing m, label the root rho of -n by the prime ideal occurring in P: theta=rho on that prime. The roots and the finite matrix model are acquired from the written prime ideal and its known rational prime norm. The two Morita eigenspaces E_+,E_- are dual three-dimensional spaces over F_ell.

Choose any line U in E_+ (or sample it uniformly), and take L=U direct-sum Ann(U). These choices, made independently at the one or two known primes, define an explicit T-stable selfdual discriminant submodule. Lift it by CRT and HNF to the actual unimodular Hurwitz overlattice S'. No rank-three Hurwitz standardization is invoked.

Intersect S' with the K-intertwiner space T v=v z_0, retaining the Hermitian metric m h_0. This gives a projective O-lattice Lambda' of rank three. The same column argument as in the [rank-two Hermitian projection](/tmp/quadratic-hermitian-projection-of-a-stable-hurwitz-completion-discussion.md) gives local quotient lengths one and two at the P and bar(P) branches. Hence

    Q=Fitt_O(Lambda'/Lambda)=P bar(P)^2,
    Q P=(m)^2,
    det_O Lambda'=D Q^{-1}=(beta/m^2).                 (1)

This is an exact equality of determinant ideals in the held K-chart, with an explicit generator. At these auxiliary primes O is etale; at every conductor place the module is unchanged. The projected module with metric m h_0 is selfdual: the two local columns pair perfectly and U/Ann(U) are exact duals. Its ordinary CM covolume remains n^(3/2), since the module index is m^3 and the metric scales six-dimensional volume by m^3. These claims do not require a free basis yet.

## Constructing a projective pseudo-basis by HNF

Take the fixed rational K-flag in the held chart and compute L_j=Lambda' intersection span_K(e_1,...,e_j), for j=1,2,3. The image under the j-th coordinate gives the rank-one torsionfree quotient ideal J_j=L_j/L_{j-1}. Compute its multiplier order and test invertibility. A strict multiplier overorder at a native conductor gives the already acquired proper-factor exit: its index f>1 is odd, has f^2 dividing N, and is prime to the known helper 17. The native quadratic-order rank-one factor-or-invertibility test is used here; no untested conductor place is treated as a DVR.

If all three ideals are invertible, each sequence 0->L_{j-1}->L_j->J_j->0 splits O-linearly. Acquire the section explicitly by HNF. Write a Z-basis g_1,g_2 of J_j and find lifts v_1,v_2 in L_j with j-th coordinates g_1,g_2. Since J_j J_j^{-1}=O, HNF gives b_1,b_2 in J_j^{-1} with g_1 b_1+g_2 b_2=1. Then the map x -> v_1 b_1 x+v_2 b_2 x is a section: its coefficients lie in O for x in J_j and its j-th coordinate is x. This is an explicit element of Hom_O(J_j,L_j), with no Hom or splitting oracle. The equations, lifts and Bezout identity are integer linear systems on written lattices; fixed ranks give polynomial bit bounds for every solution.

These three sections yield an actual pseudo-basis Lambda'=direct-sum w_j J_j, with a known invertible K-matrix of columns. Rationally scale the coefficient ideals to be integral, compensating by inverse scaling of their columns. All determinant scalars are recorded. No unspecified ideal-class representative or free-basis oracle enters.

## Coprime ideals and the explicit Steinitz merge

For integral invertible ideals I,J, with J not equal to O, sample alpha uniformly from the finite quotient I^{-1}/(J I^{-1}), using integer Smith coordinates, and take a written lift in I^{-1}. Test

    alpha I+J=O.

Success says that alpha generates the local rank-one I^{-1} at every maximal ideal containing J. Its probability is product_(q maximal, q contains J)(1-1/Norm q), at least (1+O(log Norm J))^{-2}: at most two maximal ideals lie over a rational prime, and product_(p|Norm J)(1-1/p) is at least 1/(1+log_2 Norm J). All lift heights and tests are polynomial in the written ideals. A successful alpha is nonzero, alpha I is integral and coprime to J, and the scaling is an explicit principal change. If J=O, merge directly without choosing alpha.

For coprime integral I',J choose a in I', b in J with a+b=1 by HNF. The literal maps

    O direct-sum I'J -> I' direct-sum J,
    (u,z) -> (a u+z, b u-z),
    (x,y) -> (x+y, b x-a y)                            (2)

are inverse O-isomorphisms. The containment b x-a y in I'J is immediate. Apply (2) with I'=alpha I, and scale the first target coordinate by alpha^{-1}. Thus I direct-sum J becomes O direct-sum alpha I J with an explicit matrix. Repeating twice gives Lambda'=O v_1 direct-sum O v_2 direct-sum J_* v_3, with J_* an invertible fractional ideal and with every column in the original held chart known.

Let V be this column matrix. Equation (1) gives

    (det_K V) J_*=(beta/m^2)O.

Consequently kappa=(beta/m^2)/(det_K V) is an explicit generator of J_*; verify J_*=kappa O by HNF. The three columns v_1,v_2,kappa v_3 are the desired FREE integral O-basis. This final generator is supplied by the recorded determinant identity, not by an unpriced principalization oracle. With only three summands all intermediate heights remain polynomial in the original written input and carrier output.

## The achieved shape and the remaining reader

Evaluate m h_0 on that basis. The resulting G is a positive integral Hermitian 3-by-3 matrix over O. Selfduality makes det G an O-unit; Hermitian symmetry makes it rational, and positivity makes it positive. Thus

    det G=1.                                           (3)

The actual lattice, free basis, original embeddings and quadratic action are retained. Constructing G has expected polynomial bit cost, after the original public poles have been acquired, including the ray carrier and the coprime-ideal retries. It has no unknown-class success conditioning. All choices depend only on the public canonical inputs and fresh public randomness, so the private-half transcript law is preserved.

A free module and (3) do not give an integral unitary isometry to the identity Gram. The known norm identities reproduce the carrier's relative norm certificate; they do not give a square root of m modulo N by themselves. A useful invariant or certified odd-incidence relation extracted from this positive unimodular Hermitian shape remains to be acquired. Correlated choices among the input classes must still be distinguished from independent private-root rows.
