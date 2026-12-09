# Exact normalized Hopf-line conditioning of quaternion frames

9 December 2026. Reviewed publication source. A full physical quaternion frame of odd norm N can be sampled exactly uniformly after imposing a supplied Hopf-line congruence at the SAME modulus N. Direct rejection has probability N^(-1+o(1)); a rare-content mixture instead has polynomial expected bit cost. This is an actual joint conditional. Its quinary output is not uniform: full-content poles dominate, and proper-factor probability is at most twice the sum of p^(-2) over primes dividing N. No quarter-scale factoring success is claimed. No arithmetic experiment was used.

Dependencies: [Physical content inversion](primitive-coordinate-selectors-by-content-inversion.md),12052 bytes,SHA256 `40850c8af23a395daddb962e18df38ea356ad162e5b152db27f2ad234edf5960`, supplies the exact64-presentation decomposition. [Physical two-row frames](uniform-physical-two-row-quaternion-frames.md),17537 bytes,SHA256 `3977ce193c9419be6e429814dced4632e839d94f71b2c575f2d1c96615cc87d3`, gives128 physical bases per fixed odd label. [Odd-determinant Hurwitz frames](full-two-row-hurwitz-frames-with-odd-determinant.md),14743 bytes,SHA256 `7050d7dc4e1b082ff5d06b73b9ed16b75a7df366c94b1c63e063a736e384900c`, gives fixed-rank label lifting and standardization. The uniform-gcd ticket also appears in [Product congruences by prime size](sampling-product-congruences-by-prime-size.md),14584 bytes,SHA256 `10d86895cd049079228b8adc97496e2399b3fb9eed1d4a2fec386217f4b5fda1`.

## 1. The finite conditional and primitive label test

Let O be the Hurwitz order, O_L its integer-coordinate suborder, N>1 odd, and supply beta modulo NO with Norm(beta)=-1 modulo N. Let

    F_N={C in O_L^(2 by2):C* C=N I_2}.

For the first column c=(a,b), put

    R(c)=(T,Q)=(|a|^2-|b|^2,2a conjugate(b)).                 (1)

Then T is odd, Q has even integer coordinates, and T^2+|Q|^2=N^2. The target is the exact uniform law on

    Omega_beta={C in F_N:Q=beta T modulo NO}.                 (2)

It is nonempty because full-content first columns have R(c)=(+/-N,0).

For a supplied m|N, reduce beta modulo m and construct the free right-O maximal isotropic graph

    W_m={(z,conjugate(beta)z):z in O/mO}.                     (3)

Its integer preimage P_m gives the positive integral unimodular Hurwitz lattice m^(-1)P_m with Hermitian metric scaled by m. HNF and the frozen rank-two standardization produce a basis; enumerate all1152 standard unitary basis changes and retain the physical ones. Exactly128 yield physical C_0 of Gram m I_2 and image label W_m. All costs are polynomial in log N; this is a WRITTEN-label compiler, not rejection on an unknown label.

These128 bases are either all order-primitive in their first column or all nonprimitive. The unitary automorphisms of O^2 are monomial with Hurwitz unit entries. Column-unit multiplication preserves content norm. Both columns of C_0 have the same content norm: if the first is v conjugate(q), with v order-primitive and Norm(q)=d, its primitive Hermitian kernel has generator w of norm m/d. The second is w t with Norm(t)=d. This is the exact decomposition in the first dependency. Swapping columns preserves the test as well. Let I(m) be its resulting0/1 value, computed by an ideal-HNF or Bezout test. At m=1 put I(1)=1 and use all128 physical unitary matrices.

For a primitive c_0 of norm m write r_0=(t,q)=R(c_0). The Hermitian matrix

    H_(r_0)=[[t,q],[conjugate(q),-t]]=2c_0 c_0* -m I_2

has rank two in the Morita chart modulo every odd p|m: the stack of c_0 is injective and its adjoint surjective. In particular r_0 is primitive modulo m. If q=beta t, then H_(r_0)=t H_(1,beta) modulo m; its rank forces t to be a unit modulo m. The image of H_(1,beta) is precisely(3), so the first column, and hence its primitive frame, has image W_m.

Conversely a primitive c_0=(a,b) spanning W_m has b=conjugate(beta)a modulo m. The graph projection and primitivity make a invertible modulo m. Therefore

    t=2|a|^2, q=2a conjugate(b)=2|a|^2 beta=beta t modulo m.  (4)

This proves that the primitive line-conditioned fiber at m has exactly128 frames if I(m)=1 and zero otherwise. Its Hopf scalar t is coprime to m. At m=1 the congruence is vacuous and the same count holds.

## 2. Exact joint content weights

Write sigma(d)=sum_(e|d)e, H(m)=m^3 product_(p|m)(1-p^(-2)), H(1)=1, and F(N)=sum_(d|N)sigma(d)^2 H(N/d). The full and primitive physical frame counts are128F(N) and128H(N). Every full frame of first-column content norm d has exactly64 presentations

    C=C_0 diag(conjugate(q),t), m=N/d,
    C_0 primitive of Gram m I_2,
    q,t physical quaternions of norm d.                       (5)

Each odd-norm physical four-square shell has8sigma(d) points. Crucially the Hopf vector scales centrally:

    R(c_0 conjugate(q))=d R(c_0).                              (6)

Thus(2) reduces to the primitive condition modulo m, regardless of common factors between d and m. The64 fibers give

    #{C in Omega_beta:content(c)=d}=128sigma(d)^2 I(N/d).       (7)

The required divisor mixture is consequently proportional to sigma(N/m)^2 I(m). No claim that I(m) always equals one is used.

## 3. Exact rare-content proposal on the unfactored input

First sample m|N with weights sigma(N/m)^2, omitting I. For p^a exactly dividing N, divide the local weights by sigma(p^a)^2 and put

    R_j=sigma(p^(a-j))^2/sigma(p^a)^2, 0<=j<=a.

Here R_0=1 and R_j<p^(-2j) for j>=1, since
(p^(a-j+1)-1)/(p^(a+1)-1)<p^(-j). The local positive-exponent probability obeys

    theta_p=(sum_(j>=1)R_j)/(1+sum_(j>=1)R_j)<=p^(-2).        (8)

Draw U uniformly modulo N, INCLUDING zero. Factor D=gcd(U,N) by trial division. The number of candidate tests is at most1+sum_(p|D)p, whose expectation is1+omega(N), since Pr[p|U]=1/p. Repeated divisions add at most log_2 N. Thus this factoring operation has polynomial EXPECTED bit cost, although particular rare paths can be expensive. It factors only the sampled gcd and assumes no factorization of N.

For each discovered p, compute a=v_p(N), retain p independently with probability p theta_p, and on retention draw j>=1 with weights R_j. Include p^j in m. The proposal incidences p|U are independent by CRT; the thinning therefore realizes exactly the independent local probabilities theta_p. This gives the desired divisor law. Every local coin is rational with polynomial bit length, and the exponent list has at most log_2 N entries. The output includes the factors of m; N/m is not factored.

Furthermore

    Pr[m=1]=product_(p|N)(1+sum_(j>=1)R_j)^(-1)
        >=product_(p|N)(1-p^(-2))>1/zeta(2)>1/2.              (9)

Compute I(m), and on failure repeat the ENTIRE proposal. Because I(1)=1, acceptance exceeds1/2 and the accepted law is exactly proportional to sigma(N/m)^2 I(m). Expected work stays polynomial even though cost and acceptance are correlated: renewal divides unconditional mean trial work by acceptance probability. No rare factor event is conditioned for free.

## 4. Reconstructing the normalized frame

For accepted m set d=N/m, choose uniformly among the128 primitive physical bases of W_m, draw q,t independently from the acquired full physical norm-d four-square shell, and output(5). Equation(7) and the equal64 fibers make every individual matrix in Omega_beta equiprobable. This is the promised exact normalized conditional, with polynomial expected bit cost on EVERY odd input.

Direct rejection would succeed with probability A(N)/F(N), where A(N)=sum_(d|N)sigma(d)^2 I(N/d). The term d=N is always present. Equation(9) gives

    sigma(N)^2<=A(N)<=zeta(2)sigma(N)^2.

The elementary divisor estimates in the frozen content source imply F(N)=N^(3+o(1)) and sigma(N)=N^(1+o(1)). Thus direct rejection has probability N^(-1+o(1)). The rare-content construction is a genuine improvement over that invoice and does not use this rejection loop.

## 5. The physical quinary output and its bias

Supply a primitive physical quaternion pair v,w of norm N with h(v,w)=0. Choose z_0 with h(v,z_0)=1, let g_0=h(w,z_0), and put beta=g_0 k modulo NO. Then Norm(beta)=-1 modulo N. The exact reconstruction

    J(T,Q)=vk T+w Q, x=J(R(c))/N                              (10)

is physical under(2). Indeed Nz_0=v+w g_0, so q=g_0 kT modulo NO is exactly the Hurwitz-integrality condition; its integer-coordinate numerator and odd denominator make the result physical. The vector x has norm N and is perpendicular to v,vi,vj. Also h(v,x)=kT. The law retains the correlated physical lattice, not just an unconstrained five-square equation.

If the accepted frame has content d and m=N/d, its primitive Hopf scalar t_0 is coprime to m by Section1. Since T=d t_0, valuation comparison at every prime gives

    gcd(T,N)=d,                                               (11)

including repeated prime powers. Thus factors arise exactly on the proper-content branches. The guaranteed full-content branch produces the two poles +/-vk. From(8)--(9),

    Pr[1<gcd(T,N)<N]
      <= product_(p|N)(1-p^(-2))^(-1)-1
      <= zeta(2) sum_(p|N)p^(-2)<2 sum_(p|N)p^(-2).           (12)

For squarefree N=pq the sharper bound is (p+1)^(-2)+(q+1)^(-2), obtained by dividing the two possible proper weights by sigma(N)^2. Balanced semiprimes therefore give only O(1/N), not inverse-quarter success. This bounds the output readout(11), not the chance that a rare proposal-gcd search happens to expose a factor.

The output is an acquired correlated quinary law with precisely identified bias, not a uniform shell sampler. Its norm-N spinors give the odd-T, even-Q Hopf chart only. This theorem does not assert coverage of every quinary point and does not import permuted-chart or norm-2N extensions without their separate fiber checks. Removing the content weights or sampling the entire shell uniformly is another operation. The all-input quarter-scale factoring target remains unproved.

Review receipt: author, ROOT and the independent dyadic-affine reviewer completely read and passed all 10030 bytes of the draft, SHA256 `4db72b040f1c96584e4413187ba753c56502e81ce2d8a56dc67b0575c0b80c6d`. The primary-supplier reviewer independently checked the content dictionary and128/64 fiber calculation. Publication changes only status and this receipt. Final bytes were read back, local links and dependency pins checked, and the source queued through the established archive workflow.
