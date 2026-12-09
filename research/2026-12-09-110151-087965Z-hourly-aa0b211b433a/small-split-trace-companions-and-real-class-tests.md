# Small split-trace companions and real class tests

9 December 2026. Reviewed finite source. A fixed split trace, for example r=2 after removing the factor5, has an exact four-square parametrization and a normalized polynomial-bit sampler. On this biased law, ambient real matches have probability O_r(1/N). A lower bound on genuine complement-class matches would therefore give the same useful factor rate up to this error. No such lower bound is proved. No arithmetic experiment was used.

Let O be the Hurwitz order, O_L its integer-coordinate suborder, and h(v,w)=sum conjugate(v_i)w_i. N>1 is odd. Fix an EVEN integer r>=2 and put ell=r^2+1. Require gcd(r ell,N)=1; a proper gcd already factors N. Numerical work in ell is charged. The fixed choice r=2 works for every odd N coprime to5. Put psi_1(N)=N product_(p|N)(1+1/p) and H_ell=ell^3 product_(p|ell)(1-p^(-2)). These are counting expressions, not an unpriced evaluation from unfactored N.

The split-trace supplier and graph conventions are in [Metacommutation and the real companion-class diagonal](metacommutation-and-the-real-companion-class-diagonal.md),9265 bytes,SHA256 `13af702d2bfca9ce6266c66f058ba88a61a5ef362021cbcbbbf5a67721b9dab8`. The comparison contracts are [the eta-marked Hurwitz source](real-complement-comparisons-for-quaternion-companions.md) and [the physical Z8 source](real-complement-comparisons-for-physical-quaternion-companions.md). The [physical frame supplier](uniform-physical-two-row-quaternion-frames.md),17537 bytes,SHA256 `3977ce193c9419be6e429814dced4632e839d94f71b2c575f2d1c96615cc87d3`, proves phase counts separately over every fixed odd gluing label.

## 1. The actual biased law

For an order-primitive C=(v,w) in O^(2 by2), C*C=N I_2, its gluing label g in O/N O has Nm(g)=-1 and

    h(w,z)=g h(v,z) mod N O, z in O^2.                 (1)

Use the slice Tr(g)=r-r^(-1) mod N. Its eigenvalues r and s=-r^(-1) differ by the unit ell/r. Every label is uniquely g=sI+(r-s)P for a rank-one idempotent P over Z/N. The acquired exact projector sampler supplies uniform labels directly. Their number is N psi_1(N). Each has1152 Hurwitz frames and, by the fiberwise phase theorem,128 physical frames. Thus the exact uniform slice laws have

    #Hurwitz frames=1152 N psi_1(N),
    #physical frames=128 N psi_1(N).                    (2)

Physical conditioning leaves the odd-label marginal uniform. The two ambient laws and their dyadic conventions remain distinct.

## 2. Content is exactly N

Put x=w-rv and y=v+rw. Then h(x,y)=0 and both squared norms are ell N. The principal right content ideal I_x=h(x,O^2)=q O has norm EXACTLY N.

Indeed h(v,O^2)=O, so its image modulo N is (g-r)O by(1). At p^a||N the split matrix g-r has elementary divisors p^a and1 modulo p^a. A generator q of I_x consequently has elementary valuations at least a and0. Its norm divides |x|^2=ell N; since ell is a p-unit, the valuations are exactly a and0. Thus q is scalar-primitive at p. At every p not dividing N, C is invertible over O_p and(-r,1) is primitive, so x=C(-r,1) has unit content. No extra divisor of ell occurs. This proves Nm(q)=N and scalar primitivity of q.

Write x=x_0 conjugate(q). Its two coordinates are integral because conjugate(x_i) belongs to q O; x_0 is order-primitive and |x_0|^2=ell. Its Hermitian kernel has a principal generator e with |e|^2=ell, acquired by the fixed-real-rank-four primitive-kernel operation. Choose e by a deterministic exact rule. Then y=e t and Nm(t)=N. The content image of y is (1+r g)O, whose elementary valuations are again a and0, so t is scalar-primitive. Therefore

    C=(1/ell)[x_0,e]
         [ -r conjugate(q)   conjugate(q) ]
         [       t                 r t    ],
    |x_0|^2=|e|^2=ell, Nm(q)=Nm(t)=N.                  (3)

Normal forms and fixed-rank ideal principalization acquire all these data without factoring N. In particular the content norm is read as N, not obtained from a hidden divisor inventory.

## 3. A second normalized supplier

Enumerate the primitive Hurwitz eight-square shell of norm ell, of size S_ell=48H_ell, and draw x_0 uniformly; choose e by the fixed rule. Independently draw q,t uniformly from the scalar-primitive Hurwitz four-square shell of norm N. Its count is24 psi_1(N), by the ordinary square-divisor identity. Scalar-primitive rejection from the acquired full four-square supplier has acceptance at least1/zeta(2), so these draws cost polynomial expected bit work. Form(3), reject unless C is Hurwitz-integral and v is order-primitive.

Every retained C has Gram N I. Its x-content is q O; because q has elementary valuations a,0 at p^a||N, equation(1) implies det(g-r)=0 mod N. With Nm(g)=-1 and r a unit, this is exactly Tr(g)=r-r^(-1). Conversely each frame in the slice has exactly24 presentations: there are24 norm-N generators q of its content ideal, each fixes x_0, the rule fixes e, and t is then unique. Hence the accepted law is exactly uniform.

The acceptance probability is exactly

    24(1152 N psi_1(N))/[S_ell(24 psi_1(N))^2]
      =1/[H_ell product_(p|N)(1+1/p)]
      >=1/[H_ell(1+log N)].                             (4)

The inequality expands the product as a reciprocal-divisor sum and bounds it by the harmonic sum up to N. Neither the algorithm nor its stopping rule evaluates that product. Adding physical integrality to the rejection test changes(4) by exactly1/9 and supplies the physical slice in(2).

Enumeration of the ell-shell and its canonical kernel data costs ell^O(1); the remaining operations cost poly(log N,log ell). Thus the whole exact normalized operation costs ell^O(1) poly(log N) in expectation. At r=2 it is polynomial bit work. The known ell-congruences in(3) are tested, not assumed to have a free relative-normalization oracle. This is an alternative actual supplier, not merely a parametrization of an unknown conditional law.

## 4. Ambient matches on this bias

Let L be either the real Hurwitz ambient O^2 with the eta-marked complement convention, or the physical ambient Z^8. Its finite real orthogonal automorphism group A_L has absolute constant order.

If a fixed T in A_L satisfies w=T v, then

    (T-r I)v=x_0 conjugate(q).                          (5)

Since T is orthogonal and r>=2, T-r I is invertible. A pair(x_0,q) therefore determines v and the entire frame. There are only S_ell choices x_0 and24 psi_1(N) choices q. Counting all such pairs enlarges the set. Sum over T and divide by the appropriate denominator in(2):

    Pr[w=T v for some T in A_L]<=C_r/N.                (6)

Here C_r is explicit and at most a fixed multiple of |A_L|S_ell. Signs are already included in A_L. This uses the actual sliced law, not a bound transferred from an unsliced population.

Apply the COMPLETE fixed-rank complement-isometry test from the appropriate comparison source. Retain eta in the Hurwitz case; use the full cyclic discriminant of order N without eta in the physical case. A class match with no mixed-sign comparison extends to an ambient map taking v to w or -w, as proved in those sources. Thus, with rho_(L,r)(N) the actual class-match probability and P_(L,r)(N) the proper-factor probability,

    rho_(L,r)(N)-C_r/N <=P_(L,r)(N)<=rho_(L,r)(N).       (7)

This statement is separate for each L; their rho values are not identified. It excludes r=+/-1, where T-r I can be singular and the known trace-zero ambient involution occurs. The fixed r=2 bias has no automatic ambient-match population of that kind.

## 5. A nonisometric family inside the fixed r=2 slice

Let u>0 be even and not divisible by5, and set

    a=5i+u j, b=2+6i, d=3+4i-u j,
    v=(a,b), w=(-b,d), N=u^2+65.                       (8)

Direct multiplication gives h(v,w)=0 and both norms N. Moreover gcd(Nm(a),Nm(b))=gcd(u^2+25,40)=1, so v is order-primitive. The content parametrization is explicit:

    w-2v=(2,1)(-1-8i-u j),
    v+2w=(-1,2)(4+7i-u j).                             (9)

Both displayed scalar quaternions have norm N and are scalar-primitive. Thus(9) is exactly(3) at ell=5 and the frame belongs to the trace3/2 slice. N is odd and coprime to5. No factorization or primality of N is asserted.

There are exactly8 ambient norm-one vectors perpendicular to v, and6 perpendicular to w. For a the perpendicular integer units are +/-1,+/-k; for d only +/-k. The blocks b and -b each have the same four perpendicular integer units. In the Hurwitz ambient no half-unit supplies an extra zero: for a the relevant signed sum is +/-5+/-u, for d it is +/-3+/-4+/-u, both odd; for b it is +/-2+/-6, never zero. Norm-one vectors in O^2 occupy one unit block, so these lists are exhaustive. Therefore the real complements are nonisometric, both in the physical and the Hurwitz ambient. In the latter sentence norms are measured with Re h; scaling the metric by2 preserves the distinction.

This shows that the fixed-r class-match event is not automatic. It does not estimate its probability under the sampled law.

## 6. Scope

Formula(3) leaves bounded norm-ell data, two ordinary norm-N four-square variables and known small congruences. It does not make the large quaternions unit-equivalent, force a real complement isometry, or provide a draw conditioned on a real class. A useful all-input lower bound on either rho_(L,2), or another acquired correlation producing such matches, remains necessary. Equation(7) gives the exact consequence of such a bound; it does not supply the bound or an all-input factoring algorithm.

Review receipt: ROOT and the independent structured-frame reviewer each completely read the 8225-byte predecessor, SHA256 `5fdbba85aeabbf63a9d2cd0054524077611552fdeb33a5719bcc5491f27e6a3a`, and passed the exact supplier and biased comparison bound. Both then checked the complete literal nonisometry-family append, yielding 9706 bytes, SHA256 `d5496e8aace50274dc08689d5b27ea1df67bdf91845d983032c4c1e5e7df4735`. This publication changes only status and this receipt. Frozen dependencies remain unchanged.
