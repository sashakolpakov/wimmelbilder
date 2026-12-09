# Prescribed order-primitive quaternion endpoints

9 December 2026. Reviewed publication. The prescribed-endpoint calibration also preserves the standard quaternion action and order primitivity. From an order-primitive v in O^n of odd norm N, n>=2, finitely many gcd probes produce either a proper factor or an N-unit quaternion-unitary map to a prechosen vector (1,a,0,...,0), where Nm(a)=N-1. Pulling back the standard lattice then gives a changed unimodular ambient lattice and a prescribed rank-two endpoint. This is not an integral comparison of the original orthogonal complements, and no factoring success probability is asserted.

Here O is the Hurwitz order, modules are right O-modules, and H(x,y)=sum conjugate(x_i)y_i. Matrices act on the left. Order primitivity means H(v,O^n)=O. All stated calculations use written rational quaternion coordinates, integer normal forms and gcds. No arithmetic experiment was used.

The real-coordinate calibration is [Prescribed four-square endpoints through unimodular lattice changes](prescribed-four-square-endpoints-through-unimodular-lattice-changes.md), 7220 bytes, SHA256 `4d4bfa2cb36a341f9b0d8e0d32584130abf01d078a0469cb7d49ed6f14a7c8b4`. One integer quaternion a of norm N-1 is acquired in expected polynomial bit work by [Primitive seeds and uniform four-square conditionals](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md), which supplies all positive norms; uniformity or primitivity of a is unnecessary. The target may be fixed before v is inspected.

## 1. A unit inner product from O(n^2) probes

For every ordered pair of distinct slots i,j and every u in {+1,-1,+i,-i,+j,-j,+k,-k}, form a target w with

    w_i=1, w_j=conjugate(u)a, other coordinates zero.
    ||w||^2=N, q=H(w,v)=v_i+conjugate(a)u v_j.         (1)

Compute gcd(Nm(q),N). A proper gcd is a verified factor exit. A gcd equal to one is the required probe. If no factor is returned, at least one such probe has unit norm modulo N.

To prove this without factoring N, suppose instead that every tested norm is divisible by N, and fix any odd p|N for the argument. The quaternion a has norm -1 modulo p and is invertible. Adding the equations for u and -u gives

    Nm(v_i)=Nm(v_j) modulo p, for every i!=j.          (2)

Subtracting them gives Tr(conjugate(v_i)conjugate(a)u v_j)=0 for u=1,i,j,k. The quaternion trace pairing is nondegenerate at odd p, and its cyclic identity gives

    v_j conjugate(v_i)conjugate(a)=0,
    hence v_j conjugate(v_i)=0 for all i!=j.          (3)

If the common norm in(2) were nonzero, the v_i would be invertible, contradicting(3). Thus all norms are zero. Use the split identification O/pO=M_2(F_p) for this proof only. Some v_i is nonzero, because order primitivity provides z with H(z,v)=1. That nonzero v_i is a rank-one matrix; its adjugate has image equal to the nonzero right kernel of v_i. Equation(3) says every other v_j kills that same line. Consequently all v_j have a common nonzero right kernel. This contradicts sum conjugate(z_j)v_j=1. The contradiction proves the algorithm. No split algebra or unknown prime p is computed.

There are 8n(n-1) probes. Norms of elements of O are integers, so these are ordinary integer gcd tests, including the case q=0. If no proper factor and no unit had been returned, each gcd would equal N and the preceding contradiction would apply.

## 2. A rank-one quaternion-unitary map

For the selected w,q put

    x=v-w, c=N-q.
    c+conjugate(c)=H(x,x), H(x,v)=c.                 (4)

The quaternion c is invertible: Nm(c)=Nm(q) modulo N is a unit. Define

    R=I-x c^(-1)x*.                                  (5)

The order of multiplication matters. Equation(4) gives Rv=v-x=w. Moreover

    c^(-1)+(conjugate(c))^(-1)
      =(conjugate(c))^(-1)(c+conjugate(c))c^(-1),

so direct multiplication proves R*R=I. Thus R is right-quaternion-linear and unitary. Since c^(-1)=conjugate(c)/Nm(c), its denominator is prime to N. Both R and R^(-1)=R* are integral over O_p at every p|N.

A known permutation puts the two occupied slots of w first, and left multiplication of its second slot by u turns conjugate(u)a into a. Compose these integral unitary operations with R. The resulting T satisfies

    Tv=w0=(1,a,0,...,0),
    T,T^(-1) in U_n(O_p), for every p|N.             (6)

All probe vectors have norm N, all pairings have polynomial bit length in logN, and all matrix entries have polynomial bit height. Forming T costs polynomial bits in n and logN. Factoring Nm(c) is unnecessary.

## 3. An explicit quaternion-linear ambient change

Take

    Lambda=T^(-1)O^n.                                (7)

Its displayed basis has Hermitian Gram I_n. It is an integral unimodular right O-lattice, contains v, and has Lambda_p=O_p^n for every p|N. The n-2 lines T^(-1)e_j O, j>=3, are orthonormal unit summands perpendicular to v. Delete them and use T on their orthogonal complement. The endpoint is exactly w0 in O^2, whose first coordinate1 makes it order-primitive. Its coordinates are ordinary integers because a was chosen in the Lipschitz order. No large gluing inventory, new terminal distribution, or simultaneous physical-integrality assumption is used.

The N-primary marking is synchronized just as in the real calibration. Choose z in O^n with H(v,z)=1. On the real orthogonal complement the anti-gluing class is locally represented by z-v/N. The endpoint has the corresponding representative e_1-w0/N. Since T^(-1)e_1 and z lie in the same lattice locally at p|N, their difference belongs to the local orthogonal complement. The local identity followed by T therefore takes one named generator to the other with scalar +1 at every such prime. This statement uses the real pairing Re H locally at odd primes; using the globally integral pairing 2 Re H scales both discriminant pairings by the same unit2 at those primes. Deleting the unimodular quaternion summands does not change the N-primary discriminant.

The original O^n and the pullback Lambda need not agree globally. In particular, (7) does not say T is an integral automorphism of the original lattice. It is a completely written change of ambient lattice that preserves the given standard quaternion action and the synchronized N-local data.

## 4. The natural maximal-plane component is also fixed

At quaternion rank two, an order-primitive norm-N vector v defines the free rank-four real module

    P_v=v(O/NO) inside O^2/NO^2.                     (8)

A quaternion-linear left inverse follows from H(z,v)=1. Its norm and pairings vanish modulo N, so (8) is a maximal totally isotropic plane for the real norm form. For two such vectors v,w and any odd p|N, the intersection of their planes modulo p is a right M_2(F_p)-module. Every such module has even F_p dimension, say j. In a split quadratic space of real dimension eight, the determinant component of two maximal planes is (-1)^(4-j). It is therefore +1 here. This component formula and its prime-power lifting are proved in [Isotropic frames over unfactored moduli](isotropic-frames-over-unfactored-moduli.md): an adapted hyperbolic basis swaps exactly4-j pairs, and the stabilizer has determinant one.

At an odd prime power a component root reducing to +1 is +1 at the full depth. Thus the ordinary maximal-plane determinant test between any two terminal planes(8), with the same quaternion action, returns the global root+1 modulo N. This is a statement about that specific component statistic, not about every arithmetic statistic of the returned vectors.

The operation can prescribe the rank-two endpoint even when standard quaternion action and order primitivity are retained. The local mark and the natural plane component do not turn this lattice change into an acquired integral complement comparison. A useful different comparison or factor bias remains additional work.

Review receipt: the structured-frame reviewer proposed the finite probe family and quaternion-unitary formula; ROOT independently checked them. The supplier reviewer assembled the exact denominator, pullback, marking and component proof. The author, ROOT, and the structured-frame reviewer read the complete 8132-byte draft, SHA256 `e398b93cfb62f5412787f5c919340cd8f44ca869d7d3eae460f0cb2b273f3770`, and checked the probe contradiction, multiplication order, denominator, marking, and component claims. Publication changes only this receipt and the status line.
