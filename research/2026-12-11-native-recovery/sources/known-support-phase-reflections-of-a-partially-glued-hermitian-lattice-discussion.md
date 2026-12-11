# Known-support phase reflections after partial Hermitian gluing

LOCAL static companion to [partial Hermitian gluing and factored short lines](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md). Let O=Z[theta], theta^2=-n with n=2M, and let L be the supplied projective O-lattice in a positive Hermitian K-space, K=Q(theta). Use the convention that h is anti-linear in its first variable. Assume the actual acquired properties

    Re h(L,L) subset Z,       theta h(L,L) subset O.

Supply v in L of positive integer norm t=h(v,v), with t already FACTORED. The short-line source prices that factorization in its stated dimension range. Its invertibility/conductor guards remain in force. This note acquires an exact unitary modification supported only at explicitly factored rational primes. It does not reduce the unknown determinant class or produce an additional relation.

## A paid nontrivial phase

Apply the [prescribed native ray carrier](/tmp/factored-prime-carriers-in-a-prescribed-native-ray-class-discussion.md) to the principal class O, with a unit residue at all primes of 2M. It supplies a principal integral ideal (kappa), where

    kappa=a+b theta in O,     kappa bar(kappa)=m,

and m is the product of one or two DISTINCT written rational primes, all prime to 2M. Thus m is factored and nonsquare, so b is nonzero. The exact kappa, not just a prime norm or its ideal class, is supplied by that source. Its individually priced expected-polynomial invoice is used here. Set

    lambda=kappa/bar(kappa),       lambda bar(lambda)=1.

## The actual unitary operator and its support

Let P_v(x)=v h(v,x)/t be the K-linear orthogonal projector onto Kv. Define

    U(x)=x-(1-lambda)P_v(x)
        =x+2b v [theta h(v,x)]/[t bar(kappa)].          (1)

The second equality follows from 1-lambda=-2b theta/bar(kappa). It is the denominator cancellation relevant to the partially glued lattice: h(v,L) itself may contain theta^(-1), but the bracket in (1) is in O. The operator scales Kv by lambda and fixes its perpendicular. Therefore it is unitary, invertible, and

    det_K U=lambda.

Its inverse is given by the same formula with lambda replaced by lambda^(-1). Both are written rational K-linear maps of polynomial bit height.

For every prime ideal above a rational prime not dividing tm, (1) and its inverse preserve L. No DVR argument at a native conductor is needed: t and kappa are local units, and the bracket is integral in the actual local order. More explicitly, the two global containments

    tm U(L) subset L,          tm L subset U(L)

hold because m/bar(kappa)=kappa and similarly for the inverse. Consequently tm annihilates (L+U(L))/(L intersection U(L)). Its entire rational-prime support is contained in the supplied factorization of tm. HNF computes U(L), the intersection, the sum, their exact indices and any requested local records at those known primes. There is no hidden search for smooth output norms.

If a known prime factor of t divides the input N, the usual gcd and perfect-power preprocessing supplies the corresponding verified factor exit. On the remaining branch t is a unit at every unknown input prime. The carrier m is already a unit there. Hence this modification agrees with L at every unknown native prime, even when N has powers. Known dyadic/helper primes can simply remain in the explicit support list.

The determinant record is literal:

    det_O U(L)=(lambda) det_O L.

Thus the Picard class is unchanged and its principal scalar is acquired. The positive metric and Euclidean covolume are unchanged as well. This is an exact known-support unitary surgery, not an unpriced neighbor with a specified new class.

## What the operation does not remove

At an unknown prime dividing N, U is an automorphism of the actual local lattice preserving theta h. It therefore preserves the radical of theta h modulo theta. In particular it cannot convert an everywhere nonradical short line into a radical reference line by an uncharged local change. This distinction is essential: for the odd-rank minimal-discriminant partial glue, deleting a radical unit-norm K-line leaves a locally unimodular real complement, whereas deleting a nonradical unit-norm line creates two radical directions and a local real discriminant p^2. Ordinary LLL supplies no radical-line condition.

For instance, locally in a theta^(-1) Hermitian hyperbolic block, the vectors f+theta g and f-theta g have unit norms 2 and -2 at odd input primes. They are orthogonal, but their two O-lines span a sublattice of additive index p in that block when n has valuation one. This exhibits the extra discriminant in nonradical deflation. It is a local algebra calculation, not a positive global example or an experiment.

Every step of (1) is a public-input operation. The original private-half transcript law is preserved. The contractor has polynomial expected bit cost once v and the factored t are supplied; the carrier acquisition and all denominators are charged. Sequences of such isometric modifications still preserve the unknown determinant class. A nonisometric replacement, a controlled residual determinant descent, or a certified odd-incidence relation remains a separate acquisition task.

ROOT suggested recording this operation separately from the partial-glue compiler. The local radical distinction was independently checked with the ramified supplier. No arithmetic experiments, executable mathematical tests, archive edits or Git operations were used.
