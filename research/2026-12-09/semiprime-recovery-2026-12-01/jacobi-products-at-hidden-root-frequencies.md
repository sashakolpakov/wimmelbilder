# Products of shifted Jacobi readings at hidden-root frequencies

This tests an explicit nonlinear candidate for the public prediction problem in [the hidden-root note](hidden-root-moments-and-quadratic-phase-readings.md#a-publicly-scoreable-prediction-problem). Let N=pq for distinct odd primes. A fresh uniform b modulo N gives the predictor y=b^2 modulo N; the validation label is cos(2 pi b/N). The sufficient coefficient in that note is at a mixed square root u of one. Such u is a unit. The result below applies to every unit frequency, not just those roots.

Fix c_1,...,c_K modulo N before drawing the fresh b, and use the bounded predictor

    f(b) = product_{j=1}^K Jacobi(b^2-c_j,N).

The constants may depend on N and any prior training. Evaluation from y costs O(K poly(log N)) bit operations for an explicit list. Nevertheless, for normalized Fourier coefficients and K>=1,

    |f_hat_N(u)| <= min(1, 4K^2/sqrt(N))       whenever gcd(u,N)=1.

Thus K=exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4), leaves only N^(-1/2+o(1)) correlation. This does not meet the saved receiver's sufficient coefficient exp(-O(Q_N)). The calculation is a limitation of this candidate family, not a lower bound for factoring or arbitrary prediction from y.

## The local sum and the CRT factorization

Put F(X)=product_j(X^2-c_j) and, for ell=p or q, write

    S_ell(a) = sum_{x mod ell} chi_ell(F(x)) exp(2 pi i a x/ell),

with chi_ell(0)=0. CRT gives the exact formula

    f_hat_N(u) = S_p(-u q^(-1) mod p) S_q(-u p^(-1) mod q)/(pq).

Both local additive frequencies are nonzero when u is a unit. The polynomial F is monic, so its reduction at either prime is a nonzero polynomial of degree 2K, even if some constants collide or vanish modulo that prime.

Use [Fu and Wan, A Class of Incomplete Character Sums, corrected version of 6 January 2025, Theorem 4.6, printed page 16](https://arxiv.org/pdf/1303.3650v3#page=16). Specialize to extension degree one, the quadratic character, polynomial F and additive phase aX. In the theorem's notation D_1 is the sum of degrees of the distinct irreducible factors of F; D_2=1 and D_3=D_4=0. Its additive hypothesis holds: aX has a simple pole at infinity, whereas a nonconstant r^ell-r has pole orders divisible by ell. Thus

    |S_ell(a)| <= D_ell sqrt(ell),
    D_ell = deg rad(F mod ell) <= 2K.

No nonsquare hypothesis on F is needed in this specialization. Zeros excluded from the theorem's sum contribute zero in the displayed character sum. Multiplying the two estimates and dividing by N proves the bound. The local factorization and rad(F) are proof devices; the evaluator need not compute them or know either prime.

## Repetitions, zeros, and an exact one-factor check

Repeated factors cannot simply be removed: an even multiplicity still makes the Jacobi symbol zero wherever the factor vanishes. The cited estimate already includes these cases. If F is a square polynomial at a given prime, monicity makes its character one off its roots and zero at them. At a nonzero additive frequency the sum is therefore minus the sum of the phases at those roots, with magnitude at most 2K. If this square case holds at both primes, the bound improves to 4K^2/N.

For K=1 the local sum also has the identity

    S_ell(a) = sum_{t mod ell, t!=0}
                 exp(2 pi i (-c t-a^2/(4t))/ell),       a!=0.

Expand the quadratic character using its Gauss sum, and complete the square in the inner x-sum; the two character factors cancel. For c!=0 this is a Kloosterman sum, with the same 2sqrt(ell) upper bound. For c=0 the substitution t -> t^(-1) makes the sum exactly -1. In particular c=0 modulo N gives f_hat_N(u)=1/N at every unit u. The empty product is constant one and has coefficient zero at every nonzero frequency.

Accessible c_j, differences c_i-c_j, or evaluated values y-c_j may have proper gcds with N, which can be reported as checked factors. These are separate possible exits; a zero Jacobi value by itself does not say whether its gcd is proper or is N. The Fourier bound holds whether or not those checks are made. If the polynomial is supplied only through an implicit evaluator, its individual constants and differences are not automatically available.

## What the bound does and does not price

A fixed weighted sum of these product predictors, with each product containing at most K factors and total absolute coefficient weight at most L, has every unit-frequency coefficient at most 4LK^2/sqrt(N), by the triangle inequality. In particular a convex mixture of quarter-sized products still fails the sufficient coefficient criterion. Bounding the final output alone does not bound L, so this observation does not cover arbitrary cancellations in a large linear combination.

All bounds are uniform in the fixed constants and therefore remain valid conditional on prior training that fixes them before fresh b. Choosing constants in response to that same test b or applying an arbitrary nonlinear decoder to many distinct readings changes the family. A succinct polynomial circuit may evaluate a very high-degree F cheaply; the character-sum estimate still depends on its degree, not merely the circuit length. No lower bound for those wider interfaces follows here.

The public product readings are acquired at their stated evaluation cost. Their correlation is insufficient. The [constant-error canonical-bit receiver](constant-error-canonical-bit-receiver.md) still assumes a different requested-input source, and this note neither supplies it nor changes the all-input L_N[1/4,O(1)] target. No numerical target run or factoring fixture was performed.
