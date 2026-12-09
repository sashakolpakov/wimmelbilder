# General whole-N generator normalization

This root-derived formula was checked algebraically by the companion. It is a possible gate for a larger ideal/phase construction, not a source law.

Let N=pq be a distinct-prime odd semiprime, D=c0*N with c0 coprime to N, and h^2=kappa*v modulo N for an N-unit signed ideal norm v. Suppose a public generator alpha=x+y*sqrt(D), with N-unit rational denominators, multiplies that ideal and the final actual rational content divisor is d. Strip common rational N-content from x,y first. If a gcd separates p and q, return that proper factor. Thus on the unresolved whole-N branch x=N*z and y is an N-unit. The norm then has valuation exactly one at each original prime:

    Norm(alpha)=N*delta,
    delta=N*z^2-c0*y^2,
    delta=-c0*y^2 modulo N.

After dividing the known ramified ideal J_N=(N,sqrt(D)), the signed norm label is v_new=delta*v/d^2. With d an N-unit, take

    kappa_new=-kappa*c0,
    h_new=(c0*y/d)*h.

Then h_new^2=kappa_new*v_new modulo N. Cancel known helper squares afterward. This preserves the original conditional fiber by a public unit multiplier. In the ordinary norm-unit branch the multiplier is x/d. Fractional-ideal and content conventions must be verified in the consuming construction; this note does not assume them away.

For the companion's proposed bounded phase sampler, a stronger gate may avoid this branch: if the new integral ideal has norm at most 8*sqrt(D)<N and its old norm and denominator are N-units, any nonunit gcd of the new norm with N is already proper. This size premise was still being audited when the formula was recorded. No phase sampler, useful-return bound, or full factoring bound is asserted here.
