# Dyadic clustering in the calibrated quadratic compiler

This checks one proposed repair of the compiler in
`alpha-priority-2026-12-02/evidence/9842b1268c57-calibrated-quadratic-unit-compiler-tradeoff.md`.
It supplies neither a new factoring algorithm nor a general obstruction to
nonlinear marks.

Put h_i(X)=X^2+d_i X+1 and F=product h_i-X, with s>=2 and
d_i in Z[1/2]. Suppose v_2(d_i)=-M, M>=1, and
v_2(d_i-d_j)>=L for every pair, where L>M(1-1/s).
Valuations below extend v_2, so v(2)=1. For every root alpha of F in
the algebraic closure of Q_2,

    v(alpha) in {M,-M},
    v(h_i(alpha))=v(alpha)/s for every i.

To prove the first claim, write t=v(alpha). Outside t=+-M the minimum
of 2t,t-M,0 is unique, and hence is v(h_i(alpha)) for all i.
The identity product h_i(alpha)=alpha gives
s min(2t,t-M,0)=t. In each open interval separated by -M,M
this is impossible: for t<-M it gives (2s-1)t=0; for
-M<t<M it gives t=sM/(s-1)>M; for t>M it gives t=0.
The same middle calculation includes t=0.

Now select an i attaining the least valuation a of the h_i(alpha).
Their valuations sum to t, so a<=t/s. Their pairwise differences
are (d_i-d_j)alpha, of valuation at least L+t>t/s for both
t=M and t=-M. The ultrametric inequality therefore forces every
h_j(alpha) to have valuation a. Thus a=t/s.

In any number-field component K of F, each ratio h_i(alpha)/h_s(alpha)
is consequently an ordinary global unit. Outside 2 the marks are already
units by the compiler's explicit inverses over Z[1/2]; at every prime
above 2 the displayed valuations cancel. This is an actual removal of
the valuation directions, without a class-group computation.

It leaves s-1 independently tagged ratios from s marks. If K is the
whole totally complex degree-2s field, its ordinary unit rank is s-1.
Thus this construction alone supplies no rank surplus. This is not a
claim that the ratios are independent, nor that a useful square relation
cannot occur. Torsion and square classes must still be accounted for in
any proposed extraction argument.

There is also an elementary incompatibility with the compiler's
particular small-coefficient positivity certificate. A dyadic rational
with valuation at least L>0, if nonzero, has absolute real value at least
2^ceil(L). Therefore distinct d_i,d_j satisfying the clustering condition
cannot both satisfy |d_i|,|d_j|<1/(2s). Indeed their real difference
would be less than 1/s. Repeated coefficients give repeated public tags;
they do not manufacture independently sampled roots of that tag.

The conclusion is restricted to this clustering repair and that explicit
positivity certificate. Other signatures, proper components, nonclustered
valuation cancellations, and other source distributions are not excluded.
No L_N[1/4,O(1)] acquisition follows.
