# Binary powers of complex affine factors can concentrate on exact products

There is an explicit, constant-size product of complex affine reciprocal factors whose squared weight isolates the proper factor pairs of every composite integer. Its affine coefficients and the binary descriptions of its positive integer powers have polynomial bit length. The powers themselves are exponential in the input length. The [acquired affine supplier](complex-affine-reciprocal-measurements-on-lattice-polygons.md) charges numerical powers, and therefore does not acquire this bank at the desired quarter exponent. This supplies an informative bank under a different representation cost, not its aggregate.

## A fixed fourth-power identity

Let N>1 be odd, let L be its bit length, and take integer operands 0<=X,Y<2^L. Set H=(XY-N)^2. The following identity has nine signed affine fourth powers:

    24H = 2(N+1)(X+Y)^4 + 2(1-N)(X-Y)^4 - 4X^4 - 4Y^4
          - N[(X+Y+1)^4 + (X+Y-1)^4]
          + N[(X-Y+1)^4 + (X-Y-1)^4] + 24N^2*1^4.       (1)

For verification, X^2Y^2=[(X+Y)^4+(X-Y)^4-2X^4-2Y^4]/12, while

    48XY = (X+Y+1)^4+(X+Y-1)^4-2(X+Y)^4
           -(X-Y+1)^4-(X-Y-1)^4+2(X-Y)^4.

Write (1) as 24H=sum_j q_j ell_j^4, with integer q_j and integer affine ell_j. On the integer box and its real convex hull 0<=X,Y<=2^L-1,

    sum_j |q_j| = 24N^2+8N+8 < 40*2^(2L),
    |ell_j| < 2^(L+1).                                      (2)

All nine forms and coefficients are computed directly from N; no factors or hidden parameters are used.

## The rational weight

Put a=L+1, m=3L+10, and delta=2^(-m). Define the positive rational function

    Phi(X,Y) = product_{q_j>0} (1+4 delta^4 ell_j^4)^(-a 2^(4m) q_j)
               product_{q_j<0} (1-delta^4 ell_j^4)^(-4a 2^(4m) |q_j|).  (3)

Every base is positive throughout the real convex hull above: delta^4 ell_j^4 is much smaller than 1/2. Every power is a positive integer. Each quartic base has a written factorization into four complex-rational affine forms. With i^2=-1,

    product_{r=0}^3 (1+i^r t) = 1-t^4,
    product_{r=0}^3 (1+i^r(1+i)t) = 1+4t^4.                (4)

Use t=delta ell_j. None of the affine factors vanishes on that real box, since |delta ell_j|<1/4. Thus (3) is exactly a product of at most 36 complex-affine reciprocal factors, each raised to a positive integer power. Constant factors can be kept as constant affine forms.

The factor coefficients and binary powers all have O(L) bits. Their numerical powers are 2^O(L), and already a nonconstant term has power at least 2^(4m). Exact expanded rational heights can also be exponential; that cost comes from these explicitly encoded powers. Writing a power in binary does not pay for its expansion or its sum over the operand domain.

## Uniform error and actual visibility

For 0<=t<=1/2,

    0 <= t-log(1+t) <= t^2,
    0 <= -t-log(1-t) <= t^2.

Apply these inequalities to the two kinds of factors in (3). Their first-order logarithmic terms add exactly, by (1), to -96aH. Consequently

    log Phi(X,Y) = -96a(XY-N)^2 + e(X,Y),
    0 <= e(X,Y) <= 16a delta^4 sum_j |q_j| ell_j^8
                  <= epsilon_L := (L+1) 2^(-2L-22).       (5)

The last bound follows from (2) and m=3L+10. It holds on the entire real convex hull of the integer box, not only at target words. The pointwise logarithm is used for the proof; the bank itself is the exact rational expression (3).

At a true integer pair Phi>=1 and Phi^2<=exp(2 epsilon_L). At a false integer pair the residual square is at least one, so

    Phi^2 <= exp(-192(L+1)+2 epsilon_L).                  (6)

There are at most 2^(2L) operand words and fewer than 2^L true words, since each positive X determines at most one Y and X=0 cannot give N. For every subset C of the integer box, including every physical interval prefix, let D_C count its exact product pairs. Equations (5)--(6) give

    0 <= sum_{w in C} Phi(w)^2-D_C
       <= 2^L[exp(2 epsilon_L)-1]
          +2^(2L)exp(-192(L+1)+2 epsilon_L) < 1/16.       (7)

For example exp(2 epsilon_L)-1<=3 epsilon_L, and L>=2 makes both displayed terms far smaller than the claimed constant. No estimate on the number of divisors is required.

Restrict now to the proper domain 2<=X,Y<N. For every composite N this domain contains a true pair. Its single real feature Phi has true squared-energy fraction greater than 16/17 by (7). Thus an all-input, constant-visibility bank is explicitly acquired with polynomial binary description. The numerical-power condition in the existing supplier fails on this bank.

## What an aggregate would still have to do

If one could approximate the actual sum in (7) on every physical interval prefix to additive error at most 1/4 in exp(O(Q_N)) work, where Q_N=L^(1/4)(log(L+2))^(3/4), rounding would recover the exact prefix count. Additive bisection would yield a proper factor in O(L) such queries, followed by division verification. The error budget is absolute and constant; no exact reduced rational denominator is requested. In this example one does not need the generic finite-height Gram lower bound, because every true word already has weight at least one.

The [existing supplier](complex-affine-reciprocal-measurements-on-lattice-polygons.md) does not give this price: its Taylor degree, coefficient heights and weighted-polynomial summation depend on the numerical powers. Likewise the [edge-window receiver](visible-affine-reciprocal-banks-and-edge-windows.md) depends on the resulting numerical approximation degree. The small binary representation of (3) does not meet either affordable-input premise.

The cancellations in (5) identify an explicit target for a stronger source: a coupled quartic Gaussian, approximately exp[-192(L+1)(XY-N)^2] for the squared bank. Summing separate affine factors, or evaluating at an individual word, is insufficient. A supplier for a quadratic phase at each fixed frequency does not by itself acquire its integral over frequencies. No quarter-cost aggregate of (3), and no all-input quarter-exponent factoring algorithm, is established here. This distinguishes acquiring an informative binary-power expression from acquiring its same-pair measurements.

This is a symbolic construction. No arithmetic target run, factoring fixture, or numerical simulation is used.
