# A constant-error canonical-bit source would suffice

This is a conditional factoring reduction. It combines the [three-prime pad sampler](three-prime-factored-pads.md) with the requested-tag Fourier learner described in [the hidden-root note](hidden-root-moments-and-quadratic-phase-readings.md#sufficient-accuracy-on-the-actual-distribution-of-tags). It does not construct a canonical-bit evaluator. The learner needs fresh observations at requested, sometimes correlated, tags; independent uniformly random labeled records alone are a different interface.

For an odd integer M, let e_M(A) be the canonical representative in [0,M) of the idempotent that is zero at each prime-power component where the unit A is a quadratic residue, and one at each remaining component. Assume a single public procedure, given M and a requested unit A modulo M, returns a bit. At every odd M suppose:

* its probability of disagreeing with e_M(A) modulo 2, averaged over uniform A in U_M and its own coins, is at most epsilon_0=1/1024;
* its total expected bit work, averaged over the same distribution, is at most C(M)=exp(O(Q_M)), with uniform constants and Q_M=(log M)^(1/4)(log log M)^(3/4);
* invocations are independently reset, including repetitions at the same input. A deterministic procedure is also allowed. The expectation includes all unsuccessful internal work.

The finite small-modulus range is immaterial to this asymptotic notation. No pad factorization is supplied to this assumed procedure. Under these assumptions, every integer N>=2 has a complete classical factorization in expected exp(O(Q_N)) bit work. This statement replaces a shrinking error requirement on the source by a fixed constant; it does not weaken the requirement that the source itself be paid for.

## The fixed signal and its actual observation law

At a splitting node, handle factors of two, primes, and perfect powers by the usual exact polynomial-bit procedures. Trial-divide through y=100 ceil(log_2 N), returning any proper factor found. On a surviving odd composite that is not a prime power, every prime divisor exceeds y, there are at least two distinct prime divisors, and

    delta = 1-phi(N)/N <= sum_{p|N} 1/p < 1/100.

Draw alpha uniformly from U_N and retain it for one complete decoder trial. Write e=e_N(alpha). For each requested tag a modulo N define the following fresh procedure.

1. If gcd(a,N)>1, return zero. A proper gcd may also be retained as an already checked split. The conceptual decoder can finish its scheduled calls before reporting it.
2. Otherwise use a fresh three-prime pad d with d=a^(-1) modulo N, prescribing the unique odd representative modulo 2N. Its complete factorization is produced by that sampler, and omega(d)<=3.
3. Form A_0 by CRT from alpha modulo N and 1 modulo d. Draw a fresh uniform unit t modulo M=dN and query the assumed source at A=A_0 t^2 modulo M. Return (-1)^bit.

All pad, blind, and source randomness is fresh on every invocation. Conditional on alpha and a, this gives one fixed mean f_alpha(a) in [-1,1]. At a repeated tag, two fresh invocations have independent noises conditional on alpha and that tag.

The [canonical representative identity](canonical-idempotent-bits-by-crt-padding.md) gives

    e_M(A) = d [a e]_N,

where [.]_N denotes the representative in [0,N). Thus the intended unit-tag sign is P_e(a)=(-1)^[a e]_N. This identity is unchanged by the square blind.

Fix a unit a and a possible retained pad d before averaging over alpha. Independent uniform alpha and the blind give exactly the uniform law on U_N x U_d^2 under CRT. On its support its density relative to uniform U_M is 2^omega(d)<=8; that support has uniform-unit mass 2^(-omega(d)). Consequently the error probability averaged over alpha is at most 8 epsilon_0, for every such a,d. Averaging further over the actual pad law and uniform unit tags gives

    E_alpha E_{a in U_N} Pr(wrong sign | alpha,a) <= 1/128.

Call alpha good when its mean unit-tag error is at most 1/16. Markov's inequality shows that at most 1/8 of alpha are not good. The independent local quadratic characters of uniform alpha make e mixed (e neither zero nor one) with probability 1-2^(1-omega(N))>=1/2. Without assuming independence of these two events, alpha is mixed and good with probability at least 3/8.

## A useful heavy coefficient

For a mixed e put g=gcd(e,N), h=N/g, and e=g r. Here 1<g<N, h>=3 is odd, gcd(r,h)=1, and g,h consist of disjoint full prime-power components. Since g is odd,

    P_e(a)=(-1)^[a r]_h.

For the parity function P(y)=(-1)^y on Z_h, its normalized Fourier coefficient at k=(h-1)/2 has magnitude

    |P_hat(k)| = 1/[h sin(pi/(2h))] >= 2/pi.

Composition with multiplication by r and periodic lifting to Z_N therefore gives a coefficient of P_e at

    s = g [k r]_h

with this magnitude. Since k and r are units modulo h, gcd(s,N)=g is a proper factor. Neither this frequency nor g,h,r needs to be known by the decoder.

For good alpha the uniform-tag L1 discrepancy obeys

    E_{a mod N} |f_alpha(a)-P_e(a)|
        <= delta + 2 E_{a in U_N} Pr(wrong sign | alpha,a)
        < 1/100 + 1/8 = 0.135.

The nonunit term is at most delta because f_alpha is zero there. Every Fourier coefficient changes by at most this L1 discrepancy. Hence at the useful frequency

    |f_alpha_hat(s)| >= 2/pi-0.135 > 1/2.

The last strict inequality already follows from pi<22/7.

## Requested pairs, decoding, and expected work

The Fourier part of the hidden-root note does not require that a heavy frequency be a unit or a square root. Only its final checking step uses that particular interpretation. Here check gcd(s',N) for each decoded frequency s', accepting only a proper divisor.

For completeness, set rho=1/2, and let D be the smallest power of two at least 100N/rho. Extend the fixed f_alpha periodically, then restrict it to Z_D. If k'=round(Ds/N), the complete-block geometric-sum estimate gives

    |f_alpha,D_hat(k')|
      >= (1-N/D)(2/pi)(rho-pi N/D)-N/D > rho/2.

The subgroup-energy learner tests frequency classes j modulo b, b|D. Each class mass is the expectation of

    Y_1 Y_2 cos(2 pi j v/b),

where x is uniform modulo D, v is independently uniform modulo b, and Y_1,Y_2 are two fresh calls at x modulo N and ((x+vD/b) modulo D) modulo N. Conditional independence of the calls makes their product mean equal the product of the two fixed means. For a real function, conjugate Fourier masses agree, so averaging the cosine selects the claimed class mass. This holds for nonunit frequencies and for coincident tags as well.

Use tau=rho^2/4=1/16 and class retention threshold 3tau/4. Bound the sampling error by concentration and certify the separate numerical cosine error. A union bound over capped node tests gives simultaneous total estimation error strictly below tau/4 with probability at least 3/4, using polynomially many calls and bit operations in log N. On the successful estimation event, every class containing a coefficient of squared magnitude at least tau survives, and each retained class has mass at least tau/2. Parseval gives at most 2/tau such classes; a larger deterministic live-class cap bounds even unsuccessful trials. The details are the [subgroup-energy argument](../round92_fourier_mask.md#3-an-implemented-subgroup-energy-tree), with independent observations of the means substituted for exact values. Rounding k'N/D recovers s exactly for the useful candidate, because N/(2D)<1/2.

Let C_alpha be the total work of one tag procedure, averaged over all uniform tags modulo N, its pad sampler, its blind, and its source coins, with alpha held fixed. All failed proposals are included. The same density bound on nonnegative costs, together with the polynomial expected pad work, yields

    E_alpha C_alpha <= poly(log N)
       + 8 sup_{N^21<M<6*2^20*N^21} C(M)
       = exp(O(Q_N)).

The cost of uniform unit sampling is polynomial here and also at the padded modulus: all surviving prime factors of N exceed y, and the pad has at most three prime factors. The sampler guarantee is uniform in the requested unit residue for sufficiently large N.

Now fix alpha before conditioning on any decoder history. For every newly scheduled pair, each of its two positions separately is uniform modulo D, regardless of the current frequency class. Reducing modulo N gives each tag probability at most 1/N+1/D. Both calls are scheduled regardless of the first response. Thus the pair's conditional mean work is at most 2(1+N/D) C_alpha. The deterministic cap on the number of pairs bounds total conditional work by poly(log N)(1+C_alpha), for every alpha, including bad ones. Averaging alpha only after this bound proves the claimed quarter-exponent trial cost. No deadline is imposed, and no cost bound is conditioned on successful decoding or on a favorable alpha.

Every mixed good alpha has decoding success at least 3/4. A complete trial therefore returns a checked proper factor with probability at least (3/8)(3/4)=9/32. Independent full trials have expected work E[T]/Pr(success); this renewal identity does not require independence between a trial's answer and its running time. Exact gcd verification prevents a spurious frequency from becoming a false factor. Recursing on the checked factors, including prime-power multiplicities, uses only polynomially many nodes in log N and preserves exp(O(Q_N)) expected total bit work. Complete exact factoring covers the fixed finite range below the new pad-sieve cutoff, as in the pad proof; no numerical cutoff is asserted.

The unresolved premise is the canonical-bit source with the stated accuracy and work at every odd modulus. Neither the paid padding nor the Fourier decoder supplies that premise. No acquisition construction, target run, or numerical factoring fixture is claimed here.
