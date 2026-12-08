# Random padding and average canonical-bit errors

The [canonical-bit receiver](canonical-idempotent-bits-by-crt-padding.md) admits a uniform-unit average-accuracy premise after randomizing its padding. Error at most c/(log M)^2 averaged over all units modulo every odd M, together with uniform-unit average expected L_M[1/4,O(1)] work, suffices when c is a small absolute constant. This is a conditional receiver theorem. No source meeting these promises is constructed here. Logarithms below are natural.

## Query law and blinding

Let U_m be the units modulo odd m, and Q_m=U_m^2. For uniform beta in U_M, A beta^2 is uniform on the coset A Q_M and has the same local Legendre signs as A. Therefore e_M(A beta^2)=e_M(A) as canonical integers, including when M has repeated prime factors. Unit rejection has polynomial expected bit cost: if p_1<...<p_r divide M, then p_i>=i+1 implies M/phi(M)<=r+1<=1+log_2 M. No factorization is needed for that sampler.

For fixed odd d coprime to N, lift uniform alpha in U_N to A=alpha modulo N and A=1 modulo d. A fresh square blind has unconditional law uniform on S_(N,d)=U_N x Q_d under CRT. Conditional on alpha it is one square coset; the digits share that alpha. The density of S_(N,d) in U_(dN) is 2^(-omega(d)). Nonnegative average error and work bounds therefore restrict to this law with loss at most 2^(omega(d)).

## Random pads

For digit j, take the saved receiver's odd d_0 with 1<=d_0<2N and d_0=2^(-j) modulo N. Choose fresh h uniformly in {1,...,N} and use d=d_0+2Nh, M=dN. Oddness, coprimality and d^(-1)=2^j modulo N persist, so the saved identity remains

    e_M(A) = d [2^j e_N(alpha)]_N.

The requested parity is unchanged. Moreover d<2N^2+2N and M<3N^3. All public operations take polynomial expected bit work in log N.

Write tau(d) for its divisor count and K=floor(sqrt(2N^2+2N))<=2N. Then 2^(omega(d))<=tau(d)<=2 sum_(m<=K) 1{m divides d}. Divisibility is impossible if gcd(m,2N)>1; otherwise it selects one residue class of h modulo m. Consequently, for N>=3,

    E_h 2^(omega(d)) <= 2 sum_(m<=2N) (1/m+1/N)
                     <= 2 H_(2N)+4 <= 10 log N.             (1)

This divisor sum is an analytic bound, not a computation performed by the receiver. The final inequality uses H_t<=1+log t.

## Conditional expected bound

Assume a fresh source invocation at every odd M has uniform-unit average error at most c/(log M)^2 and uniform-unit average expected total work C(M)<=exp(O(Q_M)), where Q_M=(log M)^(1/4)(log log M)^(3/4). Constants must be uniform in M; bounded small moduli can be absorbed into them. Include every internal unsuccessful attempt in C(M).

At an odd splitting node N, sample alpha uniformly in U_N once, and schedule all k=ceil(log_2 N) calls using fresh random pads, blinds and source coins. For fixed h, restriction to S_(N,d) incurs the density loss above. Average h using (1), and use log M>=log N and k<=3 log N. The sum of digit-error probabilities is at most 30c. Thus c=1/1000 makes that sum less than 1/8.

If r=omega(N)>=2, mixed local signs have probability 1-2^(1-r). The union bound gives

    Pr(mixed signs and every digit correct)
      >= 1-2^(1-r) - sum_j Pr(digit j is wrong) >= 3/8.

No independence between digit errors is needed. Apply the unchanged reconstruction and proper-gcd verification. The stipulated call marginals must hold in this scheduled experiment; a persistent shared bad source state is not covered.

The expected work of each call is at most 10 log N times max_(M<3N^3) C(M). This uses the uniform upper bound, not independence between M and its density loss. All k calls and public overhead cost exp(O(Q_N)) in expectation. Renew all randomness between complete trials. If T is full trial cost and p its verified-split probability, the expected cost until success is E[T]/p, even when cost and outcome within a trial are dependent. Every attempted class is charged.

The source promises for every odd modulus also cover all reached recursion nodes and their pads. The saved primality, perfect-power and powers-of-two checks, and the polynomial number of recursion nodes, preserve the conditional all-input L_N[1/4,O(1)] bound. The actual source is still missing.

## Limits of the premise

Small average errors on the actual blinded marginals suffice directly if their sum is less than 1/2 by a quantitative gap. Positive mean advantage alone is different. Square blinding stays within a local-sign class; a positive advantage averaged across classes need not hold in each class, so ordinary majority amplification is not justified. A supplied positive advantage on each reachable coset, with fresh coins, would permit it.

For example, on a distinct-prime semiprime the four sign classes each have mass 1/4. An abstract source can invert its answer on the first mixed class at one digit and on the second mixed class at another. Each marginal is correct with probability 3/4, yet no mixed alpha has both digits correct. This is a counterexample between promises, not an efficient source or a lower bound against another decoder; it does not imply that every wrong transcript fails verification.

The [Alexi–Chor–Goldreich–Schnorr paper, Section 6 and Theorem 3](https://mit6875.github.io/FA23HANDOUTS/rsa-hardcore-bit.pdf#page=11) concerns a modified Rabin permutation on a restricted message space for Blum integers. Its prediction promise is not the canonical-idempotent promise above. No transformation between them is supplied here. For unrestricted uniform nonzero x modulo odd N, x and N-x have identical squares and opposite parity, so a predictor receiving only the square has no parity advantage. The domain convention matters before any cost analysis.

Root and two independent reviewers checked the query laws, divisor estimate, union bound and expected-cost transfer. No fixtures or target runs were used. The all-input quarter-exponent goal remains unproved.
