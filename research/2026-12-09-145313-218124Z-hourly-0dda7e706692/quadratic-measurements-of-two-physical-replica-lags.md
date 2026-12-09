# Quadratic measurements of two physical replica lags

Let n>1 be odd, L=ceil(log_2(2n)), and m>=1 be binary. At one shared unit low u modulo n take four high digits J_i with one global normalization of product_i |F_n(u+nJ_i)|^{2m}, where F_n(z)=sum_{t^2=1 mod n^2} e_{n^2}(tz) and e_d(x)=exp(2 pi i x/d). Write

    Delta_1=2u(J_1-J_2) mod n, Delta_2=2u(J_3-J_4) mod n.

These are two physical high-digit differences on four split-conic Fourier lines with a common square low. This note measures both lags from that same record. It does not replace their shared multiplier by independent units. [Exact joint law and its full-pair sampler](sampling-two-physical-lags-at-one-hidden-low.md)

Supply an integral symmetric matrix H=[[a,b],[b,c]] with gcd(ac-b^2,n)=1, and put Q(X,Y)=aX^2+2bXY+cY^2. Also supply a unit stride s modulo n and an offset beta. There is an exact sampler for either of the following separate measurements from a fresh record:

* a sign with mean Re(e^{2 pi i phi} E e_n(s Q(Delta_1,Delta_2))), for rational phi;
* the bin of [beta+s Q(Delta_1,Delta_2)]_n in the partition with endpoints floor(jn/B), 0<=j<=B, 1<=B<=n.

The observations do not include the two lags or the low. On every odd input, computing the function of the acquired full pair gives expected cost (1+min(sqrt(m),n^{1/4})) times a polynomial in L, log(2m), log(2B), and the written inputs.

**A sharper rough-input bound.** Suppose every prime divisor exceeds 2m and omega(n)<=r for a supplied fixed r. Put V=(1+ceil(2sqrt(m)))^r. Apart from a polynomial in the written input lengths, the expected sign cost is

    1+min(1,V^2/n) n^{1/4},                                      (1)

and the expected bin cost is

    1+min(1,2B L(L+1)^r V^2/n) n^{1/4}.                          (2)

In particular on balanced distinct-prime inputs the sign has polynomial expected work throughout m<=n^{3/8}; for polylogarithmic B the same holds after dividing this cutoff by a sufficiently large polynomial in L. The promise p>2m is understood. Numerical m is not enumerated on the opened branches. These measurements do not provide a fine scalar value of their possibly tiny mean, nor a factor-recovering bias at the all-input L[1/4,O(1)] target.

## Completing the two-dimensional Gauss sum

Work first under the roughness promise. Let D=p^e || n, P=n/D, and let r_D be the signed residue of 2P^{-2}u modulo D. The local normal digit k has weight cos^{2m}(pi(k+r_D/D)/D). Put

    h_j=binom(2m,m+j)/binom(2m,m), |j|<=m,
    C_m=sum_j h_j^2=binom(4m,2m)/binom(2m,m)^2.

The local row normalizer is constant because p>2m. The differences delta_1=k_1-k_2 and delta_2=k_3-k_4 are independent of the uniform unit low and of each other; each has Fourier coefficients h_j^2. The physical pair is (u_D P delta_1,u_D P delta_2). Thus its characteristic at a supplied integer k has local phase e_D(k u_D^2 P Q(delta_1,delta_2)). The shared u_D remains in this expression. [Local Fourier computation and common-unit multiplier](sampling-two-physical-lags-at-one-hidden-low.md#the-exact-local-joint-density)

Set g_D=gcd(k,D), q=D/g_D. In a term with Fourier labels alpha,beta in [-m,m], summing over lifts modulo q gives zero unless g_D divides both labels. If they are divisible, put v=(alpha/g_D,beta/g_D)^T. For q>1 define

    kappa_q=Jacobi(-det(H),q),
    c_v=-(4(k/g_D)P)^{-1} v^T H^{-1}v mod q.                     (3)

Every inverse exists. Completing the nonsingular binary quadratic form gives its normalized sum

    (g_D/D) kappa_q e_q(c_v u_D^{-2}).                            (4)

One elementary proof diagonalizes H over the odd prime-power ring by an invertible linear change. If a diagonal entry is a unit, eliminate the cross term; if neither is, the unit determinant makes the off-diagonal entry a unit, and replacing a coordinate by the sum of the two gives a unit diagonal entry. The product of the two one-variable Gauss sums has phase Jacobi(-det(H),q). The factors (k/g_D), P, and u_D^2 enter its determinant as squares and leave that phase unchanged. Translation by -(2(k/g_D)u_D^2 P H)^{-1}v gives (3)-(4). For q=1 use kappa_1=1 and phase one. [Odd quadratic Gauss sums and reduction by the coefficient gcd](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components)

Reduction of the uniform unit u_D to q is uniform on its units, as is its inverse. Hence averaging (4) replaces its last factor by S_q(c_v)=average_{z in U(q)} e_q(c_v z^2), with S_1=1. If Phi(k)=E e_n(kQ(Delta_1,Delta_2)), multiplication of the local factors gives

    |Phi(k)| <= C_m^{2omega(n)} gcd(k,n)/n.                       (5)

This holds at nonunit frequencies too. In particular it is a genuinely joint quadratic calculation, not the product of two squared-lag character values.

## A bounded coefficient score with binary m

With the factors available, no list of m^2 labels is needed to use (4). Independently at each D draw alpha,beta with distribution h_j^2/C_m. This is the centered Hypergeometric(4m,2m,2m) distribution, with a constant-success dyadic Gaussian envelope and factorial-log guards polynomial in log(2m) and the requested precision. [Exact compact label sampler](sampling-two-physical-lags-at-one-hidden-low.md#drawing-the-labels-without-a-numerical-m-inventory)

Return local score zero when g_D fails to divide both labels. Otherwise draw a uniform unit z modulo q, or use z=0 when q=1, and return kappa_q e_q(c_v z^2). Multiply these local scores and the real scale C_m^{2omega(n)}gcd(k,n)/n. Call the result X_k. Then

    E X_k=Phi(k), |X_k|<=C_m^{2omega(n)}gcd(k,n)/n.                (6)

The Jacobi symbols, inverses and phases use the known factors and ordinary modular arithmetic. A unit draw by gcd rejection has expected polynomial work. C_m is evaluated by the factorial-log formula; the scale has O(L log(2m)) logarithmic size. Certified phases and independent lazy comparisons implement subsequent coins in expected polynomial bit work. This is a bounded unbiased score on the opened branch; it is not asserted to be a deterministic fine evaluation of Phi.

For the sign let rho=min(1,V^2/n). With probability 1-rho return a fair sign. On the other branch factor n using the factorial-block algorithm. If rho<1, draw X_s and then a sign with conditional mean Re(e^{2 pi i phi}X_s/rho). This is legitimate by C_m<=1+sqrt(pi m)<=1+ceil(2sqrt(m)). If rho=1, instead draw the actual four-replica pair with the supplied factors and return its phase coin directly. The resulting mean is the desired one. Factorization costs n^{1/4} poly(L); all other expected work is polynomial in the binary inputs, proving (1). [Factorial-block search](sampling-product-congruences-by-prime-size.md)

## One signed score contracts all interval frequencies

For a cyclic interval I, put q_I=|I|/n and K_I(k)=n^{-1}sum_{x in I}e_n(-kx). For nonzero signed k with |k|<=n/2, a geometric sum gives |K_I(k)|<=1/(2|k|). Fourier inversion gives the actual correction

    Pr([beta+sQ]_n in I)-q_I
        =sum_{k!=0} K_I(k)e_n(k beta)Phi(ks).                    (7)

With the factors available, choose d uniformly among all positive divisors of n by independent uniform exponents at each prime. This needs no divisor list. Next choose l uniformly in {0,...,L-1}, choose j uniformly among integers in [2^l,2^{l+1}), and retain it with probability 2^l/j. Return a null proposal on rejection or if dj>n/2. Otherwise choose a fair sign and propose k=+dj or -dj. Writing tau for the divisor count and sigma_1 for the sum of positive divisors, the unconditional mass of a nonzero proposal is

    q(k)=sigma_1(gcd(k,n))/(2L tau(n)|k|).                        (8)

Indeed every divisor d of gcd(k,n) contributes d/(2L tau(n)|k|). The unused probability is the null proposal. Both divisor functions needed here are products of known local finite sums.

Return zero on null, and otherwise draw an independent score X_{ks} from (6) and return

    T_I=Re(K_I(k)e_n(k beta)X_{ks})/q(k).

This contracts the entire signed sum (7) in expectation, despite retaining only one frequency per draw. Since s is a unit, gcd(ks,n)=gcd(k,n), and sigma_1(g)>=g. Consequently

    E T_I=Pr([beta+sQ]_n in I)-q_I,
    |T_I|<=kappa_0=L tau(n) C_m^{2omega(n)}/n.                   (9)

No numerical loop over frequencies, divisors, or Fourier labels is hidden in (9). The score uses one shared physical pair law through its characteristic formula; it does not multiply independent physical-lag measurements.

## Making the exact bin law

The supplied equal partition has every nonempty baseline mass q_I>=1/(2B). Use the public rational bound kappa=L(L+1)^r V^2/n>=kappa_0 and theta=min(1,2B kappa). The divisor bound follows from tau(n)=product(e+1)<= (L+1)^r. On a closed gate return the bin of a uniform residue. On an open gate factor n. If theta=1, draw the actual factored pair and return its bin.

When theta<1, propose a bin with probability q_I, draw a fresh score T_I, and accept the proposed bin with probability

    (1+T_I/(theta q_I))/2.                                      (10)

It lies in [0,1] because theta q_I>=kappa_0. The expected acceptance per attempt is exactly one half: the corrections in (7) add to zero across the partition. Restart the bin proposal and score after rejection. The accepted open-gate bin law is q_I+(Pr([beta+sQ]_n in I)-q_I)/theta. Mixing with the closed gate therefore gives exactly the required law. This is the same finite mixture argument as the one-squared-lag interval construction, now using the rank-two bound and the uniform-divisor proposal. [Exact correction-to-bin construction](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#a-bounded-unbiased-score-for-an-interval-correction)

All interval endpoints, divisor choices and harmonic proposals use exact integer or rational arithmetic. For the remaining finite-bit guards, tau(n)<=n and sigma_1(g)>=1 give q(k)>=1/(L n^2). The nonzero geometric denominator in K_I has magnitude at least 4/n. Also q_I>=1/n, and on the nontrivial gate theta q_I>=kappa>=1/n. The scale C_m^{2omega(n)} has polynomial logarithmic height in the binary inputs, and rho>=1/n in the nontrivial sign branch. These inequalities bound the extra absolute precision for every division and product by a polynomial in L and log(2m). After sampling the discrete labels and phases, use an independent uniform tape for each acceptance comparison and refine certified values until decided. At precision v the ambiguous tape interval is O(2^{-v}), so summing polynomial refinement costs gives polynomial expected work. Factoring is charged only on the gate, whose probability is theta. This proves (2).

## The public quadratic baseline and the remaining normalization

For two independent uniform residues X,Y modulo n, the same Gauss calculation gives an exactly computable scalar

    Phi_0(k)=E e_n(kQ(X,Y))
            =(g/n) Jacobi(-det(H),n/g), g=gcd(k,n),              (11)

including Phi_0(0)=1 with Jacobi(.,1)=1. This requires only a gcd and a Jacobi symbol, not the factorization. It can be subtracted inside the coefficient score, replacing its bound by (C_m^{2omega(n)}+1)g/n. Thus the public uniform-pair contribution is explicitly identified and can be canceled in a signed expectation.

This cancellation does not supply the scalar (n/g)(Phi(k)-Phi_0(k)) to ordinary absolute accuracy. The algorithm returns a bounded coin or a bin with the original small correction and charges its rare opened branch. Reading the rescaled correction by ordinary sampling incurs its variance cost. Likewise a signed combination of temperatures must charge its coefficient magnitudes and accuracy; finite Gauss completion does not acquire a normalized hidden-CRT label sum after that amplification.

The positive result is the exact same-record quadratic measurement with the invoices (1)-(2), and the all-input full-pair fallback. It is distinct from both a quadratic measurement of one unphysical lag and separate measurements of two marginal laws. The construction uses the shared-low joint source's compact hypergeometric labels and the one-squared-lag source's signed interval-mixture mechanism. No target factoring theorem is inferred.
