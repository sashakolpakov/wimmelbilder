# Filtering known pads by distinct prime count

The supplied factor lists in the [factored-padding receiver](factored-pads-and-canonical-wrap-bits.md) permit a further rejection test with constant acceptance probability. Every retained pad satisfies

    2^omega(d) <= (log N)^(log 2+o(1)).

Consequently, for any fixed eta>0, uniform-unit average canonical-bit error at most c/(log M)^(1+log 2+eta), together with the same uniform average expected L_M[1/4,O(1)] source work, suffices for the conditional all-input receiver. Choosing 0<eta<1-log 2 weakens the accuracy premise of the previous note. It does not construct that source or establish the requested factoring bound. All logarithms without a subscript are natural; omega counts distinct prime factors.

## An elementary tail bound in the progression

Put B=2N>=6. Before conditioning on the existing sampler's eligible set E, the pad d is uniform in the H=3B^19-point progression

    3B^20-B <= d < 6B^20-B,       d=r modulo B,

where gcd(r,B)=1. The [existing sampler](two-factored-offsets-in-a-prescribed-residue-class.md) gives P(E)>rho=0.019 and returns both the pad and its complete factorization, in polynomial expected bit work. These premises are unchanged.

For the following proof only, let z=B^4 and let P be the primes at most z that do not divide B. Define

    X(d)=sum_(p in P) 1{p divides d},
    A=sum_(p in P) 1/p,       m=|P|<=B^4,       L=log log B.

Each such prime selects one residue class of the progression index. Distinct primes p,q similarly select one class modulo pq. Thus

    |P(p divides d)-1/p| <= 1/H,
    |P(pq divides d)-1/(pq)| <= 1/H.

In particular EX<=A+m/H. The reciprocal-prime upper bound (3.20) of [Rosser and Schoenfeld, p.70](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7), with its constant B_1<0.262, gives

    EX <= L+log 4+0.262+1/(4 log B)+B^(-15)/3
       < L+1.79 < L+2                 (B>=6).

This finite margin includes the progression's counting error. Writing each marginal and pair probability as its reciprocal plus its counting error shows that the absolute covariance of two distinct indicators is at most 3/H. Consequently

    Var X <= EX+3m(m-1)/H
          < L+1.79+B^(-11) < L+3.

There are at most five distinct prime factors of d above B^4: six would have product greater than B^24>6B^20>d. Therefore omega(d)<=X(d)+5. Chebyshev's inequality now gives the uniform, finite bound

    P{omega(d)>L+7+32 sqrt(L+3)} <= 1/1024.       (1)

The prime sums, the indicators and their moments are proof devices. No primes through B^4 are enumerated by the procedure.

## A rational cutoff and paid rejection

The cutoff need not require exact comparison with logarithms. Compute

    n=ceil(log_2 B),       h=1+1/2+...+1/n,
    J(B)=ceil(h)+7+32 ceil(sqrt(h+3)).

Here n is obtained from the bit length of B-1. The harmonic sum is rational, and the ceiling of its square root is obtained by integer comparisons. There are O(log B) summands; even the naive common denominator n! has O(n log n) bits. These computations take polynomial bit work in log B.

The elementary bounds log(n+1)<=h<=1+log n imply h>=L and h=L+O(1). In particular J(B) is at least the threshold in (1), and

    J(B)=log log B+32 sqrt(log log B)+O(1).

Draw from the existing eligible sampler and retain its output exactly when omega(d)<=J(B), using its supplied factorization. By (1),

    P{retain | E} > 1-1/(1024 rho) > 0.948.

The retained law is uniform on E intersected with this test. Fresh repetitions, including all rejected records, have expected total cost equal to one trial's expected cost divided by its acceptance probability. This identity does not require a trial's runtime and acceptance to be independent. Thus the additional rejection has polynomial expected bit cost uniformly in the prescribed residue. The retained factor lists give the deterministic bound

    2^omega(d) <= 2^J(B) = (log B)^(log 2+o(1)).       (2)

The test depends on d, not on the trial's random alpha or on a source response. The auxiliary factorizations are not an extra input promised to the canonical-bit source.

## Consequence for the conditional receiver

Fix eta>0 and c>0. Suppose fresh source invocations at every odd modulus M have error at most

    e(M) <= c/(log M)^gamma,       gamma=1+log 2+eta,

averaged over uniform units, and uniform-unit average expected total work C(M)<=exp(O(Q_M)), with constants uniform in M and Q_M=(log M)^(1/4)(log log M)^(3/4). All unsuccessful internal attempts are included in C(M).

Use the filtered pad for each scheduled digit. Its CRT identity is unchanged. For fixed d, uniform alpha and fresh square blinding have law U_N x U_d^2, of density 2^(-omega(d)) in U_(dN). Restricting nonnegative error and work bounds to that law therefore costs at most 2^J(2N), by (2). The moduli still satisfy

    N^21 < M < 6*2^20*N^21.

There are k=ceil(log_2 N)<=3 log N calls. The sum of their marginal error probabilities is at most

    [3c/(21^gamma)] (log N)^(1-gamma) 2^J(2N)
      = exp(-eta log log N+O(sqrt(log log N))) = o(1).       (3)

For fixed stated constants, choose a fixed small-input cutoff so that (3) is at most 1/8 above it; below it completely factor by exact trial division. This finite cutoff changes constants, not the asymptotic exponent. No independence between digit errors is needed. Mixed local signs have probability at least 1/2 at an odd splitting node, so all correct digits and a nontrivial split occur together with probability at least 3/8.

Each call's expected work is at most 2^J(2N) times the uniform source-cost maximum in the displayed modulus range, plus polynomial padding work. This remains exp(O(Q_N)). The [existing reconstruction, verification, renewal and recursion arguments](random-padding-and-average-canonical-bit-errors.md) then give the same conditional all-input expected L_N[1/4,O(1)] conclusion, including all failed trials and recursive nodes. Fresh invocation laws remain required; square blinding alone does not justify amplifying a mean advantage across classes.

The sufficient error exponent can thus be chosen strictly between 1+log 2, approximately 1.693, and 2. It is not a new arithmetic acquisition procedure. No fixtures or target runs were used, and the canonical-bit source remains unresolved.
