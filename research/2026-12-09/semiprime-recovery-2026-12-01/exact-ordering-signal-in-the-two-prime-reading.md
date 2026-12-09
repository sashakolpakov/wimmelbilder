# The ordering signal in the exact two-prime reading

The target remains classical expected `L_N[1/4,O(1)]` factoring. This
calculation does not reach it. The exact coarse sampler contains a
nonzero ordering signal, although its leading reference law does not.
Ordinary statistical estimation of this signal has a numerical-in-N
cost on balanced inputs.

Let N=pq, with distinct primes 5<=p<q and (2/N)=-1. Test a factor 3
first. Use the equally weighted **prime-row proposal** from
`two-prime-angular-readings-modulo-four.md`, before mixing in nondivisor
rows. That proposal itself has the exact expected polynomial-time
sampler proved there. This is not silently discarding the background
of the full bank.

## Exact four-bin probabilities

For a prime row r>=5 and a in {0,1,2,3}, let c be the odd representative
of r^(-1)(2a+1) modulo 8. Its exact probability of k=a modulo 4 is

    D_r(a) = 1/[4(r-1)]
           + (r-2)/(r-1) * cos²(pi/(2r))
                          / [16 sin²(pi(c-1/r)/8)].                 (1)

Put d=(N-1)/2. The probability of an integer k on this row is
c_r(k-d)² sinc²(k/r)/[r(r-1)], where c_r is the Ramanujan sum and
sinc(x)=sin(pi x)/(pi x). For prime r,

    c_r(k-d)² = 1+r(r-2) 1_{k=d mod r}.

The sum of sinc²(k/r) on k=a modulo 4 is r/4 for r>4: the Fourier
transform of sinc²(x/r) is r times the triangular function supported
on [-1/r,1/r], so periodization at spacing 4 leaves only frequency
zero. The other sum has k=(rj-1)/2 with j=c modulo 8. The identity
sum_{t in Z}(t+x)^(-2)=pi²/sin²(pi x) gives (1)'s second term.

Define

    kappa(r) = (r-2)/(r-1)
               * [3 cos(pi/(4r))-cos(3pi/(4r))]/(2 sqrt(2)).        (2)

The character (2/(2k+1)) takes values +1,-1,-1,+1 on the four bins.
Summing (1) therefore yields exactly

    E_r (2/(2k+1)) = (2/r) kappa(r).                               (3)

To check the trigonometric simplification, put t=1/r and sum the
four cosecant terms with signs (2/c), including their factor
cos²(pi t/2). Their sum is

    L(t) = [3 cos(pi t/4)-cos(3pi t/4)]/(2 sqrt(2)).

Multiplication by r permutes the odd residue classes and multiplies
this character by (2/r). The constant term in (1) cancels.

## Sign and size

The function kappa(r) is strictly increasing on r>=5. More precisely,
put a0=pi/4, A(t)=(1-2t)/(1-t), and K(t)=A(t)L(t). For
0<=t<=1/5,

    1/sqrt(2) <= L(t) <= 1,
    0 <= L'(t) = 3 a0 cos(2 a0 t) sin(a0 t)/sqrt(2)
                <= 3 a0² t/sqrt(2).

The bound L<=1 also follows because L is the expectation of a sign
under the normalized shifted odd-alias law. Consequently

    1/3 < -K'(t) = L(t)/(1-t)² - A(t)L'(t) < 2.                   (4)

For the lower estimate use (1-3pi²/80)/sqrt(2)>1/3; the upper
estimate is at most 25/16. Since kappa(r)=K(1/r), this proves the
claimed monotonicity.

Write chi=(2/p), so (2/q)=-chi. For the equal prime mixture put
Z=(2/(2k+1)) and mu=E Z. Equations (3)--(4) imply

    mu = chi [kappa(p)-kappa(q)]/2,
    sign(mu) = -chi,
    (q-p)/(6N) < |mu| < (q-p)/N.                                (5)

Thus exact knowledge of this expectation identifies which class
contains the smaller prime. The assertion that the sampler supplies
no ordering should be read computationally: no target-cost method of
recovering it has been established. The exact distribution is not
independent of the ordering.

## Statistical extraction cost

Given b<=|mu|, Hoeffding's inequality gives the correct sign with
error at most delta using O(b^(-2) log(2/delta)) independent draws.
A sequential confidence procedure removes the need for a supplied
b with additional logarithmic cost. This is bounded-error inference,
not an exact finite-sample certificate.

The ordinary Bernoulli sign-estimation scale from (5) is

    N²/(q-p)²,

up to confidence and adaptation factors. For 3p/2<=q<=2p this is
Theta(N), before the polynomial overhead of each draw. It is not
L_N[1/4,O(1)]. Distinguishing the abstract Bernoulli laws with means
+b and -b requires Omega(b^(-2)) samples at fixed bounded error,
by their O(b²) one-draw KL divergence. This concerns that observation
experiment, not all arithmetic using N or even the full four-bin output.

The full bank's nondivisor contribution may overwhelm the small mean.
This note uses the already acquired exact prime proposal directly;
constant-accuracy background subtraction would not suffice.

The acquisition question is whether the expectation can be evaluated
or exploited more cheaply than through repeated bounded observations.
Neither (1) nor (2) does this: both use unknown prime arguments.
No factor bit at the target cost is claimed.

## Verification

An independent mathematical review checked the executable prime-only
proposal, the four-bin identity, monotonicity, constants, and statistical
scope. Finite floating-point diagnostics checked normalization and (3)
on all 166 primes from 5 through 997 (maximum residual below 9e-16),
and (5) on all 6,880 mixed-character pairs among them. Independently,
the original integer-frequency Ramanujan/sinc law was summed on
|k|<=100,000 at r=5,7,11,17,31. Every four-bin discrepancy was below
the analytic omitted-mass bound 2r(r-1)/(pi²*100,000). These numerical
checks are sanity checks; the preceding identities and inequalities
are the all-input argument.
