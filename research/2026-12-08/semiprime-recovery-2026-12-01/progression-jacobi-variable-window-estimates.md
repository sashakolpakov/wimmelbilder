# A uniform window estimate after a polynomial-size prime screen

This sharpens the broad-band calculation in [the Euler-kernel and moment note](progression-jacobi-kernels-and-moments.md), without changing that saved note. It concerns the expectation of the progression product, not a new acquisition or an algorithm for evaluating the unknown divisor amplitude. The all-input classical expected L_N[1/4,O(1)] factorization goal is not proved here.

Let N be odd and composite, L=ceil(log_2 N), m=2(L+3), and put

    Y=ceil(16mL^2), k=32(2+ceil(log_2 Y)), E=(2Y)^(k+1),
    rho_p=1-(1-1/p)^m,
    K=product_{odd primes p<=Y}(1-rho_p/p).

Screen the primes through Y by ordinary exact gcds, in polynomial bit work in L. The statement below assumes no such prime divides N. In particular every prime divisor is greater than Y>=16 and K is a computable universal rational, with K>=1/Y. Its numerator and denominator have O(mY log Y) bits. Fix rational constants 0<a<b<1, and allow any real window [X,X+H] contained in [aN,bN], with H>0. Define

    D=sqrt(X+H)-sqrt(X),
    U=sum_{d|rad(N), d>1}d^(-1/2), J=2^r-1,
    r=number of distinct prime divisors of N,
    eta_0=mL/Y+1/(K Y^3), A=K D U/2.

Here U, J and r are proof quantities and need not be known to the reader. Let R be the sum of mu_N(c)^m over odd nonsquare integers c in the window, with mu_N the full-period mean of Jacobi(1+Nz,c). Then

    |R/A-1| <= eta_0
        + 3 sqrt(b) (1+eta_0+2E/K) N^(3/4)/H.                 (1)

The bound includes prime powers and every short or empty supported ray. Thus, for delta>eta_0, a sufficient public window length for relative error at most delta is

    H >= 3 sqrt(b) (1+eta_0+2E/K) N^(3/4)/(delta-eta_0).

This is an error guarantee about the formula containing U; it does not compute U. The finite prefactor, parameters and sufficient threshold are affordable for a fixed tolerance, or a rational delta with its representation length charged. Real endpoints in the theorem do not assert finite-cost access to arbitrary real inputs; computational window requests use supplied rational endpoints and charge their bit lengths. In particular H/[(E/K)N^(3/4)] tending to infinity makes the error tend to zero.

## Counting all rays, including the empty ones

For each squarefree d>1 supported on N, let h_d count positive integers t with d t^2 in the closed window, before odd parity is imposed. Integer endpoint counting gives

    h_d=D/sqrt(d)+e_d, |e_d|<=1.

This remains true when the interval contains no integer t. The saved small-prime truncation and two Bonferroni parities give

    |R_d-K h_d/2| <= (mL/Y)K h_d/2+E+h_d/(2Y^3)
                   = eta_0 K h_d/2+E.

The truncation uses the fact that no prime through Y divides N; its floor error and parity bound do not require the ray to be long. Every odd nonsquare candidate is on exactly one supported ray if its full-period mean is nonzero. Summing all J rays, including d whose ray is empty, therefore gives

    |R-K D U/2| <= (K/2)eta_0 D U
                    + J[E+(K/2)(1+eta_0)].                 (2)

No multiplicative approximation to an individual short ray was used.

## A public bound for J/U

For r=1, N is a prime power of exponent at least two, so J/U=sqrt(p)<=N^(1/4). For r=2, AM-GM and the product of the distinct primes being at most N give U>=2N^(-1/4), hence J/U<=3N^(1/4)/2.

For r>=3 the same argument gives U>=rN^(-1/(2r)). Also N>=16^r. Since 1/(2r)-1/4 is negative,

    (J/U)/N^(1/4)
       <= (2^r/r) N^(1/(2r)-1/4)
       <= (2^r/r) 16^(1/2-r/4)=4/r<=4/3.

Consequently J/U<=3N^(1/4)/2 in every case. Since D=H/(sqrt(X+H)+sqrt(X))>=H/(2sqrt(bN)), division in (2) proves (1). The bound needs no supplied prime count and no exp(C Q_N) screening assumption.

## The leading prime amplitude and the original finite law

Put S_1=sum_{p|N}p^(-1/2). Then U=product_{p|N}(1+p^(-1/2))-1 and

    0<=U/S_1-1<=exp(S_1)S_1/2,
    S_1<=L/sqrt(Y)<=1/(4sqrt(m)).

The first inequality follows by bounding the terms of degree at least two by exp(S_1)-1-S_1. Thus replacing U by S_1 has relative error O(L/sqrt(Y))=O(L^(-1/2)). In any fixed broad band, H is a fixed positive multiple of N and (1) gives

    R=(K/2)D S_1 [1+O_{a,b}(L^(-1/2)+YE N^(-1/4))].       (3)

Here E=exp(O((log L)^2)), so the displayed error tends to zero. Only a polynomial-size prime screen was required. The unknown common amplitude S_1 remains.

For the original finite sampling law, B is the least power of two at least 16N, with m independent uniform z in [0,B). Let R_B be the expected complete product sum on the window and set t=m(L+1)/(64sqrt(N)). When t<=1/2, the preceding supported-ray finite-period estimate gives relative error at most 2t on its ideal contribution. At most H+1 unsupported integers remain, each with mean power at most 32^(-m). Therefore, if e denotes the right side of (1),

    |R_B/A-1| <= e+2t(1+e)
        +4sqrt(b)Y N^(3/4)(1+1/H)32^(-m).                 (4)

The last bound uses U>=S_1>=N^(-1/4), since a composite has a prime divisor at most sqrt(N). Even m ensures the unsupported powers are nonnegative, but the absolute bound is enough. This is the original finite law; the enlarged B>=16N^5 variance law is not being substituted.

For two windows to which these relative estimates apply with errors tending to zero, their mean ratio is (D_1/D_2)[1+O(e_1+e_2)], where e_1,e_2 bound the two relative errors. Ratios discard the unknown common amplitude to this accuracy, leaving a public smooth geometric function. Absolute evaluation still requires that amplitude, and the detailed location of supported candidates is in the error term.

## Why the numerical N^(3/4) window scale appears

For distinct balanced N=pq, all supported odd nonsquare candidates below bN are on the two rays p t^2 and q t^2. There are at most sqrt(bq)+sqrt(bp)=O(N^(1/4)) of them. Partitioning a fixed real band of length (b-a)N by those points leaves an open gap of length Omega(N^(3/4)). A closed subinterval of half that length contains no supported point, so R=0 although KDU/2 is strictly positive.

Thus a positive smooth main term cannot have uniformly vanishing relative error for all smaller windows on this family. This establishes the geometric N^(3/4) obstruction for this form of approximation, not the necessity of the E/K factor in (1), and not a lower bound on exact evaluation or any other search method. Numerical powers of N here are not L_N[1/4] costs. A finer source theorem must account for the discrete supported-ray positions, or supply a different observable with its own paid search procedure.

## The full-amplitude version without a screening assumption

For an arbitrary odd composite N, use instead

    K_{N,Y}=product_{odd primes p<=Y, p not dividing N}(1-rho_p/p).

This rational is still computable by a polynomial-size sieve and public gcds, and is at least 1/Y. The ray bound, (2), and the finite-law comparison remain valid with this prefactor. The small-prime factors of N are omitted because they never cause zeros on the progression. No unknown large prime is needed to compute the prefactor.

A uniform bound J/U<=4N^(1/4) suffices. To see it, the distinct odd primes below 16 are 3,5,7,11,13, whose product divided by 16^5 exceeds 1/81. All other distinct prime factors are at least 16, so N>=16^r/81. For r>=3 the preceding AM-GM bound gives

    (J/U)/N^(1/4)
        <=(4/r)81^(1/4-1/(2r))<=12/r<=4.

The prime-power and r=2 bounds are unchanged. Thus (1) holds for every odd composite, with K_{N,Y} replacing K and coefficient 8sqrt(b) replacing 3sqrt(b). The finite-law inequality (4) uses this new ideal error and remains valid. In a fixed band the relative error around K_{N,Y} D U/2 is O_{a,b}(L^(-1)+YE N^(-1/4)).

Without screening, U need not be asymptotic to S_1, so (3) is not asserted in this scope. The affordable prefactor and the still-unknown full Euler amplitude remain separate. The theorem is a mean identity with an explicit uniform error, not an algorithm for supplying the mean or searching its fine support.
