# Same-gap algebraic gcd tests on the actual prime-row law

This local discussion note proves a scoped bound for the exact uniform narrow-prime-progression source. It is not a lower bound for factoring or for arbitrary arithmetic processing of its outputs. The source is `narrow-prime-progressions-with-independently-signed-elliptic-roots.md` in the workspace. Fix the source's bound r on the number of native prime bases, T>=N, and its gap cap H. Let B_h be its set of legal centers at gap h, D_h=|B_h|, D=sum_h D_h, and J=#{h:D_h>0}<=H. The proved source estimate is D>=c_r T/log T at sufficiently large input sizes. Its first accepted row chooses h with probability D_h/D. Each subsequent independently generated row conditioned to repeat that gap has center uniform on B_h, with fresh independent protected signs and the stated second-circle record law.

Small primes at most H can be stripped in polynomial work in log T when H=ceil(log_2(2T))^72. The bounds below concern the remaining primes p>H, so h is a unit at each native prime. For the quarter-scale application take log T=O(log N), so this preprocessing is also polynomial in log N. One can instead account separately for direct gcd(h,N) exits, but no claim below relies on the singular h=0 geometry.

## 1. A sparse-residue lemma with the exact gap weights

Given the initial sampled h and an arbitrary history of earlier rows at that gap, choose a subset E of F_p containing at most C residues. The set may depend arbitrarily on that history. A fresh repeated-gap center lies in E with conditional probability at most

    min(1, C (1+T/p)/D_h).                                      (1)

Each residue has at most 1+T/p integer representatives in the center interval. This uses neither equidistribution nor a lower bound for each individual D_h. Averaging over the initial gap, even with arbitrary adaptive intervening history, gives

    Pr(fresh center in E) <= J C (1+T/p)/D
                            <= H C (1+T/p)/D.                 (2)

The factor D_h cancels exactly. A strategy that sometimes stops or declines to test can only decrease the unnormalized probability in (2). For at most M tested repeats, the union bound costs M. There is no requirement that tests at different times be independent.

A selected subpopulation must be paid explicitly. If a later event has unconditional probability rho>0, the conditional probability of any such hit is at most the unconditional bound divided by rho. Choosing the best of K initial gaps, or restarting the initial source K times, costs the corresponding K union factor. Rejection until a rare successful event costs its actual inverse probability. None of these operations preserves (2) as a conditional bound without that charge.

Since T>=N>=p and D>=c_r T/log T, (2) is O_r(C H log T/p). This is a bound over the source's size-biased random gap, not a bound for an adversarial gap.

## 2. Words in the two protected root signs

Write a fresh row as

    x^2=(b-h)/b=:A,       y^2=(b+h)/b=:B.

For p>H, the squareclasses A,B in F_p(b)^*/F_p(b)^{*2} are independent: the divisor at b=h is odd only for A, and that at b=-h only for B. Thus F_p(b)(x,y) is a field of degree four. After reducing a written rational word and clearing powers of b and unit scalar denominators, suppose its numerator is

    F=P_0(b)+P_1(b)x+P_2(b)y+P_3(b)xy,       deg P_i<=d.        (3)

The coefficients may be any already computed residues modulo N, chosen from the earlier history before this fresh row is drawn. If they are not all zero modulo p, F is nonzero in the degree-four field. Its field norm is nonzero. Explicitly put

    U=P_0^2+A P_1^2-B P_2^2-AB P_3^2,
    V=2P_0 P_1-2B P_2 P_3.

The norm is U^2-A V^2. Multiplying by b^4 gives a nonzero polynomial in b of degree at most C=4d+4. If the evaluated F vanishes at any native sign choices modulo p, this polynomial vanishes at the center. Therefore (1)--(2) apply with this explicit C, uniformly over the protected sign choices. A denominator-zero branch is handled by applying the same argument to its numerator after reduction.

There is a paid test for the exceptional identically-zero specialization. Compute the gcd of N and all the reduced coefficients in (3). A proper result is already a verified factor, obtained from earlier data. Result one ensures a nonzero numerator at every native prime. Result N means an identity modulo N, which gives gcd N at every row, rather than a new proper split. This is a factor-or-rare statement; it does not pretend that a coefficient gcd constructed by unrestricted earlier arithmetic is itself a rare event.

For example, at a common unit gap:

    x_1^2-x_2^2 = h(b_1-b_2)/(b_1 b_2),
    (x_1 y_1)^2-(x_2 y_2)^2
        = h^2(b_1-b_2)(b_1+b_2)/(b_1^2 b_2^2).                (4)

A local zero of x_1-x_2 requires b_1=b_2 modulo p. A local zero of x_1y_1-x_2y_2 or of (x_1+y_1)-(x_2+y_2) requires b_1=+/-b_2 modulo p. These examples have one or two bad center residues for each fixed first row. Equal physical centers are included, rather than silently removed.

## 3. Including the entire fresh elliptic record

The same argument covers a fixed-degree rational word using the disclosed coefficient and signed point. In the source these are generated from

    x^2=A, y^2=B, z^2=2-c^2 A,
    x'=cx,   P=(c^2x^2,c^2xyz).

Over F_p(b,c), these three radicands have independent squareclasses. The first two are independent as above. The last has a simple zero divisor in the c-variable even after adjoining x,y, and so is not a square there. The radical field has degree eight. A nonzero reduced numerator

    sum_{i,j,k in {0,1}} P_ijk(b,c) x^i y^j z^k,
    total degree P_ijk<=d,

has a nonzero norm polynomial after multiplying by b^12. Its total degree is at most C=8d+20: eight coefficient factors contribute at most 8d, and the reduced radicands contribute at most 20 after this denominator clearing. Its vanishing is necessary for the word to vanish at any sign branch.

For at most C center residues the norm polynomial can be identically zero as a polynomial in c. At every other center it has at most C roots in c. For a fixed legal b modulo p, the second-circle fiber after the axis and nonsingularity guards has at least p-9 points. Each c has at most two z values. Its distribution is uniform, and is independent of the four uniform x,y sign choices. Therefore

    Pr(F=0 mod p | h, earlier history)
       <= 3C/p + C(1+T/p)/D_h                    (p>=53).     (5)

The same gcd-of-reduced-coefficients test handles an identically-zero function at a native prime. Repeated prime powers cause no problem: a zero modulo p^e must first be zero modulo p, and the source has the stated uniform residue projection.

The degree condition applies to the COMPLETE algebraic expression, including how its coefficients are produced from the fresh record. An arbitrary canonical-integer operation, a call to a factoring algorithm, or a discrete-logarithm computation on the fresh record is not a bounded-degree word merely because its final answer is inserted into a linear polynomial.

## 4. Fixed multirow words and adaptive branches

For a word in a fixed number m of complete fresh rows sharing h, adjoining all their radicals over the independent variables (b_i,c_i) has degree 8^m. The same simple-divisor argument proves independence, and field norm gives a nonzero polynomial of bounded total degree C_m(d). At fixed m this degree and the explicit coefficient computation are polynomial in a paid degree bound throughout the circuit and its size, or in the size of a supplied expanded numerator. A small final degree after unpriced cancellation in an arbitrary symbolic circuit is not such a bound. A finite set of such numerator and denominator tests can all be charged by the sum of their norm degrees.

Here is an elementary zero-count formulation which avoids assumptions about prime equidistribution. For fixed h, a center residue has mass at most K_h=(1+T/p)/D_h, and conditional on a center the c-coordinate has maximal mass at most 3/p. Across independent same-gap rows these pairs are independent. A nonzero polynomial of total degree C in the (b_i,c_i) has zero probability at most C(K_h+3/p): order the variables b_i,c_i and use the leading nonzero coefficient inductively. Conditioning on earlier variables of a given pair still leaves the stated c-bound, and every future row retains its original law. Averaging h gives

    Pr(zero at p) <= C [J(1+T/p)/D + 3/p].                    (6)

The proof also explains the limit of the adaptive claim. An algebraic decision tree with a paid finite list of branch numerators, denominators and output numerators is covered by summing (6); choosing branches after earlier tests does not invalidate the union bound. A one-fresh-row test may have arbitrary coefficients from an earlier transcript, using the factor-or-rare alternative in Sections 2--3. An unrestricted strategy using previous rows to manufacture a coefficient factor, or unbounded-degree functions of the current row, is not excluded.

For a balanced semiprime N=pq, log T=O(log N), polynomial H, a fixed number of rows per word, and total paid norm degree and test count exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4), the nonidentity zero probability is at most

    N^(-1/2) exp(O(Q_N)).                                     (7)

Postselection of probability exp(-O(Q_N)) still leaves this negligible. This gives no lower bound for general relation finding. It shows that ordinary fresh same-gap algebraic coincidences of the specified cost do not supply a quarter-scale success guarantee. A structural coefficient factor is explicitly a positive exit, not dismissed by (7).

## 5. Reproducible exact finite census

The script `/tmp/same-gap-prime-row-degeneracies-20261212.py` exhausts all legal centers at the stated finite gap caps. It checks every ordered pair of centers at a common gap and all local sign-branch matching counts for the words x_1-x_2, x_1y_1-x_2y_2 and (x_1+y_1)-(x_2+y_2). The exact pair weight is 1/(D D_h). It records equal-center and distinct-center contributions separately. These caps exercise finite identities; they are not the asymptotic log^72 cap.

The two initially declared cases were N=101*103 and 211*223, T=N, H=96. The first has no eligible row and no conditional law. The second has D=4, J=2 and ten ordered pairs. Its center-difference factor rate is zero, its x and xy word rates are 1/4, and its x+y rate is 3/16. Every success in that case is from repeating the same center. The initial script and JSON remain saved separately.

A subsequently declared follow-up uses N=1009*1013, T=N, H=384. It has D=374, J=16 and 9954 ordered pairs. The exact probability of repeating the identical triple is 8/187. Proper-gcd rates are approximately 0.00724444894 for b_1-b_2, 0.02501259880 for x_1-x_2, 0.02858478422 for x_1y_1-x_2y_2, and 0.01966672366 for the x+y difference. Contributions from distinct centers only are respectively 0.00724444894, 0.00362222447, 0.00719440988 and 0.00362394291. Thus distinct-center hits really occur in this finite population, while the algebraic bound keeps their asymptotic invoice explicit. These observations do not estimate an asymptotic density.
