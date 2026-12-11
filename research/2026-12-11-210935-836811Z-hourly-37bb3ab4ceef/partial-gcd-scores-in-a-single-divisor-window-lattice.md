# Partial gcd scores in a single divisor-window lattice

Local research draft, December 11, 2026. Static proof only; no arithmetic experiments. The all-input classical L[1/4,O(1)] factoring source remains unproved.

Write Q=(log N)^(1/4)(log(2+log N))^(3/4), with natural logarithms, when referring to the target budget exp(O(Q)). All score and lattice logarithms below are binary unless stated otherwise.

This extends the archive's *Divisor heat sums from scored residue lists* and *Divisor windows for polynomial residue rows*. The former uses full residue hits and pairwise coprime positions; the latter uses full polynomial congruences of mixed degrees. Here a residue condition may hold only modulo an UNKNOWN divisor of its written modulus, and the written moduli may overlap. An LCM score prevents repeated prime support from being counted twice. Numerical multiplicities, finite dimension, rounding, and failed windows are charged below.

## 1. A partial-gcd receiver

Supply N>1, integers S_i>=2 and a_i for 1<=i<=r, nonnegative rational weights w_i, and a positive rational threshold T. Assume gcd(N,prod S_i)=1; a proper gcd with N is already a factor. If every weight is zero, return no candidate, since no divisor qualifies. Otherwise discard zero weights and divide the remaining weights and T by their maximum weight. Hence 0<w_i<=1 with at least one w_i=1. Put, using binary logarithms,

    ell_i=log_2 S_i,    C=sum_i w_i^2 ell_i,    G=T^2/C.

For an integer x define d_i(x)=gcd(x-a_i,S_i), and define its weighted LCM score by

    A_w(x)=sum_{prime l} max_i {w_i v_l(d_i(x))} log_2 l.       (1)

Only primes dividing the written moduli appear. Formula (1) is a mathematical definition, not a request to factor the S_i. With integer weights it is the logarithm of lcm_i d_i(x)^{w_i}; rational weights give the same homogeneous definition.

There is a deterministic routine which lists verified proper divisors of N including EVERY proper divisor x satisfying A_w(x)>=T, in

    (1+N^(1/4)/2^G) poly(written input length)                 (2)

bit work. It may also list divisors not meeting the score threshold. That causes no difficulty for factor recovery. The routine does not test the unknown score, does not factor any S_i, and has the same running-time cap when no qualifying divisor exists. Thus a supplied or proved total-score guarantee is enough; no individual d_i, local prime label, or successful pattern is an algorithm input.

When the S_i are pairwise coprime, (1) is simply

    A_w(x)=sum_i w_i log_2 gcd(x-a_i,S_i).                     (3)

For repeated or overlapping moduli it is essential to use the maximum in (1). Replacing it by the sum without a coprimality guarantee would be false.

## 2. Finite Hasse construction and exact output checks

Let L=bitlength(N), and choose an integer

    B=4+L+r+sum_i bitlength(S_i).

The coefficient heights and rational weight lengths are included in the input polynomial factor. Since A_w(x)<=sum_i ell_i<B, T>B certifies that there is no qualifying x, and the routine can return no candidate. Otherwise C>=1, T<=B, and

    kappa=T/C,    lambda_i=kappa w_i,    G=kappa^2 C

satisfy kappa<=B, lambda_i<=B, and G<=B^2.

Take D to be the least multiple of L at least 100B^2. For each i choose an integer v_i>=0 satisfying

    D lambda_i-2 <= v_i <= D lambda_i.                        (4)

One-sided interval arithmetic for the logarithms, followed by flooring, supplies (4) in polynomial bit work. C has the lower bound one, so no ill-conditioned division is hidden. Also compute a lower enclosure G_-<=G of width less than 1/4.

For each operand band 2^h<=x<2^(h+1), clipped to 1<=x<=N, set m=Dh/L. Cover the band by consecutive integer blocks of power-of-two width

    H=2^max(0,floor(h^2/L+G_-)-5).

Then H>=2^(h^2/L+G)/128. If H=1, directly test the singleton by division. Otherwise H obeys log_2 H<=h^2/L+G-5. On a block write x=x_0+u, 0<=u<H. In the D-dimensional space of integer polynomials Q of degree below D, impose the Hasse congruences

    Q^[k](-x_0 mod N)=0 mod N^(m-k),        0<=k<m,
    Q^[k](a_i-x_0 mod S_i)=0 mod S_i^(v_i-k),
                                             0<=k<min(v_i,D). (5)

Here Q^[k](z) is the coefficient of t^k in Q(z+t). If a range is empty it imposes no condition. These are linear congruences on the coefficient vector. Their full-rank intersection has index at most

    I=N^(m(m+1)/2) prod_i S_i^(v_i(v_i+1)/2).                 (6)

The bound follows from the codomain size of the joint residue map and does not require the moduli to be coprime. Hermite or Smith form with slack variables constructs a basis in polynomial bit work. There are at most (r+1)D conditions, each written modulus power has polynomial bit length, and v_i<=DB.

At an actual divisor x|N, the first Taylor expansion makes Q(u) divisible by x^m. For the i-th expansion, every term is divisible by d_i(x)^{v_i}: if k<v_i, the term has S_i^(v_i-k) and (x-a_i)^k; if k>=v_i the latter already suffices. Terms of degree at least D vanish. Thus Q(u) is divisible by

    x^m lcm_i d_i(x)^{v_i}.                                  (7)

The product with x^m is valid because gcd(N,prod S_i)=1. For (4), prime by prime choose an index achieving the maximum in (1). This gives

    log_2 lcm_i d_i(x)^{v_i}
       >= D kappa A_w(x)-2 log_2 lcm_i d_i(x)
       >= D G-2B                                             (8)

whenever A_w(x)>=T. This is where the LCM score handles overlapping support correctly.

Scale coefficient k by H^k and apply LLL. Its nonzero output satisfies

    |Q(u)| <= sqrt(D) 2^((D-1)/4) H^((D-1)/2) I^(1/D).

The local index contribution is at most

    sum_i ell_i v_i(v_i+1)/(2D)
       <= DG/2 + (kappa/2) sum_i w_i ell_i
       <= DG/2+B^2/2.

Combining this with (8), the H cutoff, x>=2^h and log_2 N<=L bounds the logarithm of the ratio of this absolute value to (7) by

    (log_2 D)/2+(D-1)/4-5(D-1)/2+L/2+B^2/2+2B < 0.           (9)

For the N-dependent part, the elementary identity is

    L m(m+1)/(2D)+(D-1)h^2/(2L)-mh
       =h/2-h^2/(2L)<=L/2.

The stated choice of D makes (9) strict. Therefore Q(u)=0 as an integer at every qualifying divisor in the block. Factor Q over the rationals, extract its integer roots, test the block and proper divisibility of N, and discard all other roots. No score comparison is necessary at a returned candidate. All degrees, coefficient heights, root extraction costs and block boundaries have polynomial written size.

The number of blocks in a band is O(1+2^(h-h^2/L-G)), and h-h^2/L<=L/4. Summing the O(L) bands proves (2), including all unsuccessful blocks. The routine may stop at its first verified proper divisor when only a split is requested.

## 3. Supplied overlap bounds and the additive quadratic score

Suppose now that the S_i are pairwise coprime. Supply integers 1<=D_i<=S_i, and suppose an unknown proper divisor p of N satisfies

    gcd(p-a_i,S_i)>=D_i for every i.                          (10)

One obtains the more transparent invoice

    (1+N^(1/4)/2^E) poly(input),
    E=sum_i (log_2 D_i)^2/log_2 S_i.                          (11)

No D_i is required to divide the unknown gcd; (10) is only a size bound. To avoid treating irrational weights as written inputs, use v_i within two below D log_2 D_i/log_2 S_i directly in the construction. Their index contribution is at most DE/2+B/2, and their guaranteed divisibility contribution is at least DE-2B. Use E in the block width and repeat (9). All required logarithms have ordinary polynomial precision. The bounds D_i and their simultaneous validity are supplied information; guessing the hidden optimal profile for arbitrarily many positions is not included in (11).

For one position, (11) gives N^(1/4)/exp((log D_1)^2/log S_1), up to the additive one and polynomial factors. This is the unknown-divisor improvement over a factor-sum search with length sqrt(N) and twice that logarithmic window. Both reach the quarter target under the same critical condition, but their explicitly charged noncritical runtimes differ.

## 4. Shifted products give actual partial-gcd profiles

Supply integers a_i,b_i and moduli S_i>=2 dividing |N-a_i b_i|, with N!=a_i b_i and gcd(N,S_i)=1. Then a_i,b_i are units modulo S_i. At a true divisor pair pq=N one has the exact identity

    gcd(p-a_i,S_i)=gcd(p-a_i,q-b_i,S_i).                     (12)

Indeed, modulo any divisor of gcd(p-a_i,S_i), p=a_i is a unit and pq=a_i b_i, so q=b_i. Thus these public shifted products genuinely supply the partial-gcd score to which the receiver applies. The theorem does not require the shifts to lie on a common line or the moduli to be factored.

For the scalar multiple pattern (a_i,b_i)=c_i(a,b), the common hidden linear form is T=bp+aq, and

    c_i T = N+ab c_i^2-(p-c_i a)(q-c_i b).

Hence a factor-sum version can also CRT the scalar congruences when the S_i are pairwise coprime. For (a,b)=(1,-1), the recovered linear form is q-p, while the common divisors divide p+q. These are different roles and signs. The Hasse receiver in Sections 1--3 does not need this collinearity and improves the noncritical invoice.

If the orientation of each pair (a_i,b_i) is unspecified, include both residue rows at the same S_i in (1). The maximum correctly charges only the supported local branch. For pairwise coprime S_i and bounds asserting that at least one of gcd(p-a_i,S_i), gcd(p-b_i,S_i) is >=D_i, the safe two-choice gain is E/2 rather than E, obtained by assigning equal weights to the two rows. This avoids enumerating 2^r orientation patterns; it does not give that ambiguity for free. If only one common global reversal is unknown, two oriented calls preserve the full E.

The public process can acquire, for example, smooth parts of finitely many N-a_i b_i and apply these tests. It has not been shown that every N supplies a target-sized collection with E>=(log_2 N)/4-O(Q), or an LCM score giving the analogous bound. The old full-Cartesian scored-list guarantee and its small-gain limitation do not become an arithmetic source merely by renaming full hits as partial gcds. The new result is a receiver for a genuinely broader, explicitly measured or proved profile.

## References and scope

The two archive sources were read in full before this derivation: `divisor-heat-sums-from-scored-residue-lists.md` and `divisor-windows-for-polynomial-residue-rows.md`. Their Hasse/LLL argument supplies the base method; (1), (7)--(8), and the partial-gcd profile (10)--(12) specify the extension. The original weighted CRT agreement framework is Guruswami--Sahai--Sudan, Section 3, https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf. This note makes no priority claim about the general lattice-decoding literature and no all-input factor-profile acquisition claim.
