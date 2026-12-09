# Sampling two physical lags at one hidden low

Let n>1 be odd, L=ceil(log_2(2n)), and let m>=1 be written in binary. Put F(z)=sum_{s^2=1 mod n^2} exp(2 pi i s z/n^2). Give (u,J_1,J_2,J_3,J_4), with u a unit modulo n and every J_i modulo n, one global normalization of the weights product_i |F(u+nJ_i)|^{2m}. The two returned observables are

    Delta_1=2u(J_1-J_2) mod n,
    Delta_2=2u(J_3-J_4) mod n.                                      (1)

These are the actual differences of two pairs of square high digits at their common square low. Equivalently take four frequencies on the split-conic line f_1-f_2=1 modulo n^2, require all four sums f_1+f_2 to agree modulo n, use one global product-intensity normalization, and return the two high-digit differences. The line amplitude is nF(z) at a unit square z^2 and vanishes elsewhere. Every physical quadruple has the same 2^{omega(n)} aligned root multiplicity, so this description gives (1) without choosing or reporting a modular root. [The primitive-line amplitude and aligned-root map](factoring-from-a-lag-on-two-split-conic-fourier-lines.md)

**Theorem.** The pair (1) has an exact sampler in expected

    (1+min{sqrt(m),n^{1/4}}) poly(L,log(2m))                         (2)

bit work. The same bound holds for the different experiment that first draws a uniform hidden unit u and then independently normalizes the four digits at that low. The output contains neither u nor the absolute digits. A supplied roughness promise that every prime divisor is at least Y>=16m+1 gives the sharper expected bound

    (1+m/sqrt(Y)) poly(L,log(2m),log(2Y)).                         (3)

This is an acquired joint law, including correlations between two unit outputs. It is not a factor-recovery result at the L[1/4,O(1)] target. The numerical sqrt(m) and n^{1/4} charges in (2) are not binary-length charges.

## The exact local joint density

Write D=p^e || n and P=n/D. At this component put r=[2P^{-2}u]_{signed,D} and define signed k_i by 2P^{-2}(u+nJ_i)=r+Dk_i modulo D^2. The local digit weight is

    w_r(k)=cos^{2m}(pi(k+r/D)/D).

The local physical lags are u_D P(k_1-k_2) and u_D P(k_3-k_4) modulo D, with u_D=2^{-1}P^2 r modulo D. Components are independent under either complete experiment; the global experiment weights each local r by its row normalizer to the fourth power. [Local coordinates and the one-lag Fourier computation](warm-sampling-of-physical-lags-at-a-common-square-low.md)

Suppose p>2m. Put h_a=binom(2m,m+a)/binom(2m,m) for |a|<=m, zero otherwise. Summing the Fourier expansion of w_r over k removes every nonzero label, so the row normalizer is constant and r is uniform on the units. Each difference k_{2j-1}-k_{2j} has Fourier coefficients h_a^2, independent of r. The two differences are independent at this fixed r. Multiplication by the same independent uniform unit u_D P therefore gives the following relative density with respect to uniform measure on (Z/D)^2:

    G_D(x,y)=1+sum_{(a,b)!=(0,0)} h_a^2 h_b^2 R_D(ax+by),          (4)

where both indices lie in [-m,m] and

    R_D(t)=[p 1_{D|t}-1_{D/p|t}]/(p-1).

Indeed R_D is the average of exp(2 pi i c t/D) over units c. In particular the two-lag law is generally not the product of its one-lag marginals. This calculation applies equally to the global and uniform-low experiments precisely because these large-prime row normalizers are constant.

Set

    C_m=sum_a h_a^2=binom(4m,2m)/binom(2m,m)^2,
    A_m=C_m^2-1.                                                  (5)

The product formula for h_a gives h_a<=exp(-a^2/(2m)), and comparison with a Gaussian integral gives C_m-1<=sqrt(pi m). Hence A_m<=9m for m>=1. Also h_1=m/(m+1)>=1/2 gives C_m>=3/2.

## A positive update at a whole prime power

Assume p>=16m+1. Draw a nonzero pair (a,b) with probabilities h_a^2 h_b^2/A_m. At least one coefficient is a unit modulo p. From a uniform pair (x,y) modulo D make the invertible linear change l=ax+by, v=y if a is a unit, or v=x otherwise. Thus l and v are independent uniform residues. Only when p^{e-1}|l and l!=0 modulo D, replace l by zero with probability A_m/(p-1). Keep v, and invert the same linear change.

For this fixed label the new l-density relative to uniform is 1+A_m R_D(l): the eligible p-1 residues lose a proportion A_m/(p-1), the zero residue gains A_m units of relative mass, and every other residue is unchanged. The coin is at most one by the bound above. Averaging over the labels proves (4) exactly. In particular for e>1 the update acts at valuation e-1, not on every vector satisfying one congruence modulo p. It preserves the complementary coordinate and all lower digits of l.

## Drawing the labels without a numerical m inventory

The law h_a^2/C_m is the centered hypergeometric distribution

    Pr(a=j)=binom(2m,m+j)^2/binom(4m,2m).

Draw two independent such variables and reject (0,0). The rejection succeeds with probability 1-C_m^{-2}>=5/9 and gives the required label law.

Here is a direct binary-parameter implementation. For m>=16, all |a|<=sqrt(m)/4 have h_a bounded below by an absolute positive constant, using the product of (m-i+1)/(m+i). Thus C_m is bounded below by a constant times sqrt(m); the finitely many smaller m are direct. An envelope equal to one on |a|<2ceil(sqrt(m)), and equal to 2^{-2j} on 2^j ceil(sqrt(m))<=|a|<2^{j+1}ceil(sqrt(m)), j>=1, dominates h_a^2 by the Gaussian bound. Truncate at |a|<=m. Its mass is O(sqrt(m)), so bin selection and a uniform integer in the chosen bin give rejection with constant success. There are O(log(2m)) bins.

Compute log h_a from 2 log(m!)-log((m+a)!)-log((m-a)!). The factorial logarithms at binary arguments have certified absolute approximations in polynomial work in the requested precision and log(2m), using the Stirling expansion and its first-omitted-term bound, with small arguments computed directly. Guard the subtraction before exponentiation; very small weights use an absolute exponential cutoff. The same method evaluates C_m and A_m from (5). Independent lazy uniform comparisons make all coins exact with polynomial expected bit work. No list of m binomial coefficients is generated. [Explicit factorial-log and lazy-coin guards](warm-sampling-of-physical-lags-at-a-common-square-low.md)

## Finding just the prime bands needed by the update

Start from two independent public uniform residues modulo n. First find all prime bases at most min(16m,floor(sqrt(n))), removing their whole powers. If the square-root cutoff is reached the remaining cofactor is prime or one, so the complete factorization is available. Otherwise the remaining bases exceed 16m. The factorial-block method finds all bases through X in O(sqrt(X) poly(L)) work; repeated blocks and full-power removal require only polynomially many restarts. [The small-prime search algorithm](sampling-product-congruences-by-prime-size.md)

Partition the remaining possible bases into doubling bands [X,2X), starting at X=16m+1. Assign L independent uniform tapes to each band, conceptually ordered by its actual prime bases with unused positions ignored. Open the band if its smallest tape is at most min(1,9m/(X-1)). On an open band identify its prime bases by the same factorial-block search, capped at sqrt(n), and retain just the bases in the band. At each such base use its original tape for the coin A_m/(p-1). If that coin succeeds, draw its independent label, test the eligible valuation of l, and perform the local update when eligible. If the coin fails no label is needed. On a closed band no update could occur on these tapes. Known small components are overwritten using the exact sampler below, and CRT joins all local changes to the two public residues.

The tape gate may depend on a comparison used by the later local update; retaining the same tape is essential. Pointwise, the algorithm agrees almost surely with assigning independent labels and coins to all prime components in advance. In particular it does not replace a conditional coin by a fresh unconditioned one after a band opens. Unused independent label randomness can be drawn only when needed.

A band search costs O(sqrt(X) poly(L)) and opens with probability at most O(Lm/X). Summing the geometric series from X>=16m gives expected O(sqrt(m) poly(L)) search work. Initial small-prime search has the same bound. If 16m>=sqrt(n), the complete search instead costs n^{1/4} poly(L); running that complete search directly also caps every parameter range by this amount. Tapes, band endpoints, capped cutoffs, CRT and comparisons use polynomially many bits. Comparison refinement is dominated by performing each needed coin on its original unrestricted tape with the true factors supplied, so no conditional-tape density is silently assumed bounded.

Under the roughness promise in (3), omit the initial search and start the bands at Y. The same sum is O(Lm/sqrt(Y) poly(L)). If Y exceeds n the promise has no nontrivial input; otherwise only O(L) bands occur. This proves (3).

## Exact sampling at the supplied small components

It remains to sample a component D=p^e whose base was found explicitly, even when m is numerically large. At a uniform low choose r uniformly among the signed p-units, then draw four independent normal digits with weights w_r. The shifted-cosine binary-power sampler gives each such draw in polynomial expected work. [Known-factor digit sampler](equality-powers-of-centered-digits-and-physical-differences.md#exact-full-draws-with-binary-exponent-and-known-factors)

For the global experiment first propose r with weights w_r(0)^4. Let E(k) be the common shifted-cosine envelope, independent of r, dominating w_r(k)/w_r(0), with mass comparable to max(1,D/sqrt(m)); the true relative mass has a matching uniform lower bound. Draw four independent k from E divided by its mass. Accept all four relative-weight/envelope coins in this attempt. If any fails, redraw r as well. The accepted row and its four digits have weight exactly product_i w_r(k_i), and acceptance is bounded below by an absolute constant. Resampling digits alone on a rejected global row would give the wrong normalization.

The preliminary row has weights cos^{8m}(pi r/D^2). Dividing by its value at r=1, the same Gaussian-envelope proof as for two replicas applies with m replaced by 2m: its width is max(1,ceil(D^2/sqrt(2m))), truncated at D, and rejection of p-multiples leaves a constant fraction. Its expected bit work is polynomial in L and log(2m). All four local digits then yield the two physical lag components via u_D P(k_1-k_2) and u_D P(k_3-k_4). Independence of the prime components establishes the claimed complete joint law and finishes (2).

The source draws one pair of lags sharing the hidden low. Reusing the public proposal of the one-lag implementation across calls is a different coupling: in its promotion-only range, every all-unit output equals that proposal. Here (4) retains actual same-low correlations even when both outputs are units. No claim is made that these correlations have factor bias at an affordable power, that a conditioning on a rare linear relation is supplied, or that the numerical work in (2) reaches the all-input target. The construction was developed in paired discussion from the one-lag prime-band method.

There is an explicit scope check in the large-prime regime. For each chosen label, the update changes the uniform pair with probability [(p-1)/D][A_m/(p-1)]=A_m/D. Consequently the total variation distance of the full pair from a public uniform pair is at most A_m sum_{D||n}1/D when every p>=16m+1. For balanced distinct primes this is O(m/sqrt(n)). T adaptive calls, each with a fresh hidden low and a uniform cap m<=m_max in this regime, couple to public uniform pairs with total failure probability O(T m_max/sqrt(n)). Thus subpower m_max and T leave a vanishing source-specific discrepancy on balanced inputs. This concerns the returned samples and does not assert a lower bound for arbitrary computation on n.
