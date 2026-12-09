# The modulo-four Eisenstein test for the folded factor bit

This tests the concrete proposal to acquire the missing modulo-sixteen
factor bit through fixed-conductor holomorphic Eisenstein coefficients
reduced in characteristic two. Modulo four, all coefficients in the
family specified below have a common collision that the desired bit
does not have. Raising the precision to eight permits an explicit
reconstruction, but introduces a quadratic norm decision that the
current classical sampler does not acquire. Neither calculation proves
a lower bound for other coefficient algorithms.

Let N=p*q have distinct odd prime factors and (2/N)=-1. Let xi be the
even character modulo sixteen with xi(3)=i and xi(-1)=1. Put z=xi(N),
so z is i or -i, and label the unique prime r with (2/r)=+1. The
unknown bit is epsilon=xi(r) in {+1,-1}. As in the existing acquisition
note, define

    A_xi(N)=sum_{d|N} xi(d)=(1+z)*(1+epsilon).

Thus A_xi(N) is either 0 or 2*(1+z).

## The necessary Gaussian precision

Write pi=1+i. The nonzero value 2*(1+z) has pi-adic valuation exactly
three. Reduction modulo pi, pi^2, or pi^3 loses the entire bit. Modulo
pi^4, whose ideal is (4), the values are distinct. Reducing A_xi itself
modulo two loses the bit; a theta identity that only supplies this
reduction is insufficient. Dividing the coefficient by pi^3 requires
higher-precision data and cannot be performed on that zero residue.
An independently evaluable identity for the divided coefficient would
be a different acquisition and is not excluded by this observation.

## A collision for the complete character-Eisenstein family modulo four

Consider the generalized divisor coefficients

    b_{k,alpha,beta}(n)=sum_{d|n} alpha(n/d)*beta(d)*d^(k-1),

where alpha and beta have conductors dividing sixteen, k>=1 is an
integer, and alpha(-1)*beta(-1)=(-1)^k. This is the usual parity
condition for holomorphic character Eisenstein series. The coefficient
formula and parity are given in
[Eum, Koo and Shin, *On some applications of Eisenstein series*, Proposition 3.2 and (11)](https://publi.math.unideb.hu/paper/1886/download/10_5486_PMD_2014_5813.pdf#page=9).
The calculation below concerns these explicitly normalized divisor
coefficients; it does not assume every parameter choice is a nonzero
holomorphic form in exceptional small weights.

For odd d, let psi(d)=(-1/d), the odd quadratic character modulo four.
Then d=psi(d) modulo four. Hence for odd n

    b_{k,alpha,beta}(n)
      = alpha(n)*A_eta(n) modulo 4,
    eta=beta*alpha^(-1)*psi^(k-1).

Here eta(-1)=-1 by the parity condition. The four possible eta are
psi*xi^j, j=0,1,2,3.

Now replace both factor residues p,q modulo sixteen by 7p,7q. Their
product residue is unchanged because 7^2=1 modulo sixteen. Also xi(7)=-1
and (2/7)=+1: this replacement preserves the mixed branch and the prime
label, while flipping epsilon. It exchanges the two possible target
coefficients modulo four.

For an odd character eta=psi*xi^j, eta(7)=(-1)^(j+1). If j is odd,
both local character values are unchanged. If j is even, eta is
quadratic and both values change sign. Writing a=eta(p), b=eta(q),

    (1-a)*(1-b) - (1+a)*(1+b) = -2*(a+b) = 0 modulo 4,

since a,b are +1 or -1. Thus every A_eta is unchanged modulo four,
and so is every b_{k,alpha,beta}. The public factor alpha(N) also
depends only on the unchanged product residue.

For example:

| Input | A_xi | A_psi | A_(psi*xi) | A_(psi*xi^2) | A_(psi*xi^3) |
|---|---|---|---|---|---|
| 51=17*3 | 2+2i | 0 | 2-2i | 4 | 2+2i |
| 35=7*5 | 0 | 0 | 2-2i | 0 | 2+2i |

Both inputs are three modulo sixteen. All four odd-character columns
are identical modulo four, but the target column differs.

Consequently no coefficientwise formula using only these generalized
Eisenstein coefficients modulo four and N modulo sixteen recovers the
target. In particular, a Gaussian-integral linear combination of this
family cannot be the proposed replacement. The statement does not rule
out higher precision, higher-conductor characters, cusp forms, products
of q-series (whose coefficient extraction introduces convolutions), or
arithmetic computation using the full integer N. Rational normalizations
with a factor of two in the denominator require additional precision
and are outside the modulo-four data statement.

## What the modulo-eight escape actually requires

Choose an odd quadratic character rho with rho(N)=+1: use (-2/d), of
conductor eight, when N=3 modulo eight, and (-1/d), of conductor four,
when N=5 modulo eight. Its two local signs agree; write s=rho(p)=rho(q).
Set

    C=A_rho(N)=(1+s)^2,             so C is 0 or 4,
    B=A_(rho*xi)(N)=(1+z)*(1+s*epsilon).

Then the exact identity is

    A_xi(N)=(1+z)+(C/2-1)*(B-(1+z)).

Knowing C modulo eight determines s. Knowing B modulo four then
determines the target modulo four. This is a genuine reconstruction
identity, but C is not fixed by the public residue of N. On this
Jacobi-positive branch C=4 precisely when -2, respectively -1, is a
square modulo N. By the sum-of-two-squares and x^2+2*y^2 criteria, it is
also exactly the corresponding integral norm-existence question for
these squarefree inputs. The two examples above already distinguish
the outcomes for -2.

There is an explicit elementary algorithm for C through those
binary forms: enumerate y up to sqrt(N) (or sqrt(N/2)) and test whether
N-y^2 (or N-2*y^2) is a square. A full scan has Theta(sqrt(N)) integer
square tests, each with polynomial bit cost. Cornacchia-style recovery
would require a supplied modular square root; none is acquired by the
congruence identity. Even treating B as free, this full-scan
implementation for C misses L_N[1/4,O(1)]. B remains a separate
coefficient query; no acquisition algorithm for it is supplied here.
No general lower bound on deciding the norm condition is asserted.

## Checks and remaining scope

The residue collision was exhaustively checked on all 32 ordered mixed
unit-residue pairs, all character pairs of conductor dividing sixteen,
and weights 1 through 8 satisfying parity: 8192 generalized coefficient
comparisons passed. The proof above covers all integer weights. The
two displayed semiprime examples were checked by direct divisor sums.

This eliminates the immediate low-precision Eisenstein substitution.
It does not turn the informative coefficient into a publicly evaluable
one, and no complete quarter-L factoring algorithm follows.
