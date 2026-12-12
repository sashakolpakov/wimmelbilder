# Shifted quadratic units: exact finite controls

Run `python3 -B check.py --transcript replay.jsonl > replay.json` in this directory, then compare the two outputs with `trials.jsonl` and `results.json`. Only the standard library is required. Two complete runs agreed byte-for-byte. The protocol was saved before implementation or execution.

All local fields and their factors are supplied for forward grading. The local bank is alpha+i for i=0,...,h-1. The exact population uses every seed for nine primes 5 through 31 and h=3,4. Two-bank populations are computed by pairing exact one-bank subgroup-signature counts, not by assuming independent row shifts. Zero-containing banks are explicitly counted. A separate bare-modulus routine computes only the norm-product prefix bits; its native comparison uses supplied factors outside that routine.

There are 18 inert and 18 split populations, 1,316 independent determinant-minor checks of the split character-kernel criterion, 12,698 blocking-row checks, and 960 literal small-composite records. Each full-generation shell is exactly the four stated vectors. Nonfull signatures and their representative relation shells are retained. The r=5,h=4 split case is a genuine failure: its sole unit bank is diagonal, so two such banks never generate the full split group. At r=31,h=4, 526,782 of 531,441 all-unit split seed pairs generate fully, as do 910,060 of 915,849 inert seed pairs. These are finite counts, not asymptotic prevalence claims.

For each h, the 480 composite panels give 310 least-inert first thresholds, 13 earlier thresholds, 153 absent thresholds with no inert prime, and four incidental thresholds with no inert prime. Every record is retained. The test records per-row hit exponents, the norm-product prefix, a common-exponent norm event, and a common-exponent full-ring event separately. These are different definitions; agreement in a particular finite panel is not used to identify them.

The exact split word identity includes zeros. For h<r let M_S be the sum of the sign subword over x avoiding all h zeros. Then the number of ordered equal ternary words is

    2^(-h) sum_S M_S^2 + h,

and the off-diagonal count is this minus r. A mismatch with exactly one zero blocks every positive odd exponent, just as opposite nonzero signs do. The checker verifies both identities and uses the explicit upper bound |M_S| <= (|S|-1)ceil(sqrt(r)) + h-|S| for nonempty S. Consequently a uniform pair survives all blocking tests with probability at most 2^(-h)+O(h^2/r), with the diagonal included.

For the two-bank split generation argument, a fixed nonaxis order-ell character kernel has one-bank mass at most ell^(-h)+4h^2/r, and an axis kernel at most ell^(-h)+2h/sqrt(r), before conditioning on units. Squaring for independent banks, summing the ell-1 nonaxis and two axis kernels, and adding zero probability at most 4h/r gives O(4^(-h)+h^4/r+h^2*omega(r-1)/r). Inert one-bank generation has failure O(2^(-h)+h*omega(r^2-1)/r+h/r^2); all nonconstant character products retain at most h distinct roots, independently of ell. These arguments use the standard multiplicative Weil character estimate, as stated in [Conrad's quadratic-residue pattern notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/QuadraticResiduePatterns.pdf).

An inert first row can hit before r only if it is zero or its order is at most r-1. The checked upper numerator is 1+sum_{d|r^2-1,d<=r-1}phi(d), out of r^2 seeds. This is a different argument from two-bank group generation and is kept separate in both code and results.

The correlations establish isolation of the desired native prefix on a favorable random bank. They do not acquire its cutoff bit. A single written exponent is paid by binary powering; the existing explicit geometric-product method for a prefix through T still takes roughly sqrt(T) ring work, or n^(1/4) at a balanced native cutoff. No L[1/4] supplier is established here. This is discussion evidence only, with no separate manuscript.
