# Preregistered exact controls: factored AP integers and fixed-cutoff positive readings

Frozen 2026-12-12 before running the checker. These are finite exhaustive law checks, not timing or prime-density experiments. The parent confirmed inclusive interval endpoints and exclusion of square moduli in the second experiment.

## 1. Uniform factored AP integers

For each (A,H,M) in

    (2048,2048,1), (4096,4096,3), (8192,8192,5),
    (16384,16384,7), (10000,1000,1), (65536,8192,3),
    (262144,16384,3), (5,1,7), (17,2,3), (25,3,4),
    (100,10,7), (120,120,8),

test every unit c modulo M (c=0 for M=1). Define Z=ceil(4M(A+H)/H). If A<=2Z², check the declared direct branch against literal AP enumeration, including empty classes. Otherwise enumerate every dyadic D<=H/M, every m in [D,2D), and every progression offset in the stated box. Use C_D=ceil(H/(MD))+1 and K0=ceil(4(H/M+1)). Reject nonunit m. Anchor r at the first residue c/m modulo M at or above ceil(A/m). Thin by D*C_D/K0, and test the canonical cofactor rule: largest prime above Z, else shortest nondecreasing prime-factor prefix with product at least Z. Include repeated primes and ties.

An independent direct enumeration factors each target x in [A,A+H], x=c mod M, and computes its canonical pair. Compare the entire accepted pair set, exact rational per-x masses, completeness of the factorization and total acceptance probability. Record the counts for prime, repeated-largest-prime, composite sorted-prefix and smooth cases. Reference factors may be precomputed for these small finite integers; they are validation data, not an input to a factor-free algorithm.

## 2. Fixed-cutoff positive-labelled moduli

Take t in 9,12,17,25,40,64,100,160,256. For each, take distinct positive h from {1,2,floor(t²/130),floor(t²/65)} satisfying h<=floor(t²/65), set W=t²-h, and take distinct B from {1,max(1,floor(h/2)),h}. For M in 1,2,3,4,5,7,9, test every unit c modulo M.

The target is the set of odd nonsquares w in the inclusive interval [W,W+B] with w=c mod M and C_w(t)>0. Here C_w(t) counts unordered positive factor pairs d<e with de=w and d+e<=2t. Reference C and witnesses are obtained by independent brute divisor enumeration.

Set M'=lcm(2,M), and let a' be the unique odd lift of c modulo M'. Enumerate d uniformly over [t-isqrt(h),t], rejecting gcd(d,M')>1. Set e0 to the first residue a'/d modulo M' at or above max(d+1,ceil(W/d)). Use L_e=ceil(4B/(M' isqrt(W)))+2 and enumerate e=e0+M'i, 0<=i<L_e. Apply the literal interval, sum, odd and nonsquare guards. Verify that every reference witness appears once and that no spurious witness survives. Weight each legal proposal by 1/C_w(t), verifying equal exact mass for every target w, as well as the conditionally uniform witness law. Record positive, multiwitness and empty targets.

All comparisons use integers or rational Fractions, with no simulations, floating point, arithmetic oracle, or new factor-search performance claim. Work and artifacts stay in this directory; no manuscript or Git changes.
