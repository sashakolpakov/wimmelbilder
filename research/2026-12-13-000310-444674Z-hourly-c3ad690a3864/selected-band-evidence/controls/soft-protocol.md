# Separately registered soft-log diagonal control

This supplement is registered after the exact rational-approximant band suite passed, and before executing the supplement. It does not alter that suite.

For E(x,y)=log(1+16 cos^2(2*pi*x)cos^2(2*pi*y))/2, put t=(16w-8)/9. Use the exact Taylor polynomial log(9)/2 + (1/2)sum_{j=1}^M (-1)^(j+1)t^j/j. Since |t|<=8/9, its uniform remainder is at most 9(8/9)^(M+1)/(2(M+1)). Replace log(9)/2 by a certified dyadic rational with error below 2^-(b+12). Fix b=12 and choose the first M making the rational remainder <=2^-(b+3). This gives a displayed rigorous total uniform bound and hence an error bound for sharp or triangular squared band energy.

Use the same 239-bit public semiprime as the main protocol. The operational computation only takes n: trial-gcd every integer through 4M, then compute the diagonal coefficients by the exact formula [t^j]_(2r,2r)=9^-j sum_{l=|r|}^j binom(j,l)(-8)^(j-l)binom(2l,l+r)^2. The band is h=2z, 0<=z<=M. After the small-prime clearance these are the only possible coefficients in that band. Report exact rational predicted sharp and triangular energies and certified uniform error bounds. No physical enumeration of the large modulus is performed.

Independently compare this diagonal formula with literal bivariate rational convolution at M=1,2,3,5. Check the uniform pointwise error using 256-bit Arb on the 17-by-19 rational torus grid, and on the seven known-factor native points k=1,2,3,17,31,floor(n/2),n-1. Those factor-based points are references only. The analytic remainder and no-alias argument, not the finite grid, certify the large native band prediction.

The operational band is short and public and has nonzero diagonal mass. Its success does not locate a factor-bearing deep node. Keep this limitation explicit. Freeze deterministic output after two matching runs.
