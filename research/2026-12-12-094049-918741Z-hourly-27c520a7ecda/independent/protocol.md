# Independent exact controls, declared before implementation

These are small explicit arithmetic-law fixtures, not factoring benchmarks.

For n=9,15,25,35, enumerate every unit parent U, every monic quadratic X^2+A X+B, and every external Haar unit b. Compute the two-reading likelihood directly by counting the local square/fill possibilities, as a product of relative weights 1 at zero, 2 on a matching nonzero square class, and 0 otherwise. For the test quadratic also count the saturated collision D^L=0 mod n. Use independence to combine these acquired one-quadratic tables for every h,t in {1,2,3,4}. Average each separately normalized posterior over b and compare to the displayed product formula. Record the contrasting forward-weighted average (ratio of the summed numerators and denominators); it must differ on at least one fixture. Check monotonicity in h and insensitivity to repeated powers as a consequence of the same prime-base formula.

Separately use exact rational product formulas on the declared prime-base lists (13,17), (13,17,19), (13), with repeated exponent variant 13^2*17. For t=1,2,4 and h=1,...,64 check monotonicity. Check the lower threshold implication using the equivalent exact rational comparison u_P^(h+10)<=P^t(P-2). Check a conservative integral upper slack g=8*ceil(log2(20L)): whenever u_P^(h-g)>=P^t(P-2), require M>0.95. For h=1,...,16 and s=0,...,4 compare exact nearby ratios and telescoping, without claiming to implement the divisor-window lattice.

Use fractions and integer arithmetic only. Freeze JSON, replay, and compare byte for byte. The root's separate sweep covers large binary parameters and numerical localization; this protocol checks the original law and averaging convention independently.

Declared coverage extension after the first execution: the conservative upper slack was at least 64, so the original h<=64 sweep triggered no upper-threshold implications. Extend the same fixed rational sweep through h=160, with no other fixture or condition changes, to exercise that implication. Preserve the original 64-point result separately. This is an added finite coverage check, not an original preregistration claim.
