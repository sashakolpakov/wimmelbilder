# Native Laurent-residue audit

Registered 12 December 2026 before the finite experiments.

The rational differential is

`Omega = T^(n-1)(T+a) / (S_n(T)(T^2-a)) dT`,
`S_n(T)=1+T+...+T^(n-1)`.

Primary grading uses explicit known prime fields. For p=3,5,7 take e=1,2,3; for p=11,13 take e=1,2. Use cofactors u in {1,5,7} at p=3, {1,3,7} at p=5, {1,3,5} at p=7,11, and {1,3} at p=13. Set n=p^e u. For each a in F_p other than 0 and 1, construct S_n(1+Z) from actual integer binomial coefficients reduced modulo p, find its first nonzero coefficient, and calculate the residue by formal inversion of the remaining unit denominator. Do not substitute the proposed closed residue into this computation. Compare only afterwards with `(1-chi_p(a)^e)/(u mod p)`. Include all a, hence square/nonsquare and a=-1 cases. Record the measured pole order and exact residue.

Secondary grading works over F_(p^2) for (p,e,u)=(5,1,3),(5,2,3),(7,1,3),(7,2,3),(11,1,3),(11,2,3),(11,1,5),(11,2,5), again all allowed a. These fields split all u-th roots of unity and T^2-a. Enumerate every actual finite denominator root, form literal translated polynomials in Z, and obtain each Laurent residue by the same coefficient/inversion rule. Verify the global residue theorem: finite residues sum to 1, since the residue at infinity is -1. Coalescence of a quadratic root with a root of unity is retained, not discarded. When a^n-1 is nonzero, separately compare the two quadratic-root residues with `(a-1)a^((n-1)/2)/(a^n-1)` and the remaining-root sum with its complement.

Characteristic-zero regularity at T=1 will be checked from the actual constant denominator n(1-a), with no reduction of n before forming that value. This is distinct from the native pole.

Additional no-factor-input control: for n in {15,35,45,63,75,77,99,125,175,343}, enumerate the public integer coefficients binom(n,k) modulo n and identify the first nonzero interior coefficient, recording its gcd. Known native factors may grade these outputs afterwards but must not guide the coefficient scan. The pure prime-power cases may have no nonzero interior coefficient, which is an allowed outcome.

All computations are exact. Python FLINT supplies polynomial arithmetic; reference fields/factors are disclosed. The suite does not implement native-residue extraction over an unfactored composite ring, and it does not price the literal expansions at the target scale. Run the final code twice and require byte-identical JSON.
