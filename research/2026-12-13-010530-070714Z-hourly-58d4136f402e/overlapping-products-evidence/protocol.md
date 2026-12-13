# Registered overlapping projected-product controls

Registered before code execution, 2026-12-13 research label. This suite concerns distinct odd semiprimes only. It tests a genuine common-site squared product, not two independent output samples. No factor is passed to the operational sampler.

1. Implement public arithmetic intervals by start, unit stride and binary length. Check their intersection count using two Euclidean floor sums against literal physical enumeration on moduli 15,35,77,143, with deterministic starts/strides and unequal lengths. Compute W=E[(1_I-alpha)^2(1_J-beta)^2] from the four public membership counts.

2. Grade direct prime-row averages against the integer formula n*Pi(1_I)=n*1_I-p*row_count_p-q*row_count_q+H. Use twelve fixed profiles: four on n=35, four on n=77, two on n=67*71 and two on n=257*263. Include unequal lengths, independent strides, a one-site overlap, half-density pieces, identical pieces and disjoint singleton controls. Reference prime factors appear only in this grader and after an operational trial search has actually found a divisor.

3. At every dyadic R below the smaller reference prime, check the pointwise product error, rational normalization upper U_R=W(1+k0*2/R)^2 with k0=ceil(3sqrt(max(VI,VJ)/W)), every lower mass, its monotonicity and the exact residual decomposition. Check rho_R<=min(1,28/(cR)), c=W/max(VI,VJ), at every such radius. Compute all comparisons with integers/Fractions; no floating point is used for acceptance.

4. Run the input-only retained-ticket sampler with a fixed random seed. It first trial-divides through the first dyadic R>=4k0 to guarantee a positive true state when no factor appears, then retains one public ST-squared proposal and one exact binary ticket across increasing R. A found factor triggers the residual distribution, or the direct distribution if found in the initial search. Use 128 draws on each of the four larger fixtures and 16 on each small fixture. Report every clear/direct/residual count, longest rejection loops and largest trial bound. Test all returned sites/signs against the separate known-factor grade.

5. The executable's known-factor terminal deliberately enumerates the finite circle. Its purpose is an exact finite forward-law and control-flow test; it is not the fixed-dimensional prefix-count implementation used by the asymptotic proof. The unconditioned public proposal and trial-search branches use no hidden inputs. No empirical factor recovery rate is asserted for the broadened law.

6. Verify the sharp structural distinction: equal-length consecutive translates with H>=2 and H<=n/2 have W/V>=1/16; disjoint singleton translates have W/V=(2n-3)/(n^2(n-1)). Record, rather than erase, draws that reach a factor or an exact zero-state flag. Freeze deterministic results after two matching runs.

Public-clear evidence upon completion. No Git actions and no modification of the already released interval, box or layer-cake controls.
