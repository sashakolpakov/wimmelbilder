# The horizontal-ordinate section on the two elliptic quotients

On the 160 fresh balanced inputs, preserving the original two genus-two quotient points and comparing the squared ordinates split **53**, up from **43** for the original abscissa comparison. The quadratic residual supplied all ten additions. Crossing the starting points split 56, and using two starting points on the *same* second elliptic curve split 80 at the same depth. The three hard-size cohorts each gave zero for every registered section. This section therefore misses the 12/28 hard qualification threshold.

| Panel | Coupled diagonal | Coupled quadratic | Coupled horizontal | Crossed horizontal | Same-curve horizontal |
|---|---:|---:|---:|---:|---:|
| 23 bits/prime, 32 inputs | 26 | 24 | 31 | 30 | 32 |
| 25 bits/prime, 32 inputs | 9 | 3 | 11 | 18 | 26 |
| 26 bits/prime, 32 inputs | 8 | 5 | 9 | 7 | 15 |
| 28 bits/prime, 32 inputs | 0 | 2 | 2 | 1 | 7 |
| 32 bits/prime, 32 inputs | 0 | 0 | 0 | 0 | 0 |
| 28 corrected RSA | 0 | 0 | 0 | 0 | 0 |
| 28 historical RSA | 0 | 0 | 0 | 0 | 0 |
| 28 size-matched high-bit controls | 0 | 0 | 0 | 0 | 0 |

On the 160 the coupled horizontal section had 14 successes missed by the crossed horizontal and lost 17 in the opposite direction. Compared with the same-curve horizontal comparator these paired counts were 9 and 36. The crossed and same-curve quadratic factors split 39 and 62 inputs respectively. Supplementary 28-bit example: at (i,j)=(1400,88) the quadratic factor returned **60,764,464,799,826,523 = 254,619,767 × 238,647,869**. The coupled diagonal had no proper hit anywhere on that input's retained grid. Both the coupled and crossed horizontal scans took about 5.16 CPU seconds over the 160 inputs, and the same-curve horizontal took 5.20 CPU seconds. Each of these costs includes both source trajectories for that comparison.

## Arithmetic and the new branch

Take a good odd prime r, c nonzero, with separable f(u)=u³+a u²+b u+c. The genus-two point (x,y) on y²=f(x²) gives P=(x²,y) on E and Q=(c/x²,cy/x³) on E' with cubic F(T)=T³+bT²+acT+c². At two separate multipliers let (U_i,Y_i)=[i]P and (T_j,W_j)=[j]Q. On the unit-abscissa chart set V_i=c/U_i. Then F(V_i)=c²Y_i²/U_i³. The newly tested equation is F(V_i)=F(T_j). Its integer polynomial splits into V_i−T_j and

    V_i² + V_i T_j + T_j² + b(V_i+T_j) + ac.

The first factor recovers the original theta incidence. On a non-tangent zero of the second factor alone, V_i and T_j are different abscissas on the same horizontal line of E'. If Y_i,W_j are nonzero, even this alternative gives a new actual genus-two point: putting x*=cY_i/(U_iW_j) gives x*²=U_i. The second projection of (x*,Y_i) has abscissa V_i and ordinate W_j. For the second projection itself to equal [j]Q also requires V_i=T_j. At a whole-modulus horizontal equality, gcds of the two factors suffice to discover any mixed CRT branch orientation.

There is a public certificate at a single left index. When Y_i and U_i are units, Jacobi(F(V_i),N)=Jacobi(U_i,N). A negative Jacobi value for a squarefree two-prime N there means precisely one native side can meet any square W_j². Every actual horizontal equality at either prime on this index is then a proper split. The test does not exhibit a matching right-hand multiple.

## Forced sites and finite-incidence bound

The original equation over the algebraic closure is an equality between L_i(u) and ρL'_j(ρ(u)), where ρ(s)=c/s and L_i,L'_j denote the abscissa maps of elliptic multiplication. Their total degrees are i²,j², counting inseparability. For distinct absolute multipliers the maps differ. At equal |i|=|j|>1 with separable degree >1 in both quotients, all four Weierstrass values are recognized from the maps themselves. Namely a separable local ramification of an iterate occurs at a non-2-torsion preimage of a 2-torsion point, and every one of the four becomes such an image as the separable degree of the iterate grows. A purely inseparable factor pulls back every local ramification index by the same power of the characteristic, which can be divided away. The first branch set is {roots of f,∞}, while the transported second branch set is {roots of f,0}. Differing separable degrees also prevent identity. For r>3, the extra purely inseparable equalities are |i|=|j|=r^k when both native elliptic curves are supersingular over the prime field: their trace vanishes, [r]=−Frob², and both abscissa maps are u↦u^(r^(2k)). The written comparison assumes r does not divide 6. For the rational-map identity analysis r=3 with trace ±3 would require tracking the remaining automorphism.

When the maps are distinct there are at most i²+j² geometric source abscissas for the original section. The quadratic residual has bidegree (2,2) in V_i,T_j and is *always* a nonidentity at nonzero multipliers for good odd characteristics. If |i|≠|j|, the putative equality of their F-images would have unequal degrees. At equal odd multipliers evaluate at a root of f: both coordinates equal the same simple root of F so the residual is the nonzero derivative F' there. At equal even multipliers the two coordinates at that same input are 0 and ∞, with unequal F-images. The quadratic residual thus adds at most 2(i²+j²) geometric source abscissas. For a uniformly drawn point on the fixed smooth projective C(F_r), the probability for either section is at most its abscissa bound times 4/#C(F_r), capped at one. Each abscissa lifts to at most four genus-two points. Conditioning on a restricted regular set replaces the denominator by the cardinality of that set. The two-point modulus-seeded generator used in this benchmark does not draw uniformly conditional on a given curve, and these counting bounds alone do not predict its finite percentages.

Three genuine Weierstrass folds occur in the original section for all odd i,j, and for finite-order regular starts both quotients return to their known origin folds when the multipliers are ±1 modulo the respective point orders. The program excludes the guaranteed (1,1) and monitors the zero and pole guards. No such guard split the 244 benchmark inputs.

## Verification protocol

Each of the 160 fresh controls used all 2 through 2049 on each of two marked trajectories (4,194,304 pairs). Each high input used 2 through 513 (262,144 pairs). The solver multiplies the monic polynomial with roots at the distinct left values F(V_i) and evaluates at the right values. A unit proves an entire column has no native horizontal match. Each nonunit column is checked directly at every left index, preserving all multiplicities, tangencies and full-modulus matches. This gives separate proper and global counts for each of the three polynomials. In the same-curve control a second quotient point provides the left abscissas without taking a reciprocal.

Independent affine group arithmetic at each available grading prime gives separate native lists of (x,y). Horizontal and diagonal matches over a field are counted by residue histograms. Quadratic matches equal the horizontal count less the diagonal count plus tangencies F'(T)=0 on the diagonal. On matching pairs of CRT horizontal values the grader directly inspects both polynomial factors. The proper multiplicity is the sum of the two native multiplicities less twice the whole-modulus multiplicity. The grading script also reconstructs each printed coordinate and divisor, recomputes x* at nonzero ordinates, and compares the two quotient diagonals to the original sealed abscissa experiment. The explicit grading key is separate from the modulus-only programs.

## Public left-row selection

The first post-run repeat partitioned the rows by the literal Jacobi symbol of the left squared ordinate F(V) and reran the polynomial search on each class. The hashed comparator selects exactly as many rows and keeps the same full right trajectory. The columns below give proper native index-pair counts and unique inputs solved over the 160 controls.

| Arm and left selection | Left rows kept | Native incidences | Inputs split |
|---|---:|---:|---:|
| Coupled, negative ordinate symbol | 164,246 | 59 | 39 |
| Coupled, same-size hash | 164,246 | 62 | 33 |
| Coupled, positive ordinate symbol | 163,434 | 73 | 38 |
| Crossed, negative ordinate symbol | 164,246 | 54 | 36 |
| Crossed, same-size hash | 164,246 | 66 | 41 |
| Crossed, positive ordinate symbol | 163,434 | 64 | 45 |
| Single E', negative ordinate symbol | 0 | 0 | 0 |
| Single E', positive ordinate symbol | 327,680 | 356 | 80 |
| Single E', negative abscissa symbol | 164,037 | 170 | 62 |
| Single E', hash matched to that abscissa test | 164,037 | 166 | 63 |

The negative symbol certifies that every retained horizontal coincidence splits. On each of the 113 coupled or crossed hits on a negative row we checked the positive native symbol at the matching prime and the negative native symbol at the opposite prime. On E' the left ordinate is an actual square already, so its negative class is empty. The supplementary E' abscissa symbol has no one-sided certificate. The shared coupled/crossed selector, including the matched hash ordering, took 0.655 process CPU seconds on the 160, followed by 1.954 seconds for the restricted coupled polynomial searches versus 1.933 for the matched hash, excluding the shared elliptic trajectory generation. No input had a zero left ordinate on the recorded prefixes. The solver computes gcd(F(V),N) for every zero symbol and keeps the zero class separate.

The second post-run selector uses the discriminant Δ(V)=b²−2bV−3V²−4ac. Negative Jacobi for Δ certifies a proper divisor at any quadratic-branch hit on every arm. For Haar Q on E'(F_r) and prescribed V, when F(V) is a nonzero square and both Δ(V) and F'(V) are nonzero, exactly 2(2+χ_r(Δ(V))) points have the same squared ordinate. Of these, 2(1+χ_r(Δ(V))) are on the quadratic branch. If F(V) is nonsquare there are no such Q. A short integer multiple of the fixed right point has no automatic uniform distribution on E'(F_r).

| Residual test on fresh 160 | Rows retained | Negative-discriminant incidences / inputs | Matched hash incidences / inputs |
|---|---:|---:|---:|
| Coupled | 164,409 | 29 / 21 | 29 / 20 |
| Crossed | 164,409 | 31 / 25 | 31 / 27 |
| Single E' | 163,410 | 51 / 34 | 59 / 38 |

This discriminant policy computed the public signs and then graded the selected rows against the complete saved incidence census. No discriminant zero gave a proper divisor. All selectors returned zero on each 28-input high panel. The original finite-law grade passed 648 independent affine grids and all 488 comparisons with the original diagonals. The selector grade reconstructed every one of the 606 horizontal incidences across its 480 fresh arm/input grids. On all 34 coupled and 39 crossed fresh inputs with residual witnesses, the lifted genus-two point was regular and its second projection had a genuinely different abscissa on the same horizontal line.
