# First cutoffs from secants and their crossings

This directory contains a runnable native-factor decoder and separately registered finite controls. The decoder receives a positive odd native integer \(n\), a supplied prime-power factorization of \(D\), and measurements. No factorization of \(n\), true active slope or affine nuisance term is an input. The checks use native factors to generate independent physical first-cutoff values.

## Arithmetic contract

Put \(C=nD,\ S=n/D\). At a prime \(\ell\), on an odd nonsquare modulus,
\[
 F(\ell)=2J(C\ell)=\min_{e\mid C}\{\ell e+C/e\}.
\]
Every pair can be oriented so that the distinguished copy of \(\ell\) is removed from one operand. This suffices for the identity even on overlap. The favorable-packet hypothesis requires each pair of prime endpoints to share an active line, and the lower through higher bands to have slopes \(e_1>e_2>e_3\). It requires an informative slope \(e_2\): the two middle operands \(\ell e_2,C/e_2\) are strictly below \(n\). Concavity, or direct comparison of the other lines with an affine function on the interval, implies stability throughout a pair with a common endpoint minimizer. No endpoint-purity or probability-of-selection assumption is part of the numerical algorithm; those are hypotheses for guaranteed recovery.

In the normalized horizontal coordinate \(x=\ell/S\), the crossing between two of these lines is
\[
        x_{ij}=D^2/(e_i e_j).
\]
Adding any common affine function to the measured lines, or multiplying them all by the same nonzero scalar, preserves the crossings. Given positive enclosures \([a,b],[c,d],[e,f]\) for \(x_{12},x_{13},x_{23}\), respectively, the integer middle slope lies in
\[
  \left[\left\lceil\sqrt{D^2c/(bf)}\right\rceil,\ 
        \left\lfloor\sqrt{D^2d/(ae)}\right\rfloor\right].
\]
The order of the three intervals matters. A constant-relative-width crossing interval gives a constant-relative-width slope box; for crossings bounded above and below by positive constants, an additive \(\eta\) gives an \(O(\eta)\) logarithmic width.

For a numerical pair \((p,y_p),(q,y_q)\), \(p<q\), independent errors of magnitude at most \(E\) in the reported units enclose the secant slope and intercept with radii \(2E/(q-p)\) and \(E(p+q)/(q-p)\). Errors need not be random or uncorrelated. Subtract the two intercepts and slopes in opposite orders, divide their interval enclosures, and multiply by \(D/n\). The implementation declares the crossing unresolved if the signed denominator straddles zero or positivity is unresolved. If the vertical gain is \(g\ne0\), data of the form \(A+B\ell+g(F(\ell)+\epsilon_\ell)\) with \(|\epsilon_\ell|\le E_0\) use the reported radius \(E=|g|E_0\). Arbitrarily small unknown gain at fixed absolute measurement noise has no uniform conditioning guarantee.

The two-line route assumes calibrated unit gain. Its true differences are \(Z=e_1-e_2,\ W=C/e_2-C/e_1\). The positive root of \(x(x+Z)=CZ/W\) increases with \(Z>0\) and decreases with \(W>0\). Indeed its two logarithmic derivatives are \(x/(2x+Z)\) and \(-(x+Z)/(2x+Z)\). Evaluate opposite exact rectangle corners after intersecting the difference intervals with the positive integers. This bounds the integer \(e_2\) without knowing additive drift. All integer square roots and divisions in both routes use rational arithmetic.

A fixed-orientation Boolean comparator per pair can instead be guaranteed correct outside a radius \(\eta\) of its true crossing. In sign mode each crossing is assumed to lie in \((\eta,1]\), so a probe at zero calibrates the unknown direction. Bisect the current interval; retain the indicated half enlarged by \(\eta\) at the cut, intersected with the existing enclosure. This preserves the true crossing even for adversarial answers in the ambiguity band. After \(s\) steps its width is at most \(2^{-{s}}+2\eta\). This reads \(3(s+1)\) bits for the three crossings. An independent gray-zone sign error and an error in a numerical vertical reading are different contracts; the finite suites exercise them separately.

## Verified native search

For one admissible integer slope \(e_2\), take \(b=\gcd(e_2,D)\); then \(e_2/b\mid n\). The informative-slope condition forces \(1<e_2/b<n\): if \(e_2\mid D\), the opposite operand contains \(n\). The search tests each \(b\mid D\), divides the slope window outwards by \(b\), and reflects all parts above \(\sqrt n\) by \(v\mapsto n/v\) using exact integer endpoints. Merging overlapping windows avoids repeated work. A reported factor always undergoes division against \(n\). An invalid or uninformative packet may still yield an incidental verified split.

For a window of logarithmic width \(\rho\), the cited binary divisor-window theorem gives \(O(\tau(D)(1+n^{1/4}\rho)\operatorname{polylog}(2nD))\) numerical search work. In a binary band \(2^j\le v<2^{j+1}\), it charges blocks of length \(2^{\lfloor j^2/\operatorname{bitlen}(n)\rfloor}\). A known shorter upper bound on the search bands improves this factor as in the compact cutoff paper. In separated bands with spacings at least \(S/H\), crossing values bounded away from zero and slope differences \(\asymp D\), the computed log width is \(O(HE_0/n)\) when this is sufficiently small. The code returns an inconclusive outcome for empty/noisy boxes when the numerical preconditions fail.

The default standard-library backend scans integer positions and charges each position against its work cap. The optional python-flint backend actually uses LLL and charges each lattice slice. Its polynomial basis at candidate \(v=s+u\) consists of \(n^{(m-i)_+}(s+u)^i\), scaled by the slice length \(X\) in column degree. For \(v\mid n\) all basis values are divisible by \(v^m\). A returned nonzero row with scaled coefficient absolute sum below \(2^{jm}\) therefore vanishes as an integer at every required offset. Taking all integer roots and testing actual division completes the slice. It tries small dimensions first, then the cited \(4\operatorname{bitlen}(n),4j\) choice on an eighth-block. Slices of at most eight positions use direct division. The implementation raises an explicit error if the numerical library fails to produce a certifiable vector. The bit-complexity theorem uses polynomial-time lattice reduction and integer polynomial root extraction. [Binary divisor-window proof](https://github.com/sashakolpakov/wimmelbilder/blob/a302cb02c7e437cdde2f5eb308d692037a6153f7/research/2026-12-09/sharp-divisor-heat-sums-in-supplied-operand-residues.md)

## Running the code

Run the following commands in this directory. The first two reference checkers use standard-library Python. The checks that exercise the optional lattice backend require python-flint.

    python3 -B decoder.py < example.json
    python3 -B check.py
    python3 -B summary.py
    python3 -B bit_lattice_check.py
    python3 -B rounded_lattice.py

The CLI accepts JSON on stdin. Supply n, D_factors as a list of [prime,exponent] entries, and one of the following modes.

- **crossings** takes intervals in the order (12,13,23), each a rational lower/upper pair.
- **sign_transcript** takes steps, eta and bits, stored pair-by-pair with calibration first.
- **six** and **four** take pairs of [prime,reported_value] endpoints and the vertical error E.

Integers and rational strings are accepted. For a lattice-backed search set backend to lattice; a null cap removes the default cap of three million work units. Successful output contains a verified proper factor; other statuses describe exhaustion, a work cap, or unresolved data. The example is the ungraded central six-reading semiprime case with full alternating error and common affine distortion. Its broad finite scan illustrates correctness and does not measure the asymptotic search bound.

Across seven physical native families, the ungraded fixed triple gave stable lines in each of its three pairs in six cases; five had distinct slopes and an informative middle. Exact six-point recovery succeeded in five of seven. Alternating full endpoint errors of magnitude \(\lfloor n^{3/4}\rfloor\) succeeded in three, and seeded bounded errors in four. Proof-side selection found a qualifying triple in five of the seven. On those five, exact six-point recovery and alternating full-error recovery succeeded in all five; seeded bounded errors succeeded in four. The remaining runs at these comparisons were inconclusive. These are deterministic menu controls, including recorded misses, not an empirical proof of a uniform or independent success distribution. Selection used the fixture oracle only in the explicitly graded arm.

Each of the five qualifying triples gave four verified 123-bit comparison runs with signs reversed or preserved and either exact comparisons or adversarial reversals within half of a \(2^{-16}\) ambiguity radius. Twenty-one lattice-control intervals contained 20 verified divisor occurrences over 233 slices, including 25 actual LLL slices. A separately registered rounded-data example used dyadic crossing intervals of width \(2^{-14}\) and returned 1,000,003 on 1,700,026,100,063. It used 529 divisor slices, including 192 LLL slices and an LLL-based terminal hit. Reference cutoffs, line selection for the graded experiments, and deliberate corruption used the known fixture factorizations outside the decoder. No first-cutoff or sign oracle for unknown factors is constructed here.

## A literal 239-bit theorem packet

The seven smaller deterministic menus above use a reduced fixture front and centers near the lower band endpoints. Some endpoints lie outside the theorem bands. A separate preregistered run used the paper's actual wide squarefree front starting at \(D_0\), a 239-bit balanced native input, and the exact bands \([.08,.085],[.16,.17],[.32,.34]\). Each band used full-width \(h=\lfloor S/L^5\rfloor\) cells, random uniform cells and slots, and the spacing check \(\ell'-\ell\ge h/L^3\). The first admissible pair in each band was retained without checking its hidden slope. The 137-bit front and all six prime positions appear in the JSON. Public rejection took 2,050, 894, and 1,496 proposals.

All three measured lines were pure and ordered. The exact crossings and, separately, fine sign measurements under either orientation gave the singleton 138-bit middle slope. Each sign transcript used 816 comparisons, and the public decoder verified the same proper divisor of the 239-bit input. Independent full alternating vertical errors of magnitude \(\lfloor n^{3/4}\rfloor\), with a common affine shift and negative gain, gave a correct middle-slope interval whose endpoint difference had 126 bits. The true slope enclosure was checked without scanning that large box. The one-packet test records a direct selected example and has no packet-frequency interpretation. The fixture inputs and certified primality checks require python-flint.

    python3 -B literal_wide.py
