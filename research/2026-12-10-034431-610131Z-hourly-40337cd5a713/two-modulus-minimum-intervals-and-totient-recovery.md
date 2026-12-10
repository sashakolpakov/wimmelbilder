# Totient recovery from two modular intervals beside a minimum

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). In one record take \(n\) independent positive geometric waits of mean \(B\). Reveal their first minimum layer, with its raw level \(M\) and the indices attaining it. If there is a survivor, select a neighboring pair consisting of a minimum \(i\) and a survivor \(j\) by a fixed rule on the reported indices. Request the centered wait at \(j\) modulo \(a\), and the centered sum on the two-site interval \(\{i,j\}\) modulo \(b\). The moduli are written and coprime. Both readings concern this one realization. Each subsequent record starts afresh.

**Two moduli of order \(\sqrt n\) per record suffice to recover the full totient on every odd input.** The receiver uses \(O(L\log(2L))\) independent records in expectation and needs just one of 64 labels from each usable record. A Fourier version, for any integer \(1\le S\le n^{1/6}\), reduces the largest requested modulus to \(O(\sqrt n/S)\) using \(O(S^4 L\log(2L))\) records. Its observation can be one randomized trigonometric bit. Both bounds give constant-probability recovery and verified complete factorization by repetition. They price a receiver with the stated joint observations. The minimum layer and either interval taken separately already have polynomial expected bit cost. [Minimum layer with its addresses](minimum-layers-and-the-surviving-centered-waiting-path.md) · [Single compatible interval](compatible-interval-observations-after-revealing-the-minimum-layers.md)

## What the two readings measure

Unless all sites tie, an endpoint of a reported run of minimum indices borders a survivor. Sorting just the reported indices finds such a pair. Conditional on the entire first layer, the selected survivor has wait \(M+G'\), where \(G'\) is a fresh positive geometric of mean \(B\). Put \(X=G'-B\). Subtract \(M\) from the first reading and \(2M\) from the second. They now give \(X\bmod a\) and \(X-B\bmod b\). Let \(N=ab\), let \(k=a^{-1}\bmod b\), and combine the adjusted readings by CRT into \(0\le U<N\). Then
\[
             U\equiv X-akB\pmod N,\qquad
             U/N\equiv -k B/b+X/N\pmod1.                         \tag{1}
\]
This sign holds on either side of the minimum. The unusable all-tie event can return a separate null symbol. Its probability is at most \(B^{1-n}\le1/4\), since conditional on the first site's wait every other site's mass there is at most \(1/B\). Retrying until usable has constant mean overhead and leaves the asserted law of \(X\) intact. The observer can form the specified label internally and discard both the layer and the two residues.

We use a simple circle reconstruction. For a fixed odd \(b\), select \(k\equiv2^s\pmod b\) for \(0\le s\le s_* =\lceil\log_2 b\rceil\). Suppose \(y_s\) estimates \(-2^s B/b\) modulo one within \(1/10\) at each scale. Lift \(y_0\) arbitrarily, then lift each \(y_s\) nearest twice the preceding lift. These are the correct lifts relative to a single representative \(\theta\equiv-B/b\pmod1\), since the distance to the intended lift is at most \(2/10+1/10<1/2\). Thus rounding \(-b\widetilde y_{s_*}/2^{s_*}\) determines \(B\bmod b\). This works also at zero and at crossings of the cut used to represent angles.

## A constant alphabet at the square-root scale

Take \(b\) to be the least odd integer strictly above \(\sqrt n\), then repeat for \(b+2\). These are coprime and their product exceeds \(n>B\). For each chosen \(b,s\), take the least integer \(a\ge4096 n/b\) with \(a2^s\equiv1\pmod b\). It exists within one period, and \(a,b=O(\sqrt n)\). A usable record returns the single label \(\lfloor64U/N\rfloor\). Since \(\mathbb E|X|\le2B\), the chance that \(|X|>N/64\) is at most \(128n/N\le1/32\). On its complement, the circular distance from the reported bin center to the desired phase is at most \(1/64+1/128<1/32\).

At each scale take \(C\log(2L)\) usable records for a sufficiently large absolute \(C\). With failure probability less than \(1/(100(L+1))\), a strict majority of their centers are within \(1/32\) of the phase, by the binomial tail bound. Return a sampled center with the most centers within circular distance \(1/16\). All good centers count each other. A maximizing neighborhood therefore includes a good center, so its center has error at most \(3/32<1/10\). A union bound covers all scales at both moduli. Circle reconstruction followed by CRT yields the unique candidate in \([0,n)\) when these estimates succeed.

## Smaller moduli from a centered geometric reference

Write \(e_N(z)=\exp(2\pi i z/N)\). Independently generate the reference \(X=G'-B\) using the exact centered-wait sampler at quota one. By (1) the target and reference means \(Z=\mathbb E e_N(U)\), \(Z_0=\mathbb E e_N(X)\) obey
\[
 Z=e_N(-akB)Z_0,\qquad
 |Z_0|^{-2}=1+4B(B-1)\sin^2(\pi/N).
\]
The second equality follows by summing the geometric series for \(G'\). In particular both complex means have magnitude at least the known \(\lambda=(1+8n/N)^{-1}\). Estimating the two complex means **separately** to error \(\lambda/64\) determines their difference of arguments, in turns, to better than \(1/32\). For instance each individual angle error is at most \(\arcsin(1/64)/(2\pi)\), leaving room for numerical rounding. No phase of the reference is presumed known. [Exact independent centered geometric reference](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint)

For a literal bit observation the caller selects the real or imaginary part. Given \(U\), return a sign of conditional mean \(\cos(2\pi U/N)\) or \(\sin(2\pi U/N)\) as selected. Use the same operation on separate public reference draws with input \(X\). Independent bounded-mean estimates of the four real coordinates cost \(O((1+n/N)^2\log(2L))\) usable samples per scale by Hoeffding's inequality, with failure probability less than \(1/(100(L+1))\). A fixed allocation of real and imaginary calls suffices. Binary evaluation to the needed angular accuracy uses \(O(L)\) precision bits. An exact sign coin given a residue can compare its smooth probability to an independent uniform binary tape, with geometrically decaying excess precision. The estimator can also use the full residues and bounded trigonometric scores directly.

Choose the least odd \(b_0>\sqrt n/S\) and run the reconstruction at \(b_0,b_0+2,b_0+4\). Any common divisor of two divides two or four, so the three odd integers are pairwise coprime. Their product exceeds \((\sqrt n/S)^3\ge n\). At each dyadic scale choose \(a\in[b,2b)\) with \(a2^s\equiv1\pmod b\). Now \(a,b=O(\sqrt n/S)\) and \(N\ge b^2>n/S^2\). This proves the claimed sample count, including the independent reference draws, with polynomial bit overhead per sample and polynomial postprocessing in the written lengths apart from summing the samples. In particular, for \(S=\exp(O((\log n)^{1/4}(\log\log(3n))^{3/4}))\) in the stated range, the total count stays at that same exponential scale. Each pair of moduli is chosen publicly before its record.

In either construction a complete batch is correct with probability bounded below by an absolute constant. To verify, reject candidates outside \([1,n)\); apply the ordinary modular squaring ladders for a totient multiple with a bounded budget of \(O(L\log(2L))\) trials across recursive splits. Handle primes and perfect powers directly and check the returned prime powers and their product. For the true candidate repeated independent trials split cofactors with at least two distinct prime bases with constant probability per trial, so the budget suffices with constant probability. Restart a failed batch, and if returning the totient compute it from the verified factors. Conversely, supplied factors give \(B\) and exact sampling of these joint records, including their randomized reductions, in expected polynomial work per record. [Verified splitting from a totient multiple](native-unit-trials-and-finite-pilot-factor-recovery.md#recovering-a-period-and-factoring-the-same-input)

## An exact source at small modulus products

For arbitrary written coprime \(a,b\ge2\), write \(\beta=n/(L+1)\le B\) and let \(F(n)\) bound the expected cost of a verified complete factorization. The joint pair of residues, together with its actual first layer, has an exact source of expected bit work
\[
             \bigl(1+\min(1,8N/\beta)F(n)\bigr)
                  \operatorname{poly}(L,\log(2N)).
\]
Draw the layer by its ordinary source. Conditional on a usable layer, the density of \(U=j\) relative to a uniform site modulo \(N\) is
\[
 w_j=\frac{N}{B}\,
   \frac{(1-1/B)^{[j+(1+ak)B-1]_N}}{1-(1-1/B)^N},
\]
where brackets denote the least nonnegative residue. This follows by summing the positive geometric masses on the progression determined by (1). The ratio of its largest to its smallest value is at most \(\exp(2N/B)\), since \(B\ge2\). Open an independent gate of rational probability \(\gamma=\min(1,8N/\beta)\). On a closed gate return a uniform site. On an open gate factor \(n\). For \(\gamma=1\), draw the known-parameter wait directly. For \(\gamma<1\), the density has uniform mean one and \(\exp(2N/B)-1\le4N/\beta\), so \(1+(w_j-1)/\gamma\) belongs to \([1/2,3/2]\). Draw from this latter density by uniform proposals with acceptance equal to half its value. Its mixture with the closed gate has exactly the desired masses. The denominator \(1-(1-1/B)^N\ge1/B\), \(1/\gamma\le n\), and binary powering at a named site with a held uniform threshold costs expected polynomial bit work. The two original residues follow by reducing the resulting \(U\) and adding the separate raw shifts. This prices one actual pair even when its two interval outputs are returned in full. [Verified factorization cost bounds](sampling-product-congruences-by-prime-size.md)
