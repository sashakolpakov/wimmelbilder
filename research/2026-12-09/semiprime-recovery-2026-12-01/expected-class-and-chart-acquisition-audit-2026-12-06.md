# Expected class costs and classical chart acquisition

6 December 2026. The objective remains a classical expected
\(L_N[1/4,O(1)]\) algorithm for every fixed input. It is not achieved here.
The preceding turn completed the requested manuscript delivery check; it
did not improve the factoring exponent.

Two bounded reviews completed in this turn. Neither acquired a new useful
factoring source. The following expectation calculation is specific enough
to keep an existing exhaustive scan from being mistaken for an inexpensive
average-case procedure.

## Full candidate enumeration under the actual class law

Use the **class-only** source in
[primitive-square-points-in-all-class-halves.md](primitive-square-points-in-all-class-halves.md).
It chooses fairly between \(s=2N,6N\), proposes one canonical ideal,
restarts on failure, and publishes the reduced form of the square of the
accepted class. It does not perform the additional ternary seed trial in
the full shell sampler. Let \(n\asymp\log N\),
\(E=\exp(n^{1/4}(\log n)^{3/4})\), and
\(M=\lfloor2\sqrt{s/3}\rfloor\).

Consider **full enumeration** of primitive pairs satisfying
\(F(x,y)\le M^2\), with primitive horizontal vectors handled separately,
as in
[constant-height-square-points-and-residue-line-decisions.md](constant-height-square-points-and-residue-line-decisions.md).
The expected number of candidate iterations is \(\Theta(\sqrt N)\).
This statement is not about a decision procedure stopping at its first YES,
other conic algorithms, early factor exits, or the complete factorer. It
also does not assert an exact theta bound for bit operations.

Here is the proof. The raw mass of an individual class at helper \(s\) is
\(1/(2T_s)\), where \(T_s\asymp n\sqrt s\). Squaring has at most
\(|G_s[2]|\le8\) preimages. The number of canonical forms whose leading
coefficient is below \(R\) is bounded by
\[
 \sum_{j<R}D_s(j)\le\sum_{j<R}\tau(j)=O(R\log(2R)).
\]
Set \(R=\sqrt s/E\). Summing the two raw helper masses gives an
\(O(1/E)\) exceptional probability before acceptance. The already proved
favorable-helper class-number estimate gives class-only acceptance at
least \(c n^{-4}\). Consequently the accepted squared-class law satisfies
\[
 \Pr\{a<\sqrt s/E\}=O(n^4/E)=o(1).
\]
No lower bound for both helper class numbers is needed, and no seed
acceptance factor belongs in this normalization.

On a remaining reduced form
\(F=ax^2+bxy+cy^2\), we have
\(|b|\le a\le c\), \(ac-b^2/4=s\), and
\(a\le2\sqrt{s/3}\). Put
\[
 X=\left\lfloor\frac M{4\sqrt a}\right\rfloor,
 \qquad
 Y=\left\lfloor\frac{M\sqrt a}{4\sqrt s}\right\rfloor.
\]
The positive rectangle through \((X,Y)\) lies in \(F\le M^2\): its
three terms are bounded respectively by \(M^2/16\),
\(M^2/(8\sqrt3)\), and \(M^2/12\). Their sum is less than \(M^2\).
Moreover, \(XY=\Theta(\sqrt s)\) and
\(\min(X,Y)\gg s^{1/4}/\sqrt E\). Möbius inversion gives
\[
 \#\{1\le x\le X,1\le y\le Y:(x,y)=1\}
 =\frac{XY}{\zeta(2)}
   +O\bigl((X+Y)\log(2\min(X,Y))\bigr).
\]
For completeness, this follows by expanding the coprimality indicator as
\(\sum_{d\mid x,y}\mu(d)\), replacing the two floors by their main
terms, and bounding the remaining tail of \(\sum d^{-2}\).
The error is \(o(XY)\) since both rectangle sides grow faster than any
power of \(n\). Thus there are \(\Omega(\sqrt s)\) primitive candidates
even in this positive rectangle, without sign duplicates. The existing
completed-square upper bound is
\(O(1+M^2/\sqrt s)=O(\sqrt s)\) on every reduced form. Together with
the nonexceptional probability this proves the expectation claim.

Agent `ternary_class_average_cost_audit` supplied this calculation; ROOT
read the two source notes entirely and independently checked the
normalization, rectangle inequalities, coprime-pair count, and scope.
The distinction between the class-only source and the joint seed/class
source was checked explicitly; no source correction was required.

## What the reviewed classical chart routines supply

Agent `classical_chart_source_receiving` read the following three
`morerumor` notes entirely, together with the stated supporting source
notes and existing weighted-projection provenance:

- `COUPLED_ANGULAR_CHART_SOURCE.md`: classical same-word chart refinement,
  exact covariance calculation, and weighted-prefix sampling, with graph
  widths, moments, and certified gaps charged. The affordable certificate
  and a useful input-dependent carrier are not acquired by the result.
- `PENCIL_GUIDE_ACQUISITION.md`: classical enumeration of bounded
  combinations of supplied rows. Coverage by a qualifying pencil remains
  a hypothesis; the released short-basis guarantee and downstream
  intrinsic tower routines retain quantum steps.
- `AFFINE_GAUSSIAN_CLASS_ISOLATION.md`: a reduction using a promised
  numerical unique-shortest-orbit oracle and a separately acquired residue
  list. It does not supply those inputs classically.

The existing
[weighted projected-union result](weighted-projected-unions-and-attained-keys-2026-12-05.md)
already prices generic weighting and conditioning from supplied record
representations. None of the inspected chart results supplied an omitted
classical factoring acquisition theorem. ROOT does not claim an entire
independent read of all these chart notes; the receiving scope here is the
completed agent review. ROOT also read `CLASS_COFACTOR_HEIGHT.md` entirely;
its weighted class-relation bound supplies no new input-dependent norm
allocation.

## Continuity and next obligation

The manuscript and previous research files were left unchanged. No source
instances, factor tests, numerical experiments, builds, Git operations,
coefficient optimization, or stopped-task partials were used. The two
assigned reviews completed; there is no pending process to resume.

The remaining obligation is still an actual acquisition or receiver whose
complete expected cost and joint useful-event probability meet the
quarter-exponent budget. The expectation calculation above only closes
an average-cost reinterpretation of one full enumeration. It gives no
general lower bound and does not exclude a faster decision or listing
algorithm.
