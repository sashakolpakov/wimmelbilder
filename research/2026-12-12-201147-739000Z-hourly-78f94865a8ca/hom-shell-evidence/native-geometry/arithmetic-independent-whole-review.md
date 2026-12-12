# Independent whole-source and finite-control review

Reviewer: arithmetic_support_structure. Date: 2026-12-12.

**PASS**, with the acquisition limitation stated in the manuscript. This
receipt binds the complete 11,363-byte source
`a-conjugate-elliptic-isogeny-shell-for-every-composite.md`, SHA-256
`2f3915bf075ccbba3d39baf116501374a169363c9c80f2de32c65c230181cca3`.
The manuscript was read in full; no source or Git changes were made.

The independent mathematical checks cover:

* The CRT probability 1/4 of a designated inert/split pair, the native-field
  relative Frobenius witness, the four-square degree sum, and quaternion
  polarization identity. The resulting four-dimensional isogeny has degree
  n^4, not n. Residue-field existence is correctly separated from lifting
  to a prime-power coefficient ring.
* The uniform Deuring trace bound O(sqrt(s) log²s), the at-most-six ordinary
  traces in a geometric isogeny class, and the rational supersingular
  trace-zero case. These yield the stated split-pair failure probability.
* Symmetry of every modular-polynomial factor over the quadratic algebra;
  Kronecker vanishing at the inert native level; nonvanishing at every
  menu level at a geometrically nonisogenous split pair, including level s.
  The proper-gcd argument retains repeated native prime powers.
* Nonzero substitution Phi_l(X,X^p) when l+1<p, the inert and split degree
  bounds, and their O(b²/p+b²/s) union bound. These bound individual small
  numerical levels and do not exclude a different collective algorithm.
* The Weil-restriction trace contrast and the new twisted-tensor identity.
  For P_i(X)=X²−T_i X+Q, Res(P_1,P_2)=Q(T_1−T_2)² and
  det(I−F on Hom)=Res/Q². At a split site the two factors t1−t2 and t1+t2
  are nonzero under geometric nonisogeny, and have absolute value below s
  when s>16. The integer discriminant is therefore nonzero modulo s.

The cited Kronecker congruence was checked in Kaneko–Zagier, equation (36),
PDF page 28; Sutherland's public table describes the cyclic-isogeny
polynomials and their symmetric storage. Lenstra's §1.5 weighted trace
formula was checked in the primary paper. Tate's finite-field isogeny
criterion supplies the equal-characteristic-polynomial implication. The
Néron–Severi/Hom description has the stated fiber quotient; it introduces
no algorithm for acquiring Hom generators.

The original standard-library `check.py` and the separately preregistered
`tensor_check.py` were independently run and freshly replayed. Both outputs
are byte-identical to the saved JSON. The original totals are 2,761 ordered
split pairs, 189 inert curves, 17,475 affine point images and 27 Gram checks.
The tensor supplement directly grades 137 prime-field models over their
quadratic extensions, 2,761 ordered exact Hom/Sylvester identities, 2,180
large-prime nonisogenous nonzero residues, and 189 inert zero discriminants.
Its six small-prime modular false zeros are included, not discarded.

The separate modular-polynomial JSON
`20261212-conjugate-hecke-shell/results.json` (SHA prefix ad08e4a0) was read
and compared with the manuscript: 700 parameter samples, 247 eligible
inert zeros, 568 certified nonisogenous split sites, 123 inconclusive split
sites, and respectively 28/100 and 21/100 proper gcds at n=17·29 and 41·53.
That executable was independently replayed by the other reviewers; this
receipt does not claim a second execution of it.

No compact public folded Frobenius has been constructed here. In particular
public quadratic conjugation swaps the two split components whereas native
Frobenius fixes them; substituting one for the other erases the desired
trace distinction. The finite tests are known-field forward grades, not a
native trace supplier or an all-input quarter-time factoring algorithm.

The explicit public file inventory and SHA-256 pins are in manifest.json.
