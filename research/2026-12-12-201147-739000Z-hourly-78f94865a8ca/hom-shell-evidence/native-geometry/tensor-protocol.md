# Registered supplemental twisted-tensor discriminant control

Registered 2026-12-12 before writing or running tensor_check.py. This adds a
known-field regression to the unchanged original protocol and results.
The parent has authorized these controls for the conjugate-shell release.

Use q=5,7,11,13,17,19,23,29,31 and every canonical elliptic model with
j in Fq other than 0,1728. Count points independently over Fq and Fq².
Check T=t²−2q against those direct extension counts. For every ordered pair,
compute both the 4 by 4 Sylvester resultant of X²−T_i X+q² and the rational
4 by 4 matrix of A -> F2 A F1^{-1}, using companion matrices. Check
Res=q²(T1−T2)² and q² det(I−Hom)=(T1−T2)². Grade ordinary geometric
classes by the squarefree part of t²−4q and the supersingular trace-zero
class as in the original protocol; for distinct classes and q>16 assert
the squared difference is nonzero modulo q. Report smaller-prime failures,
if any, without claiming the sufficient q>16 cutoff is necessary.

For p=5,7,11 and every allowed j in Fp², count points directly for j and its
conjugate; verify equal traces and hence zero tensor discriminant. Infinity
is counted explicitly. No native trace is supplied to an unfactored-modulus
algorithm: primes, traces and class labels here are reference data.

Preserve deterministic JSON, replay it byte-for-byte, and pin source/output.
This does not implement a native Frobenius, a quarter-time tensor contractor,
or a lift to prime-power coefficient rings.
