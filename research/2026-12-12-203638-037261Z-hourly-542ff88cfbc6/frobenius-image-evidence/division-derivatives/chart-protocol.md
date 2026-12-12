# Registered exact infinity-chart control

Added before this separate run on 2026-12-12; the derivative suite is frozen.
On E:y²=x³+A x+B over p=5,7,11,13, using (A,B)=(0,1),(1,1),(-1,0)
when nonsingular, enumerate the group. For every triple of base points with
initial central coordinates zero, check associativity of the extension law
(P,z)+(Q,w)=(P+Q,z+w+slope(P,Q)) when the sum is finite, and central
coordinate z+w when Q=-P. Infinity adds its central coordinate directly.
Linearity in the central coordinates makes these base-triple checks enough
for every central coordinate assignment in the finite cohort.

For each finite P and every odd index n from 1 through31, compare repeated
extension addition with the normalized division-polynomial derivative on
regular affine outputs. At output infinity, compare instead with
w=y φ_n'/(n φ_n), where φ_n=x ψ_n²−ψ_{n−1}ψ_{n+1}. Evaluate φ_n by
three binary normalized-EDS calls and dual arithmetic; use enough p-adic
precision to retain division by the exact p-part of n. Confirm φ_n is a
unit on this infinity branch. This is a known-field algebra grade.

Also verify over Q the order-three point (3,1) on y²=x³−21x+37: its central
coordinate after three additions, and y φ_3'/(3φ_3), must agree. This
checks the Laurent-regularization sign independently of characteristic.
No publication or target-time factoring claim is requested.
