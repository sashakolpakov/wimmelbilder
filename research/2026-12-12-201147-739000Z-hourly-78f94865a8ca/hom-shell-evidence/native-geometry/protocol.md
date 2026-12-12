# Conjugate-curve shell: finite discussion controls

Registered before code or results, 2026-12-12. No manuscript or archive is
requested by this protocol. These are reference-field checks, not a solver
over an unfactored modulus.

For each prime q in 5,7,11,13,17,19,23,29,31, enumerate all j in Fq except
0 and 1728. Use the canonical model y^2=x^3+3k*x+2k with
k=j/(1728-j). Count its points directly. Group ordinary curves by the
squarefree part of t^2-4q and supersingular curves in the t=0 group. The
geometric-isogeny interpretation uses the mathematical classification in the
discussion; the checker does not construct the isogenies. Report the exact
probability that two independent allowed j's are in the same group, and the
largest group. Independently check that (u,v)->(u+v,u-v) is a bijection and
that conditioning both coordinates to avoid the two exceptional values
leaves every allowed ordered pair exactly once.

For p=5,7,11, construct Fp[t]/(t^2-a), with a the least positive nonsquare.
For every allowed j, check pth powering is conjugation on the canonical
coefficients. Enumerate every affine point of that curve and verify that
coordinate conjugation is a bijection to the conjugate curve. The formal
derivative of x^p and y^p is zero in characteristic p; this is not asserted
over Z/p^e.

For each cofactor q in the first list, find the lexicographically first
nonnegative four-square representation by bounded exhaustive search. Build
the standard integer quaternion multiplication matrix and check B^t B=qI4.
For p=5,7,11 verify p*B^t B=(p*q)I4. These matrix identities corroborate the
polarization calculation, whose isogeny degree is (p*q)^4 rather than p*q.

Use exact standard-library arithmetic. Preserve deterministic JSON and a
fresh byte-identical replay. No bound on native acquisition cost, no
prime-power lifting claim and no all-input isogeny-construction claim will
be inferred from these small controls.
