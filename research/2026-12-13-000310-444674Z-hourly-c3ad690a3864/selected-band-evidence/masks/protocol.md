# Registered algebraic-mask and gcd-size controls

Registered before execution, 2026-12-12. Use exact rational Fourier coefficients of P=1+(cos(4*pi*x)+cos(4*pi*y))/3+cos(4*pi*x)cos(4*pi*y)/5 and P^2. This tests the algebraic-mask algorithm and the separate conditional gcd-size receiver, not acquisition of the size oracle.

Native component fixtures (d,e) are (11,13),(13,17),(19,23),(11^2,13),(11,13^2),(11^2,13^2),(11^3,13^2). Operational routines receive n and public polynomial/mask descriptions only. Reference components are used solely for CRT grading and simulated size-oracle replies. Clear small integer gcds through twice the largest written Fourier index.

The fixed polynomial menu is h,h-2,h+2,h^2-4,h(h^2-4),(h-1)^2,h^3-h. Test eight ordered Boolean/rational masks: unit/proper/zero of h; any proper status; XOR of proper at h and h-2; conjunction zero at h^2-4 and proper at h; an ordered mixed Boolean formula; and the fraction of menu entries having proper status. After computing the zero-or-unit statuses of each P_i(u), infer each mixed CRT status and sum its exact weighted coefficient square. Compare with direct gcd evaluation at every actual CRT frequency. Additionally use the fixed public constant polynomial 11 to exercise early factor exits, recording cases where it is instead a unit.

For the proper-gcd mask, verify each component-size stratum has the same exact C=sum_{u!=0}|c_(u,0)|^2. For n<=1000 test every 1<=T<n; for larger n test the endpoints 1,n-1 and each component size minus one, equal, and plus one. Test all three reply perturbations -10^-8,0,+10^-8 against the target/reject threshold C/2. Run a blind binary search with deterministic alternating bounded errors and require that its recovered threshold is a verified proper divisor equal to min(d,e). The oracle uses reference data, and no claim of acquiring that oracle is made.

Freeze standard-library checker and deterministic output after two identical replays. No manuscript or Git changes.
