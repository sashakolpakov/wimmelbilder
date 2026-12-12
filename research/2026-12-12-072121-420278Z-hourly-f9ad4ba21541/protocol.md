# Predeclared checks for sharp Cartesian packets

Use two rows of independent mutually coprime odd blocks, (33,5,29) and (49,53,101). Both composite leading blocks equal 1 modulo 8 and all four prime endpoints equal 5 modulo 24. The second leading block is a prime square. Use its actual period 49, including imprimitive zeros. The ordinary physical numerator of each row equals 1 modulo 4. On odd physical integers an all-negative or mixed-target row therefore has value (1 + target times the product of its three local denominator characters)/2. Set the total weight to zero on even physical integers. These synthetic coefficients and tests assert no statistics about randomly generated factoring probes.

For each block compare every normalized arithmetic Gauss coefficient to the direct local Fourier transform of its Jacobi symbol. For each row compare the Fourier transform of its entire periodic physical soft weight to the product-form lookup. Both row periods are manageable. The global period is not transformed.

Use all four choices of the two target signs. At each block use either weight identically one or the complex unit weight i^((j^2 + (i+1)j + i) mod 4), where i is the block index starting at zero and j is the signed offset. For each of the following tuples take the complete Cartesian packet of offsets -F through F in each coordinate. Centers are in the displayed block order. Wrapping is modulo the corresponding block. All packets contain distinct local frequencies.

| Label | F | Centers |
|---|---:|---|
| dc | 0 | 0,0,0,0,0,0 |
| both-forced-singleton | 0 | 1,2,7,7,5,8 |
| incompatible-singleton | 0 | 1,0,7,7,5,8 |
| wrapped-optional | 1 | -1,1,-1,0,-1,1 |
| mixed | 1 | 32,4,28,7,52,3 |
| two-forced | 1 | 1,3,7,7,5,8 |
| wide | 2 | 0,1,28,7,52,16 |
| imprimitive-zero | 1 | 0,1,28,3,5,8 |

Use the inclusive physical intervals [1,15], [23,35], [10000013,10000025] and the one-point even interval [8,8]. Compare three readings on each of 256 combinations of packet, weight, target and interval.

1. Enumerate all Cartesian Fourier addresses. Each coefficient comes from the independent full physical row transforms. Sum each additive phase on all odd integers in the requested interval.
2. Extract one common carrier from rows forced by their frequency packets. Leave the rows containing DC in all three blocks inside the product. Evaluate the resulting product on the odd integers.
3. Expand the low-offset factors of the common-carrier product as Taylor polynomials on short panels. Evaluate interval power moments of the carrier by geometric weighted block translation. This path does not use the direct Fourier enumeration. Bound the local Taylor remainder explicitly.

Compare all three results with absolute tolerance 1e-9. Record maximum discrepancies and the error by case, with at least one nonzero forced and one zero incompatible case. Check the stated absolute bound W 2^-t (1+(2F+1)^3/T)^t on each interval, where W is its integer length, T=4 and t=2. The direct row transforms and numerical comparisons use floating point. The evidence tests finite identities and implementation choices, independent of a claim about general bit complexity.
