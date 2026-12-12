# Deterministic checks for one count per input modulus

Fix integers n odd, 7≤n≤325, coprime to 15. For each n and every h from L(n)+4 through L(n)+79, with L(n)=ceil(log2(2n)), construct the first listed filler 3^k or 5·3^(k−1) whose product with n exceeds 2^(h−2). Verify the exact bit length, membership in the correct dyadic interval and minimality against an independently enumerated union of filler powers. Both filler types must occur.

On n=49,77,143,7²·11,7·11·13, take offsets h−L(n)=8,9,20,21. Compute the full padded and unpadded rational probabilities using the known finite factor lists. Check exact correction and its positive bound. Add both deliberately signed errors ±1/m² and check the claimed scaled bound, including the input-to-cell factor four. Rational arithmetic is exact.

For a boundary arithmetic check use the two-base inputs 65537·65539 and 65537²·65539. At h=2L and 3L use both padded measurements with deterministic errors of opposite signs ±1/(8m), correct them, round twice their difference divided by L to obtain the number of bases, and enumerate a radius-ten list of candidate sums. Verify the true factors from that list by the exponent polynomial and integer roots. These shorter finite counts exercise rounding on the chosen examples; the theorem's heights for all inputs are larger. Report failures if any, fixed beforehand.
