# Independent whole-file review: listing all native sheets

Source: `/Users/sasha/rumor/listing-small-denominators-on-all-native-sheets-of-a-norm-conic.md`.
Reviewed size: 9486 bytes.
SHA-256: `dc2068de9913f95ec6542d4f33e52e377feba4c9c15cb66a377504d7c7c94159`.

Verdict: WHOLE mathematical PASS. No correction requested.

I read all final bytes. Squarefreeness of C proves gcd(a,b)=1 and b invertible modulo C, so every primitive point belongs to exactly one auxiliary-root lattice. The planar primitive-vector count correctly removes the possibly long sequence of nonprimitive central-line multiples. The offcentral-line count is bounded by the area/covolume term, including thin lattices.

The imaginary ellipse has the claimed metric covolume. In the real case, the larger absolute embedding is at least one; the number of dyadic levels is polynomial in the numerical bit-height allowance. The rational square-root approximation moves every admitted point by less than the smaller doubled width. The rectangle width product is exactly 8CD^2 and its scaled covolume is comparable to sqrt(N)/D^2. Both embedding choices preserve the original lattice condition. Exact height tests and deduplication give the stated complete finite list. No unbounded Pell-orbit listing or free regulator operation is imported.

The maximal-order ideal argument is valid even for nonsquarefree written N: helper primes are odd and prime to 2N, hence choose unramified split primes, and I_v has norm C. The sign in I_v=(C,v+theta) matches a=vb. The quotient ideal is integral of norm d^2 and inverse class. Counting its possible ideals gives tau(d^2), bounded by tau_3(d), and the final D(1+log D)^2 class count. The manuscript explicitly requires a separate point-mass bound before applying this to a sampler.

I compared the saved primary and independent all-sheet output JSON files byte for byte. I then checked every listed primitive point by exact integer arithmetic, its denominator bound, its native root and both gcds, and recomputed all eight table rows. The d=8 crossed point has root 1904 against 1111 and gcds 61,67. The center point has root 1265 against 260 and gcds 67,61. The table agrees exactly. This review did not select a new rectangle or rerun either solver. The independent implementations and finite selection scope are retained separately.

The all-sheet listing omits the inherited native-certificate congruence. Its new factors therefore do not contradict the preceding 148-vector inherited-certificate failure. The source accurately separates this paid finite listing from the still-missing input-uniform useful-sheet probability.

Data checked:
- `/tmp/check_all_sheets_bounded_denominators.json`: 7550 bytes, SHA-256 `5fca598db253a7ae738826dea4a49beb93bcf6a716172aae1d160e9ff3089cf7`.
- `/tmp/20261212-all-sheets-verification/independent_results.json`: 7550 bytes, SHA-256 `5fca598db253a7ae738826dea4a49beb93bcf6a716172aae1d160e9ff3089cf7`.
