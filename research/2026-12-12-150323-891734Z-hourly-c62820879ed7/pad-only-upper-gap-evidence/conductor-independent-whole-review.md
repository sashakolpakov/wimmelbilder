# Independent whole proof and replay

I read the 5,957-byte pad-only gap paper, SHA-256 383739f8328d4602542dd5b059daf0591d929d81939aaed797573500742b876c, along with its protocol and checker. A fresh run of check.py reproduced results.json byte for byte (SHA-256 a226b6f848c6d9bbdaae6fdb533fcf5e31a4b3a90b8cf7782519ab1d93929959).

Every divisor of nr missing from the divisor list of r contains a prime dividing n, including when the two inputs have overlapping prime powers. Its size is therefore at least the least prime of n. Applying that to reciprocal cofactors yields an identical upper gap endpoint and either an identical lower endpoint or a lower endpoint at most M/p. The exact nested-uniform discrepancy gives the stated bound without a relative-gap assumption. In the prime r<p sharp example the first reciprocal divisor above r is p; the formula and the finite equality cases follow.

The reference sampler uses source r only for divisibility checks, while the supplied n enters the numerical upper endpoints. The strict endpoint tests at M/t and M/x work also at integer reciprocals. The zero sentinel is accepted precisely when r<R. The expected scan follows by summing the harmonic series before rejection, with acceptance above one half. Adaptive pads can be coupled on the same randomness until the first discrepancy, then unioned over the uniform conditional bounds.

The 8,783 reported addresses, 4,086 with a shared prime, 3,336,586 site checks and four two-stage histories match the archived results. This calculation concerns additional observations on a given numerical n. No restriction is imposed on a client's independent computations from that input. No correction requested.
