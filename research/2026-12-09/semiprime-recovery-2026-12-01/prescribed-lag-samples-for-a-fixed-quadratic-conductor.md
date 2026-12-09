# Prescribed-lag samples for a fixed quadratic conductor

A fixed quadratic naming table of full rank supplies bounded, signed observations of its selected character at a prescribed unit displacement. The joint position can be uniform on the full residue ring, including at prime powers in the input. This extends the previously available weighted two-point measurement for the sum of two prime characters to an exact observation for one selected character. [Naming-table law](isolating-one-divisor-in-the-ordered-fourier-bit-test.md) · [Earlier paired conic measurements](paired-conic-measurements-and-factor-frequencies.md)

## Unit pairs

Let \(N\) be odd and \(G=(\mathbb Z/N)^*\). Keep fixed a table of units \(u_i\) whose local Legendre-sign matrix has full row rank, and a valid tag \(e\) selecting \(\chi_s\) as in the naming-table law. For a uniform bit vector \(b\), put \(d_b=\prod_i u_i^{b_i}\) and \(\sigma_b=(-1)^{e\cdot b}\). For a prescribed unit \(h\) and a fresh uniform unit \(t\), form \(U=d_b t^2\). Then \(U\) is uniform in \(G\), since the sign vector of \(d_b\) is uniform and squaring gives a uniform element of the joint square subgroup. On the reference sampling path, \(\sigma_b=\chi_s(U)\).

Accept when \(U-1\) is a unit and return \(X=h/(U-1)\) and \(\sigma_b\). The map \(U\mapsto X\) is a bijection from \(\{u\in G:u-1\in G\}\) to \(\{x\in G:x+h\in G\}\), with inverse \((x+h)/x\). In the conic coordinates \(Y=tX\) one has \(X(X+h)=d_bY^2\). The output \(X\) is exactly uniform on its indicated set and the sign is exactly \(\chi_s(X)\chi_s(X+h)\). This derivation holds over prime powers because both the square subgroup and the inverse map are taken over the full residue ring.

Conditional on proposing a unit \(t\), the acceptance probability is \(\prod_{\ell\mid N}(\ell-2)/(\ell-1)\). Equivalently draw \(t\) uniformly over all residues and require both unit gates. This accepts with probability \(\prod_{\ell\mid N}(\ell-2)/\ell\). For \(r\) distinct prime factors, their increasing order gives \(\ell_i\ge2i+1\), and hence this probability is at least \(\prod_{i=1}^r(2i-1)/(2i+1)=1/(2r+1)\). Every operation is modular arithmetic or a gcd on polynomial written lengths. A proper gcd can be returned early. The stated law uses the reference rejection procedure that continues past such a gcd.

The sign mean conditional on passing the gates is
\[
 \prod_{\ell\mid s}\frac{-1}{\ell-2} .
\]
Each selected local factor is the mean of the quadratic character on \(\mathbb F_\ell^*\setminus\{1\}\), as every allowed residue has the same number of lifts. A unit change of \(h\) only rescales the position. In particular \((X/h,\sigma_b)\) has the same law for every unit \(h\). The unit-pair sampler uses the original random unit-label source followed by a public rejection and an invertible relabeling of the accepted position.

## Extending the observation to uniform positions

First draw a uniform residue \(R\bmod N\). Let \(g=\gcd(N,R(R+h))\), \(N_0=\gcd(N,g^n)\), and \(A=N/N_0\), where \(n\) is the bit length of \(N\). Thus \(N_0\) contains the entire powers of the primes where at least one endpoint is a nonunit. Keep \(R\) modulo \(N_0\). Run the unit-pair experiment modulo \(A\) using the original table word and bit vector, with fresh draws on each rejection. Stop the retries when the two unit checks hold modulo \(A\), and combine its position with the kept residue by CRT. When \(A=1\), draw the bit vector and take \(X=R\). Return the sign \(\sigma_b\) of the accepted word. This is the pair analogue of the [naming-table repair on nonunits](isolating-one-divisor-in-the-ordered-fourier-bit-test.md#why-the-signed-records-have-a-single-conductor).

For any fixed set of primes selected by the initial draw, the retained positions are uniform on the corresponding nonunit domains. On the other prime powers the conic produces uniform unit pairs. The distribution of the set of primes was originally taken using a uniform \(R\), so averaging over it makes \(X\) exactly uniform modulo \(N\). For each fixed table word, uniform squaring modulo \(A\) makes the conditional law of \(U\) depend only on the local signs at primes dividing \(A\). The acceptance tests and the output position therefore have a joint law depending only on those complementary local signs. The omitted local sign bits stay independent and fair conditional on \(X\), including after rejection and resampling. If an omitted prime divides \(s\), the omitted bit averages the sign to zero. If none does, every selected sign is that of the local product \(X(X+h)\). Consequently
\[
 \mathbb E[\sigma_b\mid X=x]=\chi_s(x)\chi_s(x+h)
\]
at every position. On the unit locus the sign is deterministic given \(X\). At a position where the right side vanishes, it is a fair sign. At most \(2r+1\) expected draws suffice for the conic stage, since it uses a subset of the original primes. All other work is polynomial in \(\log N\) and the written table length, which is polynomial in \(\log N\) for the original setup. A proper gcd can be returned early, using the continuing reference law when stating the identity.

For any fixed bounded public weight \(W(x)\), multiplication by \(W(X)\) gives an unbiased observation of the weighted pair average. The unweighted mean at a unit lag is \((-1)^{\omega(s)}/s\), since the complete local mean at a selected prime \(\ell\) is \(-1/\ell\). This mean is independent of the unit lag and has magnitude of order \(N^{-1/2}\) for a selected prime on balanced semiprimes. The conditional unit-pair mean has the same scale. These observations supply a product sign at the generated pair. They do not supply the two individual signs or a conditional Fourier sample.
