# Exact mass sampling in unmarked spinor genera

Given a positive definite integral Gram matrix of determinant \(D\) and rank \(r=3\) or \(r\ge5\), one can return a Gram matrix whose integral isometry class is sampled exactly with probability proportional to \(1/|\operatorname{Aut}(L)|\) in the starting spinor genus. A preliminary randomization gives the same exact law in the entire genus. Both algorithms use expected bit work polynomial in the input length. They apply to odd and even integral lattices. The classes and stabilizers here use the full orthogonal group, and the output is a representative of an unmarked class.

The spectral input is Gaëtan Chenevier's theorem on Kneser neighbors. The companion analysis of approximate sampling within a spinor genus uses the convergence of the neighbor walk. The additional steps here are an exact residual correction and a uniform randomization of the spinor genus by a factored integer. The correction uses the earlier rare exhaustive correction for Haar sampling. [Chenevier, *Statistics for Kneser p-neighbors*](https://arxiv.org/pdf/2104.06846) · [Exact correction for products of squares](exact-sampling-of-spinor-kernels-by-products-of-squares.md)

## The class walk

Write \(X\) for the finite set of integral isometry classes in the genus, \(w_x=1/|\operatorname{Aut}(x)|\), and \(S\) for Chenevier's spinor-genus group of the full lattice stabilizer. Fixing the input lattice as origin gives a map \(s:X\to S\). For an odd prime \(q\nmid D\), a uniform embedded \(q\)-neighbor gives a class transition \(P_q(x,y)\). Each edge multiplies the spinor genus by the same \(\delta_q\in S\), and \(S\) has exponent dividing two. Write \(c_q\) for the degree of the walk, equal to the number of isotropic lines of the regular form modulo \(q\). Lemmas 4.1 and 4.2 give the neighbor construction and local isometry. Lemma 5.6 gives equal total mass in every spinor genus. In the inner product \(\langle f,g\rangle=\sum_x w_x f(x)\overline{g(x)}\), the operator \(P_q\) is self-adjoint. The pullbacks of the characters of \(S\) span the functions constant on each spinor fiber and have eigenvalues \(\chi(\delta_q)\). [Chenevier, §§3–6, especially Lemmas 5.6 and 6.2](https://arxiv.org/pdf/2104.06846#page=21)

For a mixing prime \(p\nmid 2D\), the norm of \(P_p\) on the orthogonal complement of those functions is at most
\[
 \rho=\frac{4p}{(p+1)^2}\quad(r\ge5),\qquad
 \rho=\frac{2\sqrt p}{p+1}\quad(r=3).
\]
In rank at least five this is the normalized explicit inequality from Proposition 6.5. In the second proof of Theorem 6.3, strong approximation excludes one-dimensional local constituents on the nonspinor space at each such \(p\). In rank three the same proof applies Jacquet–Langlands and the weight-two Ramanujan bound, giving \(|\lambda(T_p)|\le2\sqrt p\) with \(c_p=p+1\) at every good prime. These bounds give \(\rho<1/2\) for \(p\ge7\) in rank at least five and \(p\ge17\) in rank three. [Chenevier, Proposition 6.5 and the rank-three paragraph in the second proof of Theorem 6.3](https://arxiv.org/pdf/2104.06846#page=27)

One may supply such a prime, or sieve for the first prime \(p\ge17\) coprime to \(D\). This search costs polynomial bit work. For instance \(\binom{2n}{n}\ge 4^n/(2n+1)\) divides \(\operatorname{lcm}(1,\ldots,2n)\), since each summand in the factorial difference for its \(q\)-adic valuation is zero or one. This lcm is at most \((2n)^{\pi(2n)}\). Consequently sieving successive doubled intervals finds more than \(\log_2(2D)+6\) primes in a range of size polynomial in \(1+\log D\), while \(D\) has at most \(\log_2 D\) distinct prime divisors and only six primes are below 17.

For even \(k\), a walk started at \(x\) stays in its spinor fiber at time \(k\). The orthogonal projection onto fiber-constant functions is weighted averaging on each fiber. Let \(\pi_x(y)=w_y/\sum_{s(z)=s(x)}w_z\) in that fiber, and zero outside. Applying the norm bound to the indicator of \(y\) and using \(|f(x)|\le\|f\|/\sqrt{w_x}\) gives
\[
       |P_p^k(x,y)-\pi_x(y)|\le 2^{-k}\sqrt{w_y/w_x}.                 \tag{1}
\]

## A fast exact neighbor step

For an odd prime \(q\nmid D\) of any written size, the primitive zero-shell sampler supplies a uniform nonzero isotropic vector modulo \(q\). Its line is uniform since each line has \(q-1\) generators. Equivalently, diagonalize the regular form over \(\mathbb F_q\), sample the first \(r-1\) coordinates uniformly, and compute the at most two last coordinates by a finite-field square root. Assign the roots distinct slots in a pair, choose one fair slot, and retry on an empty slot or the zero vector. The finite-field quadric has at least \(q^{r-1}/2\) nonzero zeros in the ranks here. For odd rank the count is \(q^{r-1}-1\). For even rank it is \(q^{r-1}\pm(q-1)q^{(r-2)/2}-1\). Hence the trial succeeds with probability at least \(1/4\). Finite-field diagonalization and randomized square roots over a known odd prime cost expected polynomial work in \(r,\log q\). [Exact regular modular norm shells and finite-field counts](regular-modular-norm-shells-without-factoring.md)

Lift a generator to \(u\) in the lattice with \((u,u)=0\bmod q^2\), by one linear correction using the nonzero row \((u,\cdot)\bmod q\). The neighbor is
\[
     \{v\in L:(v,u)=0\bmod q\}+\mathbb Z\,u/q .
\]
Integer kernels and Hermite reduction construct its basis. Gram-LLL reduction after each step bounds the next working Gram matrix as below. Thus ordinary steps, including the steps at binary-size prime divisors used for the full genus, take expected bit work polynomial in \(r,\log q\) and the input length. [Cyclic neighbors and their explicit bases](unfactored-cyclic-lattice-neighbors.md)

## Finite bounds for exact correction

Set
\[
 B=(r+1)D2^{r^2},\qquad V=(2B+1)^{r(r+1)/2},\qquad
 A=|\mathrm{GL}_r(\mathbb F_3)|=\prod_{i=0}^{r-1}(3^r-3^i).
\]
Every class has a Gram-LLL representative with integral entries of absolute value at most \(B\). Indeed, with LLL parameter \(3/4\), the squared orthogonalized lengths satisfy \(s_{i+1}\ge s_i/2\). The Gram determinant of every integral basis prefix is a positive integer. Consequently
\[
  D\ge s_i^{r-i+1}2^{-(r-i)(r-i+1)/2}.
\]
Size reduction and Cauchy–Schwarz give the stated bound on all Gram entries, so \(|X|\le V\).

Reduction modulo 3 injects the finite automorphism group into \(\mathrm{GL}_r(\mathbb F_3)\). A nontrivial finite kernel would contain a prime-order matrix \(I+3^t C\), with \(t\ge1\) and \(C\not\equiv0\bmod3\). In its prime-th power, if the prime is different from 3 the linear term survives modulo \(3^{t+1}\). For prime 3 it survives modulo \(3^{t+2}\). Thus \(|\operatorname{Aut}(x)|\mid A\). In particular
\[
 \sqrt{w_y/w_x}\le\sqrt A,\qquad
 \pi_x(y)\ge (VA)^{-1}\quad\text{when }s(y)=s(x).
\]

Two reduced Gram matrices \(G,H\) can be compared, and all automorphisms counted, by a finite search. The least eigenvalue of \(G\) is at least \((rB)^{1-r}\), since every eigenvalue is at most \(rB\) and \(\det G\ge1\). Each column of an isometry \(U^tGU=H\) has \(G\)-norm squared at most \(B\). All its entries therefore have absolute value at most \(U_0=(2rB)^r\). Enumerate the \(E=(2U_0+1)^{r^2}\) candidate matrices and check integrality, determinant \(\pm1\), and the Gram identity. The bit lengths of \(B,V,A,E\) are polynomial in \(r,\log(2D)\).

## The correction algorithm

Define positive integers and a dyadic probability by
\[
 C=(2+V+A+p^r+E)^{12},\qquad
 b=4+\lceil\log_2 C\rceil,\qquad \delta=2^{-b}.
\]
Take the smallest even \(k\ge b+\lceil\log_2 V\rceil+2\lceil\log_2 A\rceil+3\). All these parameters have polynomial written size, and \(b,k\) themselves are polynomial in \(r,\log(2D),\log p\). Write \(\mu_y=P_p^k(x,y)\). By (1), its absolute discrepancy per class in the fiber is at most \(\delta/(8VA)\). It follows that every class in the fiber occurs at depth exactly \(k\), and \((1-\delta)\mu_y\le\pi_x(y)\) for every class. Both distributions vanish outside the fiber.

With probability \(1-\delta\) return the endpoint of an ordinary \(k\)-step walk. With probability \(\delta\) compute the following correction.

1. Starting at \(x\), build neighbor lists for the classes reached as needed through depth \(k\). Enumerate at most \(p^r\) vectors for each expanded vertex, keeping the isotropic ones whose first nonzero coordinate is one. Construct and reduce their neighbors. Merge isometric matrices by the bounded search above, storing edge multiplicities. The classes can be pooled between levels since their outgoing class multiplicities depend only on the class.
2. Starting from one path at \(x\), propagate integer path counts through the multiplicity lists for \(k\) steps. At the last level let \(n_y\) be the count, so \(\sum_y n_y=c_p^k\). The set of positive counts equals the entire starting spinor fiber. For those classes compute \(a_y=A/|\operatorname{Aut}(y)|\) and \(W=\sum_{n_y>0}a_y\).
3. Draw a class among the positive counts with integer weights
\[
       2^b a_y c_p^k-(2^b-1)W n_y .                                  \tag{2}
\]
They are nonnegative by the discrepancy bound and sum to \(Wc_p^k\). Return its stored representative. Mixing the two branches assigns each class exactly \(a_y/W\).

Here the rare enumeration uses at most \(V\) distinct classes. Even expanding by levels without caching costs at most \(kVp^r\) neighbor constructions, with at most \(V\) bounded isometry searches per construction. Counting automorphisms takes at most \(VE\) matrix tests. Each integer path count has \(O(1+kr\log p)\) bits, and the additional weight factors in (2) add \(O(b+\log V+\log A)\) bits. All matrix tests, basis operations and count operations have polynomial individual bit cost in the input length and these parameters. Storing or scanning the lists for counts also fits \(C\) times such a polynomial, even using full sequential scans of the class and edge tables. Exact integer sampling uses uniform binary rejection in expected work polynomial in the total-weight bit length per draw, with at most \(V\) weights to scan. Thus the \(\delta\) branch contributes polynomial expected bit work, as does the ordinary branch. The exhaustive time and storage can be exponential on individual runs.

## Randomizing the spinor genus

Let \(T\) be the primes dividing \(2D\), and put \(N_T=8\prod_{q\mid D,\ q\text{ odd}}q\). In the full lattice genus, (3.5) and Remarks 5.10–5.11 of Chenevier give a surjection
\[
       (\mathbb Z/N_T)^\times\longrightarrow S .
\]
Indeed, good local lattice stabilizers contain both determinants and their proper spinor norms contain the units, so this \(T\) is allowed in (3.5). For the full lattice stabilizer the determinant quotient \(S_2\) is trivial by Remark 5.10. For each prime \(q\nmid 2D\) the image of the residue of \(q\) is exactly the spinor shift \(\delta_q\) of one embedded neighbor. [Chenevier, formula (3.5)](https://arxiv.org/pdf/2104.06846#page=12) · [Remarks 5.10–5.11](https://arxiv.org/pdf/2104.06846#page=22)

Use the known multiple \(M=8D\) of \(N_T\). Draw a uniform **factored** \(a\in[1,M]\) by Kalai's algorithm, with exact primality tests, restarting if \(\gcd(a,M)>1\). Each trial has polynomial expected cost. The mean number of trials is \(M/\varphi(M)\le1+\omega(M)\le1+\log_2 M\), by ordering its distinct prime divisors \(p_i\ge i+1\). Therefore the output is uniform in \((\mathbb Z/M)^\times\) with a complete factorization. Its reduction modulo \(N_T\) is uniform on the units, because reduction is a surjection of finite groups. [Kalai, *Generating Random Factored Numbers, Easily*](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf)

Starting from the input lattice, take one neighbor step at every prime in that factorization, repeated with multiplicity. For \(a=1\) take zero steps. Every possible path has spinor shift \(\prod_{q\mid a}\delta_q^{v_q(a)}\), the image of \(a\) under the displayed homomorphism. This proves uniformity on \(S\) before any within-fiber sampling. There are at most \(\log_2 M\) steps and all use the fast ordinary step above. Run the exact correction algorithm from the resulting lattice with fresh randomness. Its conditional class probabilities depend only on the starting fiber, and all fibers have equal mass. The unconditional class probability is consequently \(w_y/\sum_{z\in X}w_z\) as claimed. The algorithm requires neither the factorization of \(D\) nor the labels or orders of the spinor genera.
