# One fixed half-integral weight coefficient and the native class annihilator

LOCAL symbolic discussion. A coefficient of one fixed holomorphic modular form supplies a maximal odd-class annihilator for every odd input. This is a reduction to an isolated coefficient, not a quarter-cost algorithm for acquiring that coefficient. No experiments, Git changes or publication are involved.

Fix an even primitive quartic character chi modulo 16 with chi squared equal to chi_8. Let F be the cusp-zero Eisenstein series F_(3/2)(Gamma_0(16),chi) in Definition 4 of Bhand, Shankhadhar and Singh, [arXiv:2011.07796v3](https://arxiv.org/pdf/2011.07796), printed pages 17–18. Write F(z)=sum_(n>=1) a_n exp(2 pi i n z), with their branch convention for powers of i. Their Theorem 4.2 gives the coefficients in terms of a primitive Dirichlet L-value and a finite square-divisor factor. Since chi squared is nonprincipal, this is the holomorphic weight-3/2 series, rather than its weight-1/2 mock lift.

For odd n, set nu_n=chi*chi_4^((n+1)/2), epsilon_n=1 for n=1 mod4 and i for n=3 mod4, and

    xi_n = nu_n(n) epsilon_n tau(nu_n)/4.

The character, its 16-term Gauss sum, and xi_n depend only on n modulo16. In particular |xi_n|=1 and this phase is computable in a fixed number field at polynomial bit cost. The Gaussian coordinates w_m are those of the reviewed [written-order formula](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md), 12359 bytes, SHA256 b503da1f8a8ac15f3d068f490d4b4cc1d89dc690793ac15ddf5b9f5821fb826d, choosing its even quartic character to be chi.

The exact identity is

    a_n = 2 i^(5/2) xi_n T_n,
    T_n = sum_(d^2|n) w_(n/d^2) in Z[i].                       (1)

The sum in (1) is an identity, not an input divisor list. It holds at every odd n, with arbitrary prime multiplicities. In particular it does not require the factorization or squarefree kernel of n to specify the coefficient to be queried.

## Derivation, including the square factors

Write n=n_0 f^2, n_0 squarefree, in the proof only. In Theorem 4.2 the parameter j=(1-2k)/2 equals -1 at k=3/2. The primitive character omega_n is therefore induced by chi(a)(-n/a), and equals the native odd character kappa_(n_0). The auxiliary primitive character omega^1 is chi_8. The theorem and Definition 4 give

    a_n = (4 sqrt(2) pi i^(3/2)/8) sqrt(n)
          L(1,kappa_(n_0)) beta_n / L(2,chi_8),
    beta_n = sum_(ab|f) mu(a) kappa_(n_0)(a) chi_8(b)/(ab).     (2)

Primitivity here matters: kappa_(n_0) is not the character with all square-part primes deleted. Those primes enter beta_n instead. The level is the fixed integer16; it is not the input n.

For any odd prime p put A=chi_8(p)p and z=chi_8(p)kappa_(n_0)(p). The latter is zero when p divides n_0. If p^j exactly divides f, its factor in chi_8(f) f beta_n is

    A^j sum_(a+b<=j) mu(p^a) kappa_(n_0)(p)^a
                              chi_8(p)^b/p^(a+b)
       = sum_(r=0)^j A^r - z sum_(r=0)^(j-1) A^r.             (3)

For z=0 this is the sum of the order factors at p^0,p^2,...,p^(2j). Otherwise z=conjugate(nu_n(p))(p/n_0), and the same expression equals

    A^j + (1-z) sum_(r=0)^(j-1) A^r.

The Euler law in the [square-divisor calculation](/tmp/rumor-power-input-divisor-coordinates-and-two-prime-recovery-discussion.md), 8136/728c18e8, consequently gives

    chi_8(f) f beta_n w_(n_0)
      = sum_(d|f) w_(n_0 d^2) = T_n.                          (4)

The public phases satisfy xi_n=chi_8(f) xi_(n_0). Using the defining normalization w_(n_0)=4 sqrt(n_0)L(1,kappa_(n_0))/(i pi xi_(n_0)), equation (4) yields

    sqrt(n)L(1,kappa_(n_0)) beta_n = (i pi xi_n/4) T_n.

Finally L(2,chi_8)=pi^2/(8 sqrt(2)). For example, the generalized Bernoulli number B_(2,chi_8) is2: the character-weighted sums of 1 and a over a=1,3,5,7 vanish, and that of a squared is16. The even-character functional equation then gives the stated L-value. Substituting in (2) proves (1), including its constant and phase.

## Nonvanishing, precision, and the factor receiver

Every factor in (3) is nonzero. If p divides n_0 it is a geometric sum with |A|>=3. Otherwise, for j>=1, its numerator after multiplication by A-1 is

    (A-z)A^j + z-1.

Its first term has magnitude at least (p-1)p^j>2, whereas |z-1|<=2. The j=0 factor is1. Thus T_n is a nonzero Gaussian multiple of w_(n_0), and

    |T_n|^2 is a positive integer multiple of 2 h(D_(n_0)).   (5)

Here D_(n_0) is the maximal order of the native cyclic quartic field, the same field as for n. This is the nonzero square-class coefficient used in the [auxiliary projection source](/tmp/auxiliary-prime-twists-and-square-class-projections-of-quartic-divisor-sums-discussion.md), 7893/afd8b906; equation (1) supplies it directly from one coefficient, without that source's Walsh enumeration.

The bounds |w_m|<=C sqrt(m) log(2m) and sum_(1<=d<=f)d^(-1)<=1+log(f) give |T_n|<=C sqrt(n) log^2(2n). Its coordinates and squared norm have O(log n) bits. A certified absolute approximation to a_n of error at most1/8, together with O(log n) guard bits for multiplication by the fixed unit phase, recovers T_n by nearest-Gaussian-integer rounding. The required oracle accuracy is absolute; no exponentially small relative normalization is hidden.

Take the odd part of |T_n|^2 and apply the already reviewed maximal-order principality receiver on the original written order. It kills the entire maximal odd image. A strict maximal match returns a nontrivial square divisor; an ordinary match supplies the native sign readout. The [dyadic original-order source](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md), 23751/7b32f534, prices this step without assuming a maximal-order basis or a factorization of the conductor. Primality and perfect-power tests are performed first. Verified recursive splitting uses polynomially many coefficient queries at indices dividing the original input, all of O(log N) bits. Accordingly a uniform isolated-coefficient supplier of cost L_n[1/4,O(1)] would give the requested all-input factorization bound. Such a supplier has not been acquired here.

For comparison, (1) has a straightforward numerical-in-n evaluator. Enumerate d<=sqrt(n), retain d^2|n, and recover each w_(n/d^2) from the finite cotangent formula in the written-order source with certified rounding. Its work is O(n polylog n), since sum_(d>=1)n/d^2=O(n); this requires no factorization oracle. It is not the requested bound.

## Why the inspected fast-series results do not yet close the step

Inam and Wiese's [fast half-integral weight bases](https://arxiv.org/pdf/2010.11239), section3, work with power series to a numerical truncation degree D at level4. Their cost retains D. This is not a theorem acquiring one distant coefficient from its binary index, and this note does not silently transfer their level4 bases to the level16 character above.

Cohen's [L-value survey](https://arxiv.org/pdf/2101.10432), introduction and section7, distinguishes Bernoulli enumeration, functional equations, and half-integral Eisenstein formulas. Its conductor-dependent methods and its quadratic class-number specialization do not supply an all-input quarter-cost evaluation of the present fixed-form coefficient.

The fixed modular-form descriptor and the exact coefficient identity are useful structural information. They do not imply a cheap Fourier-coefficient extraction from point values, a subpower q-expansion truncation, or a prime-index algorithm applicable to an unfactored composite index. Those operations require their own acquisition and precision bounds.
