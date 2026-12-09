# Exact mass sampling in rank four

Let \(L\) have a positive definite integral Gram matrix of rank four and determinant \(D\). One can sample an unmarked isometry class with probability proportional to \(1/|\operatorname{Aut}(L')|\) in either its starting spinor genus or its whole genus, in expected polynomial bit work. The rank-four input to the exact correction is the following uniform inequality. For every odd prime \(p\nmid D\), let \(P_p\) be the uniform embedded neighbor operator and let \(M^0\) be the orthogonal complement of the functions constant on each spinor genus, with the class mass inner product. Then
\[
                       \|P_p|_{M^0}\|\le 4/\sqrt p .
\]
In particular the norm is below \(1/2\) at every good prime \(p\ge67\). [Exact correction and full-genus randomization](exact-mass-sampling-in-unmarked-spinor-genera.md)

## Proof of the spectral inequality

Take the finite bad primes to be those dividing \(2D\). At each remaining prime the local stabilizer is the full group of a unimodular lattice, and the special orthogonal group is unramified. Chenevier's Theorem 6.4 attaches a common parameter to a simultaneous eigenvector of the good Hecke algebras. For Taïbi's Theorem A.1 add the real place to this finite set. The theorem gives a parameter for the special orthogonal group with matching Satake parameter at **every** prime outside that set. The proof of Theorem 6.4 passes from an orthogonal representation to a constituent on the special orthogonal group and takes its outer orbit. The standard trace used below is constant on this orbit. [Chenevier, Remark 4.6 and Theorem 6.4](https://gaetan.chenevier.perso.math.cnrs.fr/articles/statistics_kneser.pdf#page=25) · [Taïbi, Theorem A.1](https://gaetan.chenevier.perso.math.cnrs.fr/articles/statistics_kneser.pdf#page=39)

For such an eigenvector in \(M^0\), write \(\lambda_p\) for its unnormalized neighbor eigenvalue. The blocks \((n_i,\pi_i,d_i)\) have \(\sum_i n_i d_i=4\). Put \(d=\max_i d_i\). At each good prime the trace formula gives
\[
  \lambda_p=p\sum_i \operatorname{tr}(c(\pi_i)_p)
                    \sum_{j=0}^{d_i-1}p^{(d_i-1)/2-j}.
\]
Blocks with even \(d_i\) are symplectic and hence have even \(n_i\). The following four possibilities exhaust the degree budget. [Chenevier, equation (6.6) and the even-dimensional cases in the first proof of Theorem 6.3](https://gaetan.chenevier.perso.math.cnrs.fr/articles/statistics_kneser.pdf#page=26)

- If \(d=1\), the Jacquet–Shalika bound used immediately after (6.6) gives \(|\operatorname{tr}(c(\pi_i)_p)|\le n_i\sqrt p\). Summation gives \(|\lambda_p|\le4p^{3/2}\).
- If \(d=2\), one block with \(n_i=d_i=2\) exhausts the budget. Its archimedean parameter has exponents \(\pm1/2\) and comes from a weight-two holomorphic cusp form. The weight-two Ramanujan bound gives \(|\lambda_p|\le 2p(\sqrt p+1/\sqrt p)\le4p^{3/2}\).
- If \(d=3\), there are two blocks of dimension one, with multiplicities three and one. Their unramified character values \(u,v\) lie in \(\{1,-1\}\). The local standard eigenvalues are \(up,u,u/p,v\). Their determinant \(uv\) is \(+1\) at a split prime and \(-1\) at a nonsplit prime. Thus the parameter is \(u\Delta\), with \(\Delta\) the parameter of the trivial representation for the corresponding local form. Lemma 4.8 identifies the unique spherical irreducible subquotient at either sign as a character. The local spin group therefore fixes the eigenvector. The local quadratic space is isotropic at a good prime, so Lemma 3.4 gives invariance under the adelic spin group. This excludes the eigenvector from \(M^0\). [Chenevier, Satake determinant and Lemmas 4.7–4.8](https://gaetan.chenevier.perso.math.cnrs.fr/articles/statistics_kneser.pdf#page=16)
- If \(d=4\), the block would have \(n_i=1\), contradicting the even dimension required for a symplectic block.

The number of isotropic lines is \((p+1)^2\) for the split four-dimensional form and \(p^2+1\) for the nonsplit form. Dividing by this degree and using simultaneous self-adjoint diagonalization proves the inequality. Sieve for a good prime beginning at 67. Only the fixed number of primes below the search threshold changes in the companion's search bound. Its even walk, exact residual weights, and full-genus component draw now apply in rank four with the same expected polynomial bit bound. [Chenevier, formula (1.4)](https://gaetan.chenevier.perso.math.cnrs.fr/articles/statistics_kneser.pdf#page=4) · [Exact mass sampler](exact-mass-sampling-in-unmarked-spinor-genera.md)
