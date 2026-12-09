# Relative sampling of finite Fourier marks on a squared replica lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(m\ge1\), and \(e_N(x)=\exp(2\pi i x/N)\). Use the globally normalized law of two power-\(m\) replicas \(J_1,J_2\bmod n\) at a common unit low \(u\), with weights \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\), where \(F(z)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma z)\). The scalar measured here is \(A=[2(J_1-J_2)]^2\bmod n\). [Local replica law and quadratic Fourier coefficients](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components)

Supply a nonempty finite list of nonnegative functions on \(\mathbb Z/n\), each in the form
\[
             F_i(x)=\sum_k c_{ik} e_n(kx),\qquad H(x)=\sum_i F_i(x).
\]
We take the coefficients to be Gaussian rationals written in binary, with conjugate symmetry, collecting equal addresses modulo \(n\) first. Nonnegativity on the grid is a promise. Let \(S\ge1\) bound the number of listed modes per function and put \(h_0=\sum_i c_{i0}>0\). An omitted coefficient is zero. The requested random label has probabilities
\[
             \Pr(i)=\frac{\mathbb E F_i(A)}{\mathbb E H(A)}.             \tag{1}
\]
This is the label law after the positive mark \(H\), allowing a common rescaling of all input functions. It also applies to an explicit finite test tree whose leaf functions have these supplied expansions.

Set \(B=1+\lceil2\sqrt m\rceil\) and \(T=\max(2m,B^8,(16S)^4)\). If every prime factor of \(n\) exceeds \(T\), (1) has an exact sampler of expected bit cost polynomial in numerical \(m,S,L\) and the written list. This holds for arbitrary \(\omega(n)\), with no sampling cost proportional to \(1/\mathbb E H(A)\). On a general odd input the same conclusion holds when \(H(0)>0\). More generally a lower bound in bits on the reference normalization specified below suffices. In all cases the output is a label.

## Relative coin on a rough modulus

For \(D=p^e\parallel n\), write \(P=n/D\). If \(p>2m\), the local \(A\) is \(P^2 x_D^2\bmod D\), where \(x_D\) has density relative to uniform
\[
 f_D(x)=\sum_{|j|\le m}h_j^2 e_D(jx),\qquad
 h_j=\binom{2m}{m+j}/\binom{2m}{m},\qquad C_m=\sum_j h_j^2\le B .
\]
These variables are independent. The local row sums at these primes are constant. The square law here includes zero and every valuation stratum.

For an address \(k\) put \(Q=n/(k,n)\) and \(\Phi(k)=\mathbb E e_n(kA)\). At any \(D\mid k\) the local expectation equals one. At an active \(D\), CRT gives the sum of the normalized quadratic sums with coefficients \(kP,j\) and weights \(h_j^2\). If \(g=(k,D)\), averaging over lifts gives zero unless \(g\mid j\). In the surviving case the normalized magnitude is \((D/g)^{-1/2}\) by square completion. Thus on the rough input
\[
           |\Phi(k)|\le C_m^{\omega(Q)}/\sqrt Q\le Q^{-3/8}.             \tag{2}
\]
Here \(C_m\le p^{1/8}\) at each active base. Given the factorization of \(Q\), recover the full exponent of each active base in \(n\) by division. The odd quadratic Gauss formula evaluates each surviving term using a Jacobi symbol, an inverse and a root of unity. Summing the \(2m+1\) terms at each of at most \(L\) active bases and multiplying gives \(\Phi(k)\) to \(b\) absolute bits in \(\operatorname{poly}(m,L,b)\) work. This calculation uses the original \(P\) and needs no factorization of the inactive part. [Gauss formula](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components) and [factorization on a frequency-dependent gate](fixed-depth-joint-interval-decisions-of-a-squared-replica-lag.md#the-fourier-coin-after-an-empty-search)

For every \(i\), \(c_{i0}\) is the uniform mean of \(F_i\). Fourier inversion and nonnegativity give \(|c_{ik}|\le c_{i0}\). Drop labels of zero mean. Propose \(i\) with probability \(c_{i0}/h_0\). We construct a coin of mean \(\mathbb EF_i(A)/(2c_{i0})\). If there are no listed nonconstant modes, draw a fair coin. Otherwise select one of the \(M_i\le S\) nonconstant modes uniformly, with address \(k\), and define
\[
    Z=M_i\operatorname{Re}\big[(c_{ik}/c_{i0})\Phi(k)\big],
    \qquad \theta=\frac{2M_i}{\lfloor Q^{3/8}\rfloor}.
\]
Open a gate with rational probability \(\theta\), computable by an integer root. We have \(Q>T\), \(0<\theta\le1\), and \(|Z|/\theta\le1/2\). On closure draw a fair coin. On opening factor \(Q\) and draw a coin of mean \((1+Z/\theta)/2\). Averaging the two branches and all modes gives the claimed mean. The probability is at least \(1/4\) even conditional on the proposed label. Repeat the label proposal on rejection. The accepted weights give (1).

The factorial-block algorithm factors \(Q\) in \(Q^{1/4}\operatorname{poly}(L)\) work. Since \(\theta\le4M_i Q^{-3/8}\), its expected contribution is polynomial per attempt. The ratios of the rational input coefficients have polynomial bit length, and \(\theta^{-1}\le n\). Computing interval enclosures for the phases and refining against independent uniform tapes therefore gives exact coins in polynomial expected bit work. Zero or very small positive constant terms can be handled by exact rational arithmetic in the proposal. [Factorial-block search](sampling-product-congruences-by-prime-size.md)

## Integrating the small components

For general \(n\), find all bases \(p\le T\) by trial division. Write \(n=KR\) with \(K\) the product of their whole powers. Let \(X=A\bmod K\) have its actual marginal, let \(Y=A\bmod R\) have its actual independent marginal, and let \(V\) be uniform modulo \(R\) independent of \(X\). Write \(C(X,y)\) for their canonical CRT combination with second coordinate \(y\). The needed relative reference mass is
\[
        h_*=\mathbb E\,H(C(X,V)),\qquad  h_*/h_0\ \ge 2^{-G}>0.          \tag{3}
\]
Given such a guard \(G\), expected bit work is polynomial also in \(G\). Define \(\widetilde F_i(y)=\mathbb E_XF_i(C(X,y))\). These nonnegative functions still have at most \(S\) modes after collection. For each original term \(c_{ik}\), add
\[
            c_{ik}\,\mathbb E e_K(kR^{-1}X)
             \quad\text{at address }kK^{-1}\bmod R                     \tag{4}
\]
to its transformed expansion. Modulus-one characters are one, and the corresponding inverse or address is omitted. Every small-component factor in (4) is computable to \(b\) absolute bits in polynomial work in \(m,L,b\). For \(D>2m\), distinct row harmonics modulo \(D\) give the same difference-density and Gauss calculation even if the prime base is small. For \(D\le2m\), enumerate at most \(D^3\) local rows and digit pairs with their original weights and cofactor. Normalize by the actual sum of the weights, which has a lower bound \(2^{-4m}\) from a unit row and its two central digits in the cosine normalization. The local sine and cosine arguments and powers admit polynomial precision guards. [Exact component law and small-power evaluation](approximate-quadratic-tests-of-replicas-at-one-common-low.md#constructing-the-record)

The new constant terms \(\tilde c_{i0}\) sum to \(h_*\), and \(|\tilde c_{iv}|\le\tilde c_{i0}\) by positivity. Replacing \(F_i\) with \(\widetilde F_i\) and \(n\) with \(R\) in the proposal and relative coin now gives (1). At \(D\parallel R\) the physical residue of \(Y\) remains \((n/D)^2x_D^2\). Accordingly the quadratic coefficient in its local characteristic at \(v\) is \(v K^2(R/D)\) modulo \(D\), leaving the order \(Q=R/(v,R)\) and (2) in force. When \(R=1\), return the label directly from the transformed constant terms.

Here the transformed coefficients are computable complex numbers, with nonnegative real constant terms. Divide the entire input by \(h_0\) for the precision accounting, so the new reference total is at least \(2^{-G}\) and each original \(|c_{ik}|\le1\). Formula (4) can be evaluated to any requested absolute accuracy with polynomially many guard bits. Propose labels by comparing a uniform tape with cumulative ratios of transformed constant terms. The total denominator has the single bound (3), even if some individual terms are zero. Certified refinements resolve this choice almost surely, with probability \(O(N_{\rm lab}2^{-b})\) of ambiguity at \(b\) absolute bits on the cumulative ratios for \(N_{\rm lab}\) labels. For the selected \(i\), enumerate the distinct transformed nonzero *addresses* from (4), retaining even a vanishing coefficient at such an address. The denominator \(\tilde c_{i0}\) is strictly positive almost surely under this proposal. Refining its enclosure until relative division is possible costs only polynomially many bits in \(G,L,m\), the input lengths, the requested precision, and \(\log^+(1/\tilde c_{i0})\). To average this last cost, write \(p_i=\tilde c_{i0}/h_*\). Then
\[
 \Pr_{i\sim p}\{\log_2(1/p_i)>\log_2 N_{\rm lab}+t\}\le2^{-t}
 \qquad(t\ge0).
\]
Together with (3) this bounds every fixed polynomial precision moment. The characteristic computation, acceptance floor and rare factorization charge remain valid for every proposed label. Hence the entire sampler has the stated expected invoice without a separate lower bound at each leaf.

For an automatic guard, at every known \(D\) and every fixed unit row the probability that the two independent digits coincide is the sum of the squared row probabilities, at least \(1/D\). This lower bound survives the global row tilt. Independence across whole powers gives \(\Pr(X=0)\ge1/K\). Thus the reference in (3) assigns the residue zero probability at least \(1/n\), proving \(h_*/h_0\ge H(0)/(nh_0)\) whenever \(H(0)>0\). The value \(H(0)=\sum_{i,k}c_{ik}\) is rational and exactly computable, so this guard has polynomial bit length and polynomial numerical \(G\) in the ordinary rational input size. It remains valid if the absolute mark is uniformly scaled down. Other supplied lower bounds in (3) work as well. A mark supported only on impossible small-component residues can have reference mass zero, in which case the normalized label law is undefined. The finite-spectrum relative coin and small-component integration were developed in joint discussion.
