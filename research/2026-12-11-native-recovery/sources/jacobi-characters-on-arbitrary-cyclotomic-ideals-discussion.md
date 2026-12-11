# Jacobi characters on arbitrary cyclotomic ideals and the weight of a deleted point

Let \(m\) be an odd prime, \(K=\mathbb Q(\zeta_m)\), \(O=\mathbb Z[\zeta_m]\), and \(\lambda=1-\zeta_m\). Supply a nonzero integral ideal \(I\) prime to \(m\) by a lattice basis, and put \(A=[O:I]\). The signed Jacobi Hecke character at \(I\) is computable deterministically in time polynomial in the numerical \(m\) and the input bit length. The restriction of the \(m\)-th power residue symbol modulo \(I\) to arbitrary rational integers is computable in the same expected polynomial bit cost, including the numerator's bits. The latter computation is deterministic for a numerator with a supplied factorization prime to \(mA\). Both operations allow different residue degrees, different primes over one rational prime, and arbitrary ideal multiplicities. The supplied linear orientation for split conductors is a special case. [Split-orientation companion](/tmp/rumor-composite-jacobi-products-with-supplied-orientation-discussion.md)

## The polarized ideal

Write \(\sigma_t(\zeta_m)=\zeta_m^t\). For every prime ideal \(P\nmid m\) let \(Q=\mathrm NP\), and define \(\chi_P(x)\in\mu_m\) by reduction to \(x^{(Q-1)/m}\) in its full residue field. For \(m\nmid ab(a+b)\) write \(J_{a,b}(P)=\sum_{x\ne0,1}\chi_P(x)^{-a}\chi_P(1-x)^{-b}\). The evaluation to be computed is
\[
 \Psi_{a,b}(I)=\prod_{P^e\parallel I}(-J_{a,b}(P))^e .
\]
The sign at each prime is part of the multiplicative normalization. Adleman, Pomerance and Rumely give Stickelberger's formula with exactly this inverse-character convention and no restriction on the residue degree. By ideal multiplication it gives
\[
 (\Psi_{a,b}(I))=T_{a,b}(I)=\prod_{t=1}^{m-1}\sigma_t^{-1}(I)^{\epsilon_t},\qquad
 \epsilon_t=\lfloor(a+b)t/m\rfloor-\lfloor at/m\rfloor-\lfloor bt/m\rfloor .
\]
Here \(\epsilon_t\in\{0,1\}\) and \(\epsilon_t+\epsilon_{m-t}=1\). Thus \(T\overline T=AO\), by the ideal norm identity \(\prod_{\sigma\in\mathrm{Gal}(K/\mathbb Q)}\sigma(I)=AO\). A prime of residue degree \(f\) contributes the same orbit prime \(f\) times in the latter product. Character orthogonality gives \(J_{a,b}(P)\overline{J_{a,b}(P)}=Q\). Modulo \(\lambda^2\), expansion of each summand gives its constant and linear terms. The discrete exponents of \(\chi_P(x)\) over \(x\ne0,1\) sum to zero modulo \(m\), since every character value occurs \((Q-1)/m\) times before deleting 1 and \(m\) is odd. The substitution \(x\mapsto1-x\) gives the same cancellation for the other character. Consequently \(J_{a,b}(P)\equiv Q-2\equiv-1\pmod{\lambda^2}\). [Adleman–Pomerance–Rumely, §3, Proposition 5](https://math.dartmouth.edu/~carlp/PDF/paper37.pdf#page=10)

Construct \(T\) by integer normal forms. Its index is \(A^{(m-1)/2}\), so partial products also have polynomial bit length. Apply the polarized principal-ideal algorithm to \((T,A)\). Among the associates of its returned generator with the same polarization, exactly one is 1 modulo \(\lambda^2\). Indeed the quotient has all conjugates of absolute value one and is an algebraic unit, hence is a root of unity. The \(2m\) roots \(\pm\zeta_m^j\) are distinguished first by sign modulo \(\lambda\), then by \(j\) modulo \(\lambda^2\). This computes \(\Psi\). If \(F\) is a supplied monic divisor of \(\Phi_m\bmod N\) for \((m,N)=1\), the ideal \((N,F(\zeta_m))\) is already a valid input of norm \(N^{\deg F}\), even when the factors of \(F\) over different primes have different degrees. Taking \(I=(N)\) gives just \((N/m)N^{(m-1)/2}\), with the Legendre symbol fixing the primary sign. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

## A rational numerator without its factorization

For \((c,A)=1\) let \(\rho_I(c)=\prod_{P^e\parallel I}\chi_P(c)^e\). It is a Dirichlet character modulo \(A\) of order dividing \(m\). For rational numerators, only primes of residue degree one can act nontrivially, since otherwise \(m\nmid p-1\) for their rational residue characteristic \(p\). The construction does not have to identify these primes.

First take a known rational prime \(l\nmid mA\). Locally fix a nontrivial additive character \(\psi_P\) of the residue field and put \(g_{i,P}=-\sum_{x\ne0}\chi_P(x)^{-i}\psi_P(x)\) for \(i\ne0\pmod m\), with \(g_{0,P}=1\). The usual Gauss multiplication identity, obtained by grouping pairs by their sum, gives the following factor-free aggregate cocycle:
\[
 C(i,j)=\prod_{P^e\parallel I}(g_{i,P}g_{j,P}/g_{i+j,P})^e=
 \begin{cases}
 1 & ij=0\pmod m,\\
 A & i,j\ne0,\quad i+j=0\pmod m,\\
 \Psi_{i,j}(I)&\text{otherwise}.
 \end{cases}
\]
In the inverse-pair case \(\chi_P(-1)=1\). Indices on the \(g\)'s are modulo \(m\). Define \(U_n=\prod_{P^e\parallel I}(g_{1,P}^n/g_{n,P})^e\) and start with \(U_1=1\). The recursion \(U_{s+t}=U_sU_t C(s,t)\) computes \(U_l\bmod lO\) by a binary addition chain, with \(O(\log l)\) queries and ring multiplications. In the cyclotomic extension containing the additive character values, Frobenius modulo \(l\) sends \(\psi_P(x)\) to \(\psi_P(lx)\). Substitution of \(lx\) in the sum gives
\[
        g_{1,P}^{\,l}\equiv\chi_P(l)^{l}g_{l,P}\pmod l .
\]
Signs agree also when \(l=2\). Each \(g_{l,P}\) is invertible modulo \(l\) by its inverse-pair formula. Contracting the congruence to \(O\) gives \(U_l\equiv\rho_I(l)^l\pmod{lO}\). The \(m\) roots of unity have distinct reductions, so testing them and inverting \(l\bmod m\) returns \(\rho_I(l)\). Multiplication handles factored rational integers supported away from \(mA\), including their signs since \(\rho_I(-1)=1\).

For a general unit \(c\) modulo \(A>1\), draw a uniform unit \(u\bmod A\) by gcd rejection, then a uniform integer in a dyadic band \((X,2X]\) congruent to \(cu^m\bmod A\). Restart with a fresh \(u\) if it fails deterministic primality testing. Choose \(X>(2mA)^{C_0}\) within a constant factor of this bound for a sufficiently large effective absolute constant \(C_0\). Every accepted prime \(l\) satisfies \(\rho_I(l)=\rho_I(c)\). To price acceptance, apply the effective abelian Chebotarev theorem to \(\mathbb Q(\zeta_A)/\mathbb Q\), taking the whole group as the abelian subgroup. The base has degree one and the maximal character conductor is at most \(A\). In a non-adverse reduced class the dyadic count is \(\gg X/(\varphi(A)\log X)\). This follows by subtracting the cumulative estimates at both endpoints with sufficiently small relative errors. The possible exceptional term has favorable sign there and its cumulative size is \(O(X/\log X)\) before dividing by \(\varphi(A)\). If an exceptional real character occurs it is nontrivial, since \(\zeta_{\mathbb Q}\) has no such zero. Its value on \(cu^m\) is equally likely to be either sign because \(m\) is odd. Hence at least half of random classes are non-adverse. Conditional on such a class the prime probability is \(\gg 1/\log X\), on dividing by the number of progression slots. Uniform unit sampling costs \(O(1+\log A)\) proposals by the elementary Euler product bound. This proves the claimed Las Vegas cost without recognizing the exceptional character. For \(A=1\) the character is trivial. [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

## Translating a sum and deleting a point

For a rational unit \(c\), replacing \(1-x\) in each local sum by \(c-x\) and omitting \(0,c\) multiplies its value by \(\chi_P(c)^{-(a+b)}\). The signed product over \(I\) is therefore the single twisted Hecke evaluation \(\Psi_{a,b}(I)\rho_I(c)^{-(a+b)}\). The twist is the finite Kummer character in the ideal argument. At primes dividing \(cm\) the displayed unit formula requires a separate local convention.

For a squarefree ideal \(I\), the raw complete sum over the product ring \(O/I\), with the product characters extended by zero on nonunits, is \((-1)^{\omega(I)}\Psi_{a,b}(I)\). Removing one global residue \(x=c\) subtracts exactly \(\rho_I(c)^{-a}\rho_I(1-c)^{-b}\), interpreted as zero when \(\gcd(c(1-c),A)>1\). Thus the ordinary deleted sum is priced whenever the parity of the number of local fields is given, as on the original split semiprime. Its two computed terms have different multiplicative laws from their difference. For example, on the unit ideal the difference of these two normalized characters vanishes, whereas each Hecke character equals one there. A genuine prime-power ideal's Hecke evaluation counts its local Jacobi factor with that exponent. It need not be a raw character sum over its nonreduced quotient ring.

A different local prescription removes \(c\) at every residue field before multiplying. Even its local factors can leave the Jacobi polarization. For instance take \(m=3\), any fixed integer \(c\ne0,1\), and rational primes \(p\equiv2\pmod3\) prime to \(c(c-1)\). Then \((p)\) has residue degree two, its normalized Jacobi value is \(-p\) by the polarized ideal and the primary congruence, and all rational nonzero point weights equal one. Its raw deleted local value is \(p-1\). On rational principal ideals the absolute value of an algebraic Hecke character is a fixed power of \(p\) away from its conductor, which excludes this infinite set of local values for any single algebraic Hecke character. Neither subtraction operation gives a separation of input prime factors by itself.
