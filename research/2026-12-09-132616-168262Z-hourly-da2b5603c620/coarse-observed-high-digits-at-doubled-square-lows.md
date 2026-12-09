# Factoring from coarse observed high digits at doubled square lows

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m=n^3L\), supplied in binary. The centered scalar \(U\bmod n^2\) has weights proportional to \(\left|\sum_{z^2=1\bmod n^2}\exp(2\pi i U z/n^2)\right|^2\). At a written unit square low \(s\bmod n\), take \(m\) independent copies of the observable \(V=[U^2]_{n^2}\) conditional on \([V]_n=s\), and condition their high digits \(\lfloor V/n\rfloor\) to agree. Write \(y_*(s)\in[0,n)\) for the unique mode of that common high digit. Here \([a]_d\) is the least nonnegative residue modulo \(d\).

A query at \(s\) returns an integer estimate of \(y_*(s)\) within circular distance \(W\), where \(1\le W\le n\) is a public integer. For instance, the index of the ordinary width-\(W\) bin of a fresh conditional observation supplies such an estimate with probability greater than \(0.99\), by taking the left endpoint of that bin. The final bin may be shorter. At every good low we allow success probability \(2/3\) with fresh randomness. The two receivers below concern errors in this **observed high digit**.

* On all inputs, two chosen square lows per attempt suffice to split \(n\) with constant probability and \(O((1+W/n^{1/4})\operatorname{poly}(L))\) bit work beyond the queries.
* For fixed \(R\) and \(0<\epsilon<1/2\), if \(\omega(n)\le R\) and \(W\le n^{1/2-\epsilon}\), a constant number of query pairs and \(\operatorname{poly}_{R,\epsilon}(L)\) work suffice per attempt. This includes distinct-prime semiprimes of any prime ratio and allows arbitrary prime exponents.

Both split statements assume at least two distinct primes. Remove powers of two, test primes and perfect powers directly, and recurse on verified factors to get complete factoring when the channel is available with the corresponding parameters at each residual modulus. A constant expected number of independent attempts suffices per split. Costs for supplying the readings are additional. The argument was developed jointly with ROOT. [Exact doubled-low mode reduction and the converse with supplied factors](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

## A noisy multiple read directly from the observable

Choose a uniform unit \(u\bmod n\) and put \(u'=[2u]_n\), \(s=[u^2]_n\), \(s'=[4s]_n\). Uniform units can be sampled by gcd rejection in polynomial expected bit work, since \(n/\varphi(n)\le 1+\omega(n)\). Denote the modal scalar lifts at the chosen representatives by \(U,U'\bmod n^2\). Multiplication by roots of one gives the same observable law at any representative of the prescribed square low. For every whole \(D=p^e\parallel n\), with \(P=n/D\), the local mode identity is
\[
 2P^{-2}U=r_D(u)\pmod {D^2},
 \quad r_D(u)=\text{least signed residue of }2P^{-2}u\bmod D .
\]
It follows by choosing the lift nearest zero in the local cosine weight. The loss in log weight to another local site is at least \(\pi^2/D^3\). This gives total conditional nonmodal probability at most \((n-1)e^{-\pi^2 L}\). [Local mode, gap and square-low symmetry](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

For \(H=(U'-2U)/n\), division of the mode congruences gives \(2P^{-1}H=c_D\bmod D\), where \(c_D=(r_D(u')-2r_D(u))/D\in\{-1,0,1\}\). Squaring \(U'=2U+nH\) modulo \(n^2\) now gives
\[
 B=y_*(s')-4y_*(s)-\lfloor4s/n\rfloor
       \equiv 4uH\equiv 2uP c_D\pmod D \quad(D\parallel n).
 \tag{1}
\]
The first congruence \(B\equiv4uH\) holds modulo \(n\), since \([U'^2]_{n^2}-4[U^2]_{n^2}\equiv4n uH\bmod n^2\) and \(s'-4s=-n\lfloor4s/n\rfloor\). Thus \(g=\gcd(B,n)\) is exactly the product of the \(D\)'s with zero carry. Substitution of the two reported integers gives \(\widehat B\) within \(5W\) of \(B\) modulo \(n\) whenever both reports are accurate.

For uniform units the CRT carry events are independent. Define \(\chi_4(t)=1\) for \(t=1\bmod4\) and \(-1\) for \(t=3\bmod4\). The local zero probability is
\[
 \Pr(c_D=0)
 =\frac{2\lfloor D/4\rfloor-2\lfloor (D/p)/4\rfloor}{\varphi(D)}
 =\frac12+\frac{\chi_4(D)-\chi_4(D/p)}{2\varphi(D)}.
 \tag{2}
\]
Indeed \(r_D(u)\) is uniform on the unit residues and zero carry means \(|r_D(u)|\le\lfloor D/4\rfloor\). Trial divide through \(200L\) first, returning a verified split if successful on a non-prime-power input. Each remaining bit has bias at most \(1/\varphi(D)\le2/D\), so coupling independently to fair bits gives total variation at most \(2\omega(n)/(200L)\le1/100\). In particular each local choice has probability at least \(1/3\).

## Listing corrections on all inputs

For fair bits, complementing the subset interchanges \(g\) and \(n/g\). Hence \(\Pr(\sqrt n\le g<n)\ge1/2-2^{-\omega(n)}\ge1/4\) on the inputs requiring a split. By (2) the real probability is at least \(1/4-1/100\). If a pair is accurate and \(g\) is in this range, some integer in \([\widehat B-5W,\widehat B+5W]\) has gcd exactly \(g\) with \(n\).

For clarity, partition this interval into integer tiles of radius \(X=\lfloor n^{1/4}/16\rfloor\), treating bounded \(n\) directly. For a tile centered at \(a\), put \(t=L+2,\ d=2t\). Form the coefficient vectors after substituting \(Xx\) into
\[
 n^{t-i}(x+a)^i\ (0\le i<t),\qquad x^j(x+a)^t\ (0\le j<t).
\]
Their lattice has determinant \(n^{t(t+1)/2}X^{d(d-1)/2}\) by the distinct leading degrees. LLL gives a nonzero integer combination \(G(Xx)\) whose Euclidean coefficient norm is at most \(2^{(d-1)/4}\) times the \(d\)-th root of that determinant. If \(|x_0|\le X\) and \(g\mid a+x_0\) with \(g\mid n,\ g\ge\sqrt n\), then \(g^t\mid G(x_0)\), while
\[
 |G(x_0)|/g^t
 \le\sqrt d\,2^{(d-1)/4} n^{(t+1)/4}X^{t-1/2}/g^t
 \le\sqrt d\,2^{(d-1)/4}16^{-t+1/2} n^{1/8}<1 .
\]
Thus all the needed \(x_0\)'s are integer roots of \(G\). List them by univariate rational polynomial factorization and check the gcds of \(a+x_0\) with \(n\). Only verified proper divisors are accepted. Matrix dimension, coefficient bit lengths and root listing cost are polynomial in \(L\), taking canonical residues for \(\widehat B\). The tile count gives the stated work. [Linear small-root lattice at the boundary](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

## Several pairs for larger errors

Choose a fixed rational \(0<\gamma<\epsilon\), an integer \(k>1/(2\gamma)\) with \(k\ge2\), and \(k\) independent unit representatives. In the proof take \(D\) to be the smallest whole prime power of \(n\), so \(D\le\sqrt n\), and put \(g=n/D\). The favorable event for a pair is that just \(D\) has nonzero carry. By (2) it has probability at least \(3^{-R}\). On this event \(B=gJ\bmod n\), and (1) gives \(J=2u c_D\bmod D\). Conditional on the event each residue has probability at most \(6/\varphi(D)\le12/D\). Indeed a prescribed \(J\) permits at most two unit residues \(u\bmod D\), the active choice at \(D\) has probability at least \(1/3\), and the other components are independent. Conditional on all \(k\) favorable events the \(J_i\) remain independent.

Use the single public scale \(P_0=\lceil\sqrt n\rceil\) and the dyadic number \(\eta=16\cdot2^{-\lfloor\gamma\lfloor\log_2 n\rfloor\rfloor}\), so \(16n^{-\gamma}\le\eta\le64n^{-\gamma}\). Reduce the rational lattice
\[
 \left\{\left(\frac{a}{P_0},
 \frac{a\widehat B_1/n-b_1}{\eta},\ldots,
 \frac{a\widehat B_k/n-b_k}{\eta}\right):a,b_i\in\mathbb Z\right\}
 \tag{3}
\]
by clearing denominators, applying LLL and restoring the scale. On a favorable accurate batch \(a=D\) gives length at most \(\sqrt{k+1}\), since \(D B_i/n\) is integral and \(5D W/n\le\eta\), allowing changes by integer multiples of \(n\) in the error. The first reduced vector has length at most \(C_k=2^{k/2}\sqrt{k+1}\). At sufficiently large \(n\), \(C_k\eta<1\) rules out \(a=0\), and \(|a|\le C_k P_0<n\). For every such short vector,
\[
 \|aJ_i/D\|_{\mathbb R/\mathbb Z}\le C_k\eta+5 C_k P_0W/n\le2C_k\eta .
\]
A nonunit \(a\bmod n\) gives a proper factor immediately. For a unit \(a\), multiplication permutes residues modulo \(D\), including at repeated prime powers. A union bound over at most \(D\) unit residues of \(a\bmod D\) shows that, conditional on favorable events, the probability of even one unit residue satisfying these necessary inequalities is at most
\[
 D\,[12(4C_k\eta+1/D)]^k=o(1).
\]
In fact \(D\eta^k=O_k(n^{1/2-k\gamma})=o(1)\) and \(D^{1-k}=o(1)\) after the small-prime pretest. This bound concerns the true \(J_i\)'s and holds without conditioning on the channel's accuracy or assuming independent errors in the \(\widehat B_i\)'s. Outside the exceptional arithmetic event **every** accurate batch forces the first vector in (3) to give a verified divisor. The rank and the number of queried lows are constant for fixed \(R,\epsilon\), and the basis has polynomial bit length. This simultaneous approximation argument also occurs for a different experiment with passive binomial counts. [Lattice and conditional atom test](passive-carry-counts-and-simultaneous-noisy-multiples.md)

## Channel failures and work

Both algorithms allow arbitrary answers on a set of bad unit square lows at each modulus. Uniform \(u\) gives uniformly distributed \(s\) among the unit squares, and \(s\mapsto4s\) permutes them. For one pair the chance of hitting a bad low is at most twice their fraction \(\beta\). In the first receiver \(\beta\le1/32\) suffices. The favorable arithmetic probability after this loss is positive, and, conditional on the chosen good lows, two fresh answers are both accurate with probability at least \((2/3)^2\).

For the second receiver the favorable arithmetic batch on which no false unit residue survives has probability at least \(\tfrac34\,3^{-Rk}\) for sufficiently large inputs. The unconditional probability of hitting any bad low is at most \(2k\beta\), so \(\beta\le3^{-Rk}/(16k)\) suffices. Conditional on a batch of good lows, fresh independent responses are simultaneously accurate with probability at least \((2/3)^{2k}\). Alternatively, for a jointly generated batch with arbitrarily correlated errors, an unconditional probability at most \(3^{-Rk}/8\) of any inaccurate report suffices by subtraction alone. These are explicit accuracy requirements on the coupled queries \(s,4s\). The runtime premise must cover the queried bad lows as well. Constants may depend on fixed \(R,\epsilon\), and bounded input exceptions can be handled by trial division. Supplied factors give the two modal readings by local rounding and CRT, or exact samples of the concentrated observable as in the doubled-low source.
