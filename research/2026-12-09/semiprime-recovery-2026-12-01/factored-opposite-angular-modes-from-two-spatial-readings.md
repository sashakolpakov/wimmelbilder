# Factored opposite angular modes from two spatial readings

Two spatial readings at angular frequencies \(+D\) and \(-D\) can supply the complete prime factorizations of both \(D-N\) and \(D+N\). On balanced semiprimes the event below has probability \(\gg(\log N)^{-3}\) in the original two-reading experiment. One can sample its exact conditional law in expected polynomial bit time. The factorizations also permit fresh independent spatial readings at either sign in polynomial expected bit time for **every** retained record.

The counting and sampling arguments run in opposite directions. To count successes, fix the two prime spatial labels and vary \(D\) in a progression. To generate a success, first draw two integers with their factorizations and solve one linear congruence for the spatial labels. Each qualifying record has precisely one preimage.

## The experiment and the event

Put \(T=\lceil\sqrt N\rceil\), and take an integer height \(T/3\le H\le T\). The balanced case is \(N=pq\), with odd primes \(p<q<2p\), and uses \(J=1\). This height range includes the dyadic height \(H\le p<2H\) for sufficiently large \(N\), and \(H=T\) is a public choice throughout. For a general odd composite take \(n=\lceil\log_2(2N)\rceil\), \(J=n^2\), and first trial divide through \(100J\), returning any proper factor found. We prove the general assertion on inputs remaining after this step. All estimates below are for sufficiently large \(N\).

Set \(X=3JN\). Initially draw \(D\) uniformly from \([X,2X)\cap\mathbb Z\) and two independent spatial and angular Fourier pairs at height \(H\). Condition jointly on both angular labels being nonzero multiples of \(D\). Write \(t_i=k_i/D\) for their signed quotients. In this conditioned experiment the unnormalized mass of an ordered tuple is \(w_{h_1,Dt_1}w_{h_2,Dt_2}\), where for \(k\ne0\)
\[
 w_{h,k}=\frac{A(h/H)^2}{\pi^2k^2}c_h(N-k)^2\sin^2(\pi k/h),
 \qquad A(y)=\sqrt y(1+y)e^{-\pi(y+1/y)}.
\]
Here \(c_h\) denotes the Ramanujan sum. For \(X\ge H^2\) the sum \(M_2\) of these masses over the whole pool is at most \(C\log(2H)H^4/X^3\), by the two-reading proposal envelope. The uniform \(1/X\) and the single-pair normalizers cancel. This comparison accounts for the actual bias of \(D\) under joint conditioning. [Fourier pair law](joint-angular-and-spatial-fourier-power-sampling.md) · [Generated modulus and two-reading envelope](independent-fourier-readings-at-one-generated-modulus.md)

Let
\[
 {\cal A}=\{\ell\text{ prime}: T/2\le\ell\le9T/16,\quad
                  (\ell,N)=1,\quad\|N/\ell\|\ge1/32\}.
\]
The count is \(\asymp T/\log T\) for every sufficiently large input. By the fixed-ratio prime number theorem the short interval contains a fraction tending to \(1/4\) of the unit primes in \([T/2,3T/4]\). On the latter interval the fraction violating the phase condition is at most \(1/16+O(T^{-1/32})\). All conditions can be decided with integer remainders and deterministic primality testing. [Fixed-input prime reciprocal discrepancy, equation (1)](prime-reciprocal-discrepancy-for-nearby-factored-products.md)

Require \(t_1=1,t_2=-1\), \((D,N)=1\), and distinct spatial labels \(\ell_+=h_1,\ell_-=h_2\) in \({\cal A}\) with
\[
          \ell_+\mid D-N,\qquad \ell_-\mid D+N.                       \tag{1}
\]
This event is observable from the original record. The additional factorizations that our sampler returns are uniquely determined by that record.

For each eligible prime pair, (1) is one progression of stride \(P=\ell_+\ell_-\), with \(N/4\le P\le N/3\). Its intersection with \([X,2X)\) contains between \(9J\) and \(12J+1\) integers. The stride is coprime to \(N\). With \(J=1\) and balanced input, each of \(p,q\) disqualifies at most one lift. In the general case all primes of \(N\) exceed \(100J\), so again each disqualifies at most one lift. Here there are at most \(n\) distinct primes. In both cases \(\gg J\) unit lifts survive, uniformly for each ordered prime pair.

Thus the record count is \(\asymp J T^2/\log^2(2T)\). Each selected Ramanujan sum equals \(\ell_\pm-1\), and the squared sine is \(\sin^2(\pi N/\ell_\pm)\) for the corresponding sign. Consequently each row has mass \(\asymp H^2/X^2\) uniformly. Multiplying the count by the product weight and dividing by the full \(M_2\) gives
\[
         \Pr\bigl((1)\text{ and all stated record tests}\bigr)
                        \gg \frac{1}{\log^3(2N)}.                     \tag{2}
\]
The same lower bound holds if the original pool is further conditioned on \((D,N)=1\).

## How to return both factorizations

For a record in the event, write
\[
       b_+=(D-N)/\ell_+,\qquad b_-=(D+N)/\ell_-.
\]
Both lie in the integer interval \([T,20JT]\). Since \(D\) is a unit modulo \(N\),
\[
 (b_+,b_-)\mid (D-N,D+N)=(D-N,2N)\mid 2.
\]
Draw \(b_+,b_-\) independently and uniformly in the stated interval, each with its complete factorization. This requires expected polynomial bit work by Kalai's factored-integer sampler and constant-probability interval rejection. Its primality tests may use a deterministic polynomial-bit algorithm. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Reject if \(g=(b_+,b_-)>2\). Solve
\[
      b_+\ell_+\equiv -2N\pmod{b_-}.
\]
When soluble, the stride for \(\ell_+\) is \(b_-/g\ge T/2\), exceeding the width \(T/16\) of the prime interval. Recover its unique possible member by integer division, and set
\[
     \ell_-=(b_+\ell_++2N)/b_-,\qquad D=N+b_+\ell_+.
\]
Check the prime, distinctness, phase, window and unit conditions. These operations invert the map from every qualifying ordered record. Hence the unweighted proposal gives every such record exactly the same mass. The record count divided by the proposal space of size \(O(J^2 T^2)\) gives acceptance \(\gg1/(J\log^2(2N))\).

Finally keep the proposed record with probability \(w_{\ell_+,D}w_{\ell_-,-D}/E\), with \(E=256H^4/X^4\). Indeed \(\ell_\pm<2H\) and \(A^2\le4\); the lower row bound gives uniformly positive acceptance in this last step. A certified enclosure and independent uniform binary digits implement the real coin exactly. Reducing the sine argument by integer division and allowing \(O(\log(2NX))\) guard bits handles the rational scales. The chance of needing more than \(u\) additional bits is \(O(2^{-u})\). The expected number of complete proposals is \(O(J\log^2(2N))\), with polynomial expected bit work per attempt. Merge the known factors of \(b_\pm\) with \(\ell_\pm\). This proves the claimed conditional law, including its distribution of moduli.

## Further readings conditional on the full record

Fix either sign, write \(k=\pm D\), \(m=|N-k|=\ell b\) for the corresponding witnessed prime and cofactor, and \(Z_k=\sum_h w_{h,k}\). The witnessed row gives \(Z_k\gg H^2/k^2\). A divisor proposal gives a uniform bit-cost bound even when \(b\) has many divisors.

For a candidate \(d\mid m\) put \(B_d=\lceil H/d\rceil\). Draw a geometric block \(i\ge0\) of probability \(2^{-i-1}\) and a uniform factored \(v\) in \(iB_d<v\le(i+1)B_d\). Set \(h=dv\) and require \((h,m)=d\). Write \(\nu_d(v)=2^{-i-1}/B_d\). Since \(|c_h(m)|\le d\), \(A(y)^2\le4e^{-2y}\) and \(i\le h/H\), we have
\[
       \frac{k^2w_{h,k}}{\nu_d(v)}
                  \le 8 B_d d^2 e^{-h/H}.                            \tag{3}
\]
For all \(d\), the right side is at most \(16Hd\). For \(d=\ell u\), where \(u\mid b\), we also have \(H/2\le\ell\le2H\), \(B_d\le2\), and \(d/H\ge u/2\). Thus it is at most \(64H^2u^2e^{-u/2}\le 2^{20}H^2/u^2\).

Use the following two weighted proposals for \(d\), with unnormalized masses as written. First, for \(d\mid b\), assign mass \(16Hd\). Second, for \(u\mid b\), assign \(d=\ell u\) mass \(2^{20}H^2/u^2\), rejecting this branch if \(d\mid b\). Every divisor of \(\ell b\) appears in exactly one surviving branch, even if \(\ell\mid b\). Choose the branch by its total mass before the overlap rejection and sample the divisor with its indicated weight. Both totals and the prime-exponent distributions are finite geometric products from the factorization of \(b\). Their exact rational representations have polynomial bit length: in the second branch a common denominator is \(b^2\). No divisor list is required.

Accept the proposed row with probability \(k^2w_{h,k}\) divided by its branch mass times \(\nu_d(v)\), i.e. \(k^2w_{h,k}/(E_d\nu_d(v))\) for the applicable mass \(E_d\). The surviving gcd test gives each \(h\) one representation. The total proposal mass is at most
\[
 16H \sum_{d\mid b}d+2^{20}H^2\sum_{u\mid b}u^{-2}
       \ll H b(1+\log b)+H^2\ll H^2(1+J\log(2N)).
\]
Division by \(k^2 Z_k\) bounds the expected number of proposals for each fixed record. Factored block draws cost \(i+1\) prefix draws in expectation. Computing the Ramanujan sum from the returned factors, reducing the sine phase, and performing exact real rejection have polynomial expected bit cost as above; the geometric block probabilities pay for the block length and guard bits. Fresh independent randomness gives the exact single-pair spatial conditional at either chosen angular sign. [Geometric-block conditional sampling](repeated-spatial-readings-at-a-certified-common-mode.md) · [General conditional sampler from a factored offset](high-angular-spatial-refresh-from-factored-offsets.md)

For balanced \(N\), each retained record has \((m,N)=1\). For \(u=p\) or \(q\), a row \(h=uv\) therefore has \(|c_h(m)|\le(uv,m)\le v\). Since \(u/H\) is bounded below by an absolute positive constant, its contribution summed over \(v\ge1\) is \(O(k^{-2})\) by exponential decay of \(A^2\). Division by \(Z_k\gg H^2/k^2\) gives
\[
             \Pr(1<(h,N)<N\mid\text{record},\,k)\ll H^{-2}=O(N^{-1}). \tag{4}
\]
The bound is uniform in both signs and in the retained record, so a union bound applies to any bounded number of fresh draws with adaptively chosen signs. The two factorizations give the congruence \(D-N\equiv D+N\bmod N\) with every factor on both sides known. Extracting a factor of \(N\) from such relations at an inverse-quarter rate remains open.
