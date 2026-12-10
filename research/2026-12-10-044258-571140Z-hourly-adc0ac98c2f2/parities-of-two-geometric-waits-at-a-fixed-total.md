# Parities of two geometric waits at a fixed total

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\) and \(\rho=1-1/B\). Take two independent positive geometric waits \(G,G'\) of mean \(B\), and set \(X=G-B,\ Z=G'+B,\ U=[X]_n\), with least nonnegative residues. Fix an odd prime \(m\nmid n\) with the physical lift promise \(m<\min(B,n-B)\). Impose all three conditions
\[
          U\in[-m,m-1]\bmod n,\qquad X\equiv Z\bmod m,\qquad
          X+Z=G+G'=S=kn+s,\quad k\ge1,\quad 0\le s<n .
\]
The source below returns the two integers \(X,Z\) under this joint conditioning. Two simpler observations are their raw integer parity \([X]_2\) and the parity \([U]_2\) of the first canonical residue. They can have different costs. [Modular coincidence with a charged anchor](modular-coincidences-on-a-symmetric-window-of-centered-waits.md)

## Complete layers and the final pair

Write \(X=x+nt\), \(-m\le x<m\). The physical lift promise puts \(B+x\) in \([1,n]\), so the admissible row indices are \(t\ge0\). At the prescribed total the two geometric masses have constant product \(B^{-2}\rho^{S-2}\) wherever both waits are positive. Since \(2X\equiv S\bmod m\), each row has candidates \(x=j_t-m,j_t\) with \(j_t=[2^{-1}S-nt]_m\). Positivity of the second wait is precisely \(x+nt\le S-B-1\).

Rows \(0,\ldots,k-1\) are complete because \(s+n-B-1\ge m-1\). No row above \(k\) is possible because \(s-n-B-1<-m\). In row \(k\), put
\[
             j=j_k=[2^{-1}(s-kn)]_m,\qquad a=s-j.
\]
Both points survive if \(B<a\), only \(x=j-m\) survives if \(a\le B\le a+m-1\), and neither survives if \(B>a+m-1\). Denote their number by \(e\). Every supported pair is specified by one of \(2k+e\) equally likely points, so the imposed event is nonempty at every announced total.

Let \(F(n)\) be a supplied bound on the expected cost of complete verified factorization; deterministic block products permit \(F(n)=n^{1/4}\operatorname{poly}(L)\). Propose a uniform row in \([0,k]\) and one of its two points uniformly, rejecting an inadmissible final point. On the first proposed final row one can factor \(n\), evaluate \(e\) and keep the resulting classifications for any retry. A lower-row proposal is always accepted. Thus the first proposal is the only route to incurring the factor cost, with probability \(1/(k+1)\). Arithmetic and expected retries add \(\operatorname{poly}(L,\log(2S))\) work; the expected factor charge is at most \(F(n)/(k+1)\). At \(S=kn\) the terminal row is empty and two public random indices suffice. Generating the rows never takes time proportional to \(k\). [Block search and verification](returned-first-residues-in-broad-parity-windows.md#exact-acquisition-on-a-written-window)

## A retained public range of totals

There is a stronger price averaged over a chosen range. For a uniform \(s\) in a written \(H\)-site interval of \([0,n-1]\), retain that \(s\) on every retry. Resolve the two terminal comparisons, when needed, with the dyadic partial totient \(b_D=n\prod_{p\mid n,\ p\le D}(1-1/p)\), for which \(b_D-nL/D\le B\le b_D\). The integer map \(f(s)=s-[2^{-1}(s-kn)]_m\) is a permutation of \(\mathbb Z\): \(f(s)=a\) has the single solution \(s=a+[a-kn]_m\). The thresholds \(a-1\) and \(a+m-1\) therefore each have at most one preimage per integer. At a cutoff \(D\) the unconditional probability of an unresolved comparison is at most \(\min(1,2(1+nL/D)/H)\), including exact endpoints. Complete small-prime searches to \(2D\) cost \(O(\sqrt D\operatorname{poly}(L))\), ending by \(\lceil\sqrt n\rceil\). Summing these charges on the reached dyadic levels gives the full record in expected work
\[
 \left(1+\frac{\min\{n^{1/4},\sqrt{n/H}\}}{k+1}\right)
                         \operatorname{poly}(L,\log(2S_{\max})).
\]
In particular \(k=1\) is paid at broad uniform ranges \(H\ge n/\operatorname{poly}(L)\), even with the generated total reported alongside the pair. This bound averages over that public draw of \(s\); the factor-gate bound above applies pointwise at a supplied \(s\).

One may instead condition the original joint experiment only on \(S\) belonging to this range. The required joint weights are then proportional to \(\rho^s\) for each admissible pair, so the induced weight of \(s\) is \((2k+e(s))\rho^s\). If the range begins at \(s_0\), draw \(s=s_0+[D']_H\) using an ordinary geometric excess of tail \(\Pr(D'\ge u)=\rho^u\). Propose the uniform row and orientation as before, including a **new** \(s\) on rejection. Every attempt has acceptance at least \(k/(k+1)\). The per-attempt distribution of \(s\) is dominated by \(\rho^{-n}\) times uniform, and \(\rho^{-n}\) is polynomial in \(L\) uniformly on odd inputs. The same expected range invoice follows. [Totient ratio bound](returned-first-residues-in-broad-parity-windows.md#the-distribution-within-a-window) · [Geometric excess from ordinary centered waits](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

## Raw parity at a prescribed total

In each complete row the two \(X\)'s differ by odd \(m\), so their raw parities balance. The only possible nonzero mean of \((-1)^X\) is \((-1)^{nk+j-m}/(2k+1)\), occurring precisely when \(B\in[a,a+m-1]\). A caller can program this interval by writing \(s=a+[a-kn]_m\) whenever it lies in \([0,n-1]\); in particular every \(0\le a\le n-m\) is available.

Open a gate with probability \(1/(2k+1)\). Off the gate return a fair parity. On the gate test the indicated totient interval. On a hit return the sole terminal parity, and on a miss return a fair parity. The interval can be tested exactly in \(O(\sqrt{m}\operatorname{poly}(L))\) expected work. Intersect with \([1,n-1]\). For the remaining interval \([A,A+H'-1]\), select four fresh uniform units \(g\) as a tuple modulo \(n\). With \(b=\lceil\sqrt{H'}\rceil\), match the two lists \(g^{-i}\) and \(g^{A+jb}\) for \(0\le i<b,\ 0\le j<\lceil H'/b\rceil\). No match certifies absence, since \(B\) kills all four units. Any match has a positive exponent. With probability greater than \(0.89\) the tuple's orders jointly generate the group exponent, in which case every match, even from the padded last block, gives a multiple of that exponent. Use the capped, verified squaring ladder to factor and complete the membership test, retrying with fresh units after inconclusive matches. One attempt settles the test with constant probability. The empty interval is immediate. Thus the gate costs only
\[
              O\left(\frac{\min\{\sqrt m\operatorname{poly}(L),F(n)\}}{2k+1}\right)
\]
in addition to polynomial bit work. This returns the single raw parity at a caller-chosen total. [Four-unit verification](certifying-short-relations-between-two-native-pilot-scales.md#turning-a-match-into-complete-factors)

## Canonical parity at quota one

Within a row the two possible canonical residues are \(n+j_t-m\) and \(j_t\). These have equal parity because \(n,m\) are odd. At \(k=1\) program \(s=a+[a-n]_m\) for \(0\le a\le n-m\). The baseline row label is \([a]_m\bmod2\) and the final row label is \([a-n]_m\bmod2\). If they agree the output \([U]_2\) is public. If they differ, the probability of the final label is \(1/2,1/3,0\), respectively, in the three cases \(B<a,\ a\le B\le a+m-1,\ B>a+m-1\). Repetitions thus test \(B\le a+m-1\) with a constant gap, using only fresh first-side parity bits.

For \(m=3,\ 3\nmid n\), exactly one residue class of \(a\bmod3\) gives equal labels, as translation by \([n]_3\ne0\) moves the unique odd color. The accessible cutoffs \(a+2\) have gaps at most two. They extend down to at most 3 and up to at least \(n-2\), enclosing the promised \(3<B<n-3\). Binary search among the accessible cutoffs (two progressions of step three) leaves a bracket of at most two consecutive possible integers, containing exactly one even candidate on the correct path. At each cutoff \(O(\log(2L))\) fresh bits suffice to decide whether a final label is possible, and \(O(L)\) cutoffs suffice. Verify the recovered totient by the capped squaring ladder and restart on failure. Primality and small inputs are handled directly. This gives polynomial-work verified factor recovery on all odd inputs coprime to three, conditional on access to the prescribed bit. At \(3\mid n\) the two row labels for this instrument always agree.

For all odd inputs on the original modulus, choose an odd prime \(m\nmid n\) of polynomial size in \(L\) from the elementary small-prime menu, and use trial division if \(\sqrt n\le 2m\). Otherwise \(B,\ n-B\ge\sqrt n\) for odd composite inputs, which certifies the lift. At least one class of \(a\bmod m\) gives different labels, since no nonzero translation on the prime grid preserves this nonconstant coloring. Binary search on that arithmetic progression with cutoffs \(a+m-1\), adjoining the public endpoints of the possible totient range, leaves \(O(m)\) candidates. Their product and the verified ladder give full factors in polynomial work. This receiver requests selected totals; the averaged range sampler returns its own total. [Small primes and the public lift bounds](factoring-from-an-unshifted-half-bit-on-symmetric-windows.md#the-conditional-law-and-its-two-monotone-arcs)

Finally, fix \(k=1,\ B>2m\) and vary \(s=0,\ldots,m-1\). The final row is always empty, so a single fair orientation generates the full charged pair at each total. An extra half-interval reading of the **raw** \(G'\) would label the deterministic residue \([G']_m=[S/2-B]_m\), where division by two denotes its modular inverse. In particular \(H_m(hG')\), \(h=(m-1)/2,\ H_m(v)=2{\bf1}_{\{[-v]_m\le h\}}-1\), gives a cyclic interval table in the public argument \([hS/2]_m\). Its unique directed transition locates \(hB\bmod m\) exactly after at most \(m\) calls. On the usual coprime small-prime menu with \(B>2m\), CRT and verification give the full totient and factorization. This additional reading is supplied if \(B\bmod m\) is known; the fair orientation alone returns \(X\) and \(G'+B\). [Recovery from a directed half-interval transition](modular-coincidences-on-a-symmetric-window-of-centered-waits.md#what-one-attached-half-interval-sign-supplies)
