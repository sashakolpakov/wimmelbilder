# A modular coincidence on a symmetric window of centered waits

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(\rho=1-1/B\), and \(L=\lceil\log_2(2n)\rceil\). Let \(m=2h+1\) be an odd prime coprime to \(n\), with
\[
                          m<\min(B,n-B).
\]
A positive geometric wait \(G\) of mean \(B\) gives \(X=G-B\) and the least nonnegative residue \(U=[X]_n\). Throughout, \(X\) has its conditional law on \(U\in[-m,m-1]\bmod n\). This promise holds on the small-prime menu of the symmetric-window receiver after its elementary input guards. [Symmetric-window law and guards](factoring-from-an-unshifted-half-bit-on-symmetric-windows.md#the-conditional-law-and-its-two-monotone-arcs)

**Two operations on the full record.** Given an independently sampleable anchor \(Z\) and a computable residue \(v(Z)\bmod m\), the joint law of \((X,Z)\) conditioned on \([X]_m=v(Z)\) has an exact sampler using at most \(e\) anchor draws in expectation. It returns both full records. Separately, attaching the literal unshifted half-interval sign to the same \(X\) is equivalent, at this single prime, to supplying \(B\bmod m\). One direction costs only modular arithmetic. The other recovers the residue with zero error in at most \(2em\) expected independent labeled records.

## Conditioning on a named or sampled residue

For \(x\in[-m,m-1]\) the smallest positive wait with \(U=[x]_n\) is \(B+x\). The promise makes it positive and at most \(n\). Thus \(X=x+nT\), with \(x\)-weights proportional to \(\rho^{x+m}\) and independent \(T\) of tail \(\Pr(T\ge s)=\rho^{ns}\). Ordinary centered waits supply an excess \(D\) with \(\Pr(D\ge s)=\rho^s\): draw two waits independently until their difference is nonnegative, then return the difference. This takes at most two trials in expectation. Using independent excesses gives \(x=[D]_{2m}-m\) and \(T=\lfloor D'/n\rfloor\), so the full symmetric-window record itself costs expected \(\operatorname{poly}(L)\) bit work. [Ordinary centered waits](centered-native-waiting-times-at-binary-quotas.md#one-geometric-wait-including-its-moving-endpoint) · [Geometric excess from centered differences](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

Write \(j=[x]_m\). It has mass \(\pi_j=\rho^j/\sum_{i=0}^{m-1}\rho^i\). Given \(j\), the choices \(x=j-m,j\) have weights \(1,\rho^m\), independently of \(T\). A direct sampler for the coincidence proceeds as follows.

1. Draw the anchor \(Z\) and an independent \(T\) of the stated law. Compute \(j=[v(Z)-nT]_m\).
2. Keep the pair if an independent excess \(D\) satisfies \(D\ge j\). Otherwise start again, including a new anchor.
3. Draw another independent excess \(D''\). Set \(x=j-m\) if \(\lfloor D''/m\rfloor\) is even and \(x=j\) otherwise. Return \(x+nT\) and the retained anchor.

For each \((Z,T)\), precisely one \(j\) satisfies the equality. In the original independent experiment its weight is \(\pi_j\); the test in step 2 gives \(\rho^j\), the same weight up to a common constant. Step 3 has the requisite odds since the quotient has geometric tail of ratio \(\rho^m\). The acceptance probability on each trial is at least \(\rho^{m-1}\ge(1-1/B)^{B-1}\ge e^{-1}\). If drawing \(Z\) and evaluating \(v(Z)\) have combined expected bit work \(A\), the entire operation costs \(O(A+\operatorname{poly}(L))\) in expectation, by summing the costs of trials reached before drawing their tapes. A constant function \(v\) gives the same bound at any named residue, even though its prior probability is of order \(1/m\).

One choice is the signed wait \(Z_c=G'-cB\) with a fresh positive geometric \(G'\). Its sampler costs \((1+\sqrt{|c|})\operatorname{poly}(L,\log(2+|c|))\) in expectation for a written integer \(c\). In particular take \(c=-1\) and \(v(Z)=[Z]_m\). The operation returns \(X\) and the **charged anchor \(G'+B\)** under their coincidence. On that event \([X-B]_m=[G']_m\). The returned anchor is the shifted integer, and the half-interval containing the raw \(G'\bmod m\) is an additional observation. [Sampling either sign of the charge](interval-sums-after-minimum-layers-and-cycle-recovery.md#compensating-the-independent-increments)

The order of conditioning matters for an existing record. If \(X\) has already been drawn and must retain its original marginal, one may keep it and draw fresh \(Z_c\)'s until \([Z_c]_m=[X]_m\). Each residue of \(Z_c\) has mass between \(1/(em)\) and \(e/m\), from the same wrapped geometric formula, so this conditional continuation uses at most \(em\) expected draws. In the joint coincidence experiment of steps 1–3, the marginal weight of each \(X\) is multiplied by \(\Pr([Z_c]_m=[X]_m)\) before normalization.

## What one attached half-interval sign supplies

Define \(H_m(v)=2{\bf1}_{\{[-v]_m\le h\}}-1\). The literal sign from the unshifted symmetric-window experiment is
\[
              S=(-1)^{[U]_2}H_m\big(h(X-B)\big).
\]
The full \(X\) determines \(A=[U]_2\) and the addressed residue \(V=[hX]_m\). Thus \(S(-1)^A\) labels \(V\) by \(H_m(V-hB)\). Conversely a supplied \(B\bmod m\) gives this sign on every held \(X\). The address \(V\) has mass at least \(1/(em)\) at every residue: \(j\) has this lower bound, \(nT\) independently translates it, and multiplication by \(h\) permutes the residues.

Store the observed labels. In the increasing cyclic order on \(V\), exactly one adjacent pair has labels \((-,+)\). Its positive endpoint is \(v_+=[hB-h]_m\), since the positive sites of \(H_m\) extend from \(-h\) through zero. As soon as the pair is observed, return \([h^{-1}(v_++h)]_m\). The sum of the expected waiting times for both prescribed endpoints is at most \(2em\), which bounds the time to see both. Every detected directed transition gives the correct answer; there is no statistical classification error. A table of \(m\) entries and two neighbour tests per fresh draw suffice. The same argument needs only \((A,V,S)\) from each record. The scalar-only receiver instead uses two local candidate arcs and reconstruction across primes. [Scalar symmetric-window receiver](factoring-from-an-unshifted-half-bit-on-symmetric-windows.md#obtaining-the-lists-from-one-bit)

The charged-anchor coincidence has a corresponding test of the extra raw observation. Before matching, each residue of \(X\) and of \(G'+B\) has mass in \([1/(em),e/m]\). In the joint conditional law, their common residue therefore has every mass at least \(1/(e^3m)\), by multiplying the independent masses and using \(e/m\) as an upper bound on their sum of products. If a source further returns \(H_m(hG')\) on that **same matched anchor**, it labels \(V\) by \(H_m(V-hB)\). The directed transition recovers \(B\bmod m\) in at most \(2e^3m\) expected records. A supplied residue conversely yields the extra half from the returned \(G'+B\).

There are inputs on which the literal labels are already computable. For instance a written integer \(a\) with \(\gcd(n,1+a+\cdots+a^{m-1})>1\) certifies \(m\mid B\). At any prime divisor of this gcd, \(a\) is a unit, \(a^m=1\), and \(a\ne1\), since \(m\nmid n\). Its order is \(m\), so that prime contributes a multiple of \(m\) to the totient. The sum is testable modulo \(n\) by binary doubling, even if its gcd equals \(n\). On this certificate the sampler can attach the literal sign using residue zero.
