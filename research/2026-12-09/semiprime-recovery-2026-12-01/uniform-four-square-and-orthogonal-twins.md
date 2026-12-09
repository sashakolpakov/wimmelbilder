# Uniform integer four squares and useful orthogonal twins

Let \(N=pq\), with distinct odd primes, and let \(n\) be its binary length. Let \(\mathcal O\) be the Hurwitz order and \(L=\mathbb Z+\mathbb Zi+\mathbb Zj+\mathbb Zk\). Conjugation is denoted by a bar; norm is the sum of the four squared coordinates. An **integral twin** of \(\alpha\in L\) is \(\beta\in L\) with the same norm and \(\operatorname{Re}(\bar\alpha\beta)=0\). Equal norm without orthogonality is insufficient.

There is an unconditional expected-polynomial-bit-cost exact sampler for
\[
\mathcal S_N=\{\alpha\in L:\operatorname{Nm}(\alpha)=N\},
\]
with order and signs distinguished. Every nonobvious twin gives a factor by coordinate gcds. Pointwise there are at least four such twins, at most twelve failed twin outputs, and at most twenty-four twins altogether. A uniform completion, **if acquired**, would therefore succeed at least \(1/4\) of the time; for Blum \(N\), exactly \(1/2\). This note acquires the first element, not that completion.

## 1. Provenance and ideal facts

The prior [uniform modular isotropic source](alpha-priority-2026-12-02/evidence/f7d43e4e34fa-four-square-uniform-isotropic-tag-source.md), SHA256 f7d43e4e34faf90d1a61204a2b095b27e142bc03e46f0193d007053dcce01880, supplies the verified integer four-square seed, explicit quaternion arithmetic, and uniform modular quaternion-unit sampling. Its modular output law is distinct from the integer shell law below.

The seed input is [Pollack–Treviño, *Finding the Four Squares in Lagrange's Theorem*, §4](https://campus.lakeforest.edu/trevino/finding4squares.pdf): unconditional expected-polynomial bit-cost production of one verified representation, with no uniformity requirement. The retained PDF is /tmp/pollack-trevino-finding4squares.pdf, SHA256 456e793f6f9daa09f8f723d1af95585153954daf55f579c5bf0943938b6fcb04.

The classical structure used is recorded in [Voight, *Quaternion Algebras*, Chapter 11](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_11), and [Kiss–Kutas, *Cubes of integral vectors in dimension four*, arXiv:1108.3113v1](https://arxiv.org/pdf/1108.3113), Lemma 2.2, Claim 2.6, Lemma 3.3 and Theorem 3.5. No quaternion prime factorization is supplied to the sampler.

At every odd \(\ell\), \(\mathcal O/\ell\mathcal O\simeq M_2(\mathbb F_\ell)\), with norm equal to determinant. This is for the proof: no hidden prime or local matrix splitting is computed. A norm-\(N\) element is nonzero rank one at both primes, since a zero reduction would force \(\ell^2\mid N\).

Left ideals containing \(N\mathcal O\), of dimension two at each prime, correspond to one row line at each prime. There are \((p+1)(q+1)\), each of index \(N^2\). Every such ideal is principal, \(\mathcal O\delta\). The determinant of multiplication gives index \(\operatorname{Nm}(\delta)^2\), hence \(\operatorname{Nm}(\delta)=N\).

Each ideal has twenty-four norm-\(N\) Hurwitz generators, exactly eight integral-coordinate generators. Indeed, first choose an integral associate. Its odd norm implies an odd number of odd coordinates. Multiplication by any half-integral Hurwitz unit then gives four strictly half-integral coordinates, whereas the eight integer units \(\{\pm1,\pm i,\pm j,\pm k\}\) preserve integrality. The statements also hold with left and right interchanged. Thus
\[
|\mathcal S_N|=8(p+1)(q+1). \tag{1}
\]

## 2. Exact integer-shell sampling and cost

Acquire any verified \(\alpha_0\in\mathcal S_N\). Draw four independent uniform residues modulo \(N\), forming \(g\), and reject unless \(\gcd(\operatorname{Nm}(g),N)=1\). This is exactly uniform on the quaternion unit group, with acceptance probability
\[
\prod_{\ell\mid N}(1-1/\ell)(1-1/\ell^2)\ge(16/27)^2.
\]
Lift \(\alpha_0g\bmod N\) to an integer-coordinate \(a\). Compute its Hurwitz **right gcd** \(\delta\) with \(N\), with the convention
\[
\mathcal O\delta=\mathcal Oa+\mathcal ON. \tag{2}
\]
At each prime, uniform right multiplication sends the fixed row line of \(\alpha_0\) uniformly to all row lines, independently between the primes. Thus (2) is uniform over the ideals of §1, and \(\operatorname{Nm}(\delta)=N\). Enumerate its twenty-four left unit associates, retain the eight integral ones, and choose uniformly. Every element of \(\mathcal S_N\) has probability exactly \(1/[8(p+1)(q+1)]\), conditional even on the particular verified seed.

All these operations cost polynomially in \(n\). The Euclidean algorithm is not a factoring oracle. Nearest-point Hurwitz division decreases squared norm by a factor at most \(1/2\): for coordinate distances \(0\le u_i\le1/2\), the two candidate squared distances are \(\sum u_i^2\) and \(\sum(1/2-u_i)^2\), whose sum is at most \(1\). Thus there are \(O(n)\) divisions on \(O(n)\)-bit coordinates. The unit enumeration has constant size. All failed modular-unit draws and the expected seed work are included.

The exact reference sampler rejects every failed norm-unit test. A proper gcd may instead terminate with a factor; conditional on a sample return, fresh rejection sampling and the final associate choice still give the shell law. No useful factor-exit rate, protected scalar-root law, or uniform twin law is inferred.

## 3. Twin classification and factor readout

For a verified twin pair compute
\[
d_L=\gcd(N,\text{coordinates of }\bar\alpha\beta),\qquad
d_R=\gcd(N,\text{coordinates of }\alpha\bar\beta). \tag{3}
\]
These are polynomial-cost gcds. At \(\ell\), the first product is zero exactly when the image lines agree; the second is zero exactly when the row lines, equivalently kernels, agree. Orthogonality makes every matrix in the local pencil singular. Two nonzero rank-one matrices in such a pencil share image or kernel, possibly both. This also follows from Kiss–Kutas Lemma 3.3.

Image agreement at both primes makes the norm-\(N\) right ideals equal, so \(\beta=\alpha u\) for a Hurwitz unit. Odd-norm integrality makes \(u\) an integer unit; orthogonality excludes \(\pm1\). Kernel agreement at both primes similarly gives \(\beta=u\alpha\). Call these at most twelve outputs, with \(u\in\{\pm i,\pm j,\pm k\}\), **obvious twins**.

Every other twin has strict image agreement at one prime and strict kernel agreement at the other. Therefore (3) returns \(p,q\), in one order. Some obvious twins can also give a factor; every failed output is among the at-most-twelve obvious ones. This classifies supplied twins; it does not acquire a nonobvious one.

## 4. Pointwise completion counts

Kiss–Kutas Theorem 3.5 writes every twin pair as
\[
\alpha=\gamma\delta,\qquad \beta=\gamma\varepsilon\delta,\qquad
\varepsilon\in\{\pm i,\pm j,\pm k\}. \tag{4}
\]
The norm of \(\gamma\) is one of \(1,p,q,N\). For each choice its left divisor is unique up to right Hurwitz units, by Lemma 2.2 and the immediate squarefree iteration. Conjugating \(\varepsilon\) by such a unit permutes the same six pure units. Thus a fixed \(\alpha\) has at most \(6\cdot4=24\) twins. Integral factors in (4) can be chosen: make \(\gamma\) integral by unit migration, and then \(\delta=\bar\gamma\alpha/\operatorname{Nm}(\gamma)\) is Hurwitz integral with odd denominator, hence integral.

For the lower bound choose a factorization with \(\operatorname{Nm}(\gamma)=p\), \(\operatorname{Nm}(\delta)=q\). Its six outputs in (4) are distinct. They share the image of \(\alpha\) at \(p\) and its kernel at \(q\). An axis \(\varepsilon\in\{i,j,k\}\) is bad at \(p\) only if the row line of \(\gamma_p\) is invariant under it, and bad at \(q\) only if the image line of \(\delta_q\) is invariant under it. At each odd prime a line can be invariant under at most one axis: two distinct axes anticommute and are invertible, contradicting scalar actions on the line. At most two axes are bad in total. Hence at least one axis, with both signs, gives strict mixed-ruling twins.

The reversed factor norms \(q,p\) supply at least two further outputs, with the opposite strict ruling pattern, so they are different. These hidden factorizations prove existence only; the sampler does not execute them. If \(S,F\) are the numbers of successful and failed completions under (3), then
\[
S\ge4,\qquad F\le12,\qquad S+F\le24,\qquad
\frac{S}{S+F}\ge\frac14. \tag{5}
\]

If \(p,q\equiv3\pmod4\), a pure-unit axis has no eigenline at either prime, since its square is \(-1\). All six outputs from each mixed factorization are successful, and the two sets are disjoint. The six left-obvious and six right-obvious twins are disjoint too: an intersection would give an invariant line for a pure unit. For these twelve obvious outputs (3) gives only \(1,N\). Together with the upper bound of twenty-four this proves exactly twelve successes and twelve failures for every \(\alpha\). A uniform completion would have exact success probability \(1/2\).

## 5. Fixed two-sided rotation envelope

Fix integral \(g,h\) invertible modulo \(N\), nonscalar at both primes, and an integer \(s\) coprime to \(N\), independently of a fresh uniform \(\alpha\). Test \(\beta=g\alpha h/s\) for integrality, norm \(N\), and orthogonality. A nonobvious passing output requires
\[
\operatorname{im}(\alpha_p)\text{ fixed by }g_p,\qquad
\ker(\alpha_q)\text{ fixed by }h_q, \tag{6}
\]
or the reversed assignment. Each nonscalar fixed-line set has size at most two.

The two coordinates in (6) are independent under the integer-shell law. Independently uniform integral \(\gamma,\delta\) with norms \(p,q\) produce uniform \(\alpha=\gamma\delta\): every \(\alpha\) has exactly eight such ordered factorizations, by uniqueness up to integer units. At \(p\), \(\operatorname{im}(\alpha_p)=\operatorname{im}(\gamma_p)\); at \(q\), \(\ker(\alpha_q)=\ker(\delta_q)\). Each is uniform on its local projective line by §1. Reversing the factor order proves independence for the other assignment. Consequently
\[
\Pr(\text{nonobvious integral twin from this proposal})
\le\frac{8}{(p+1)(q+1)}. \tag{7}
\]

This is a joint fresh-source bound, not a bound conditioned on integrality or twin-test success. Factor exits and factor-producing obvious twins are outside its event. It can be conditioned on earlier history if \(g,h,s\) are chosen before the fresh sample; it does not apply to rotations chosen from the current \(\alpha\), or to a locally scalar multiplier. Norm preservation alone is insufficient: conjugation by \(1+i\), divided by \(2\), is an integral coordinate rotation without generally producing an orthogonal twin.

## 6. Near-orthogonality and the precise open step

For four-component integer vectors \(a,b\), both quaternion products in (3) have scalar coordinate \(a\cdot b\). Hence each coordinate gcd divides \(\gcd(N,a\cdot b)\). In particular,
\[
0<|a\cdot b|<\min(p,q)\quad\Longrightarrow\quad d_L=d_R=1.
\]
Thus small nonzero correlations from an almost-Hadamard construction do not feed this particular gcd decoder. Exact orthogonality removes that obstruction but does not ensure a useful ruling: the ordinary quaternion frame supplies obvious twins. This is a scope statement for the stated four-dimensional decoder, not a limitation on other uses of image masks or higher-dimensional matrices.

The proved program is the uniform integer norm-\(N\) sampler followed by verification and gcd readout for any supplied twin. Existence of useful completions, prime-factor classification, and extension to an orthogonal frame do not acquire a uniform completion. No quarter-cost completion algorithm, all-input factoring rate, adaptive-current-sample rotation rate, or runtime lower bound is claimed.

An independently drawn second shell point hits the entire twin set with probability at most \(24/[8(p+1)(q+1)]\), by (1) and (5). This quantifies the difference between sampling an integer point on the sphere and sampling an integer point on the orthogonal section of the sphere.

### A test for matrices that enforce orthogonality for every vector

Suppose \(J\) is a rational four-by-four orthogonal matrix with \(J^{\mathsf T}=-J\). One may choose \(J\) after seeing \(a\). If \(b=Ja\) is an integral twin outside the twelve signed coordinate constructions, then the least common denominator of the entries of \(J\) itself is a proper divisor of \(N\).

To see this, put \(u=J(1)\) in quaternion coordinates. It is a pure unit vector and \(J(u)=-1\) since \(J^2=-I\). On the plane spanned by \(1,u\), left and right multiplication by \(u\) agree with \(J\). On its orthogonal complement, they act as the two opposite quarter-turns, since every vector of this plane anticommutes with \(u\). These exhaust the skew orthogonal transformations of a real two-plane. Thus \(J\) is left or right multiplication by \(u\), and its least denominator is the denominator of the coordinate vector of \(u\).

In the left case \(b\bar a=Nu\), so this denominator \(d\) divides \(N\). If \(d=1\), \(u\) is one of the six integral pure units. If \(d=N\), the coordinates of \(b\bar a\) have collective gcd one with \(N\). At each of the two primes the local pencil argument in §3 then forces \(\bar a b=0\) modulo that prime. Hence \(\bar a b/N\) is an integral pure unit and \(b\) is a right coordinate construction. The right case follows by interchanging sides. Therefore every nonobvious output here forces \(d=p\) or \(d=q\). The hypothesis on \(J\) is an identity on the whole four-dimensional space. A matrix that makes only the chosen pair perpendicular can have a different form.
