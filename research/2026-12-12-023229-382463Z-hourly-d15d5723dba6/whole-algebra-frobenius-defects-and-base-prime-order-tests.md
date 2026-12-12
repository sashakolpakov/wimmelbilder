# Dense Frobenius defects in an entire finite algebra give a short base-prime order test

12 December 2026. Let \(N>1\) be odd, \(L=\lceil\log_2(2N)\rceil\), and \(R=(\mathbb Z/N\mathbb Z)[X]/(F)\), where \(F\) is monic of degree \(d\ge1\). A round fixes an integer \(M\ge2\) before drawing a fresh uniform element \(T\) of \(R\). Its observable is the gcd with \(N\) of the determinant of multiplication by
\[
                (T+1)^M-T^M-1.                                      \tag{1}
\]
The determinant is the resultant with monic first argument \(F\). A proper gcd splits \(N\). If this happens frequently, a base-ring exponent built from \(M(M-1)\) suffices on a substantial fraction of the same runs. The bound below is uniform in all residue-field degrees, including those growing with the input. It applies to a draw of all \(d\) coefficients. Sampling only a scalar translate of the distinguished generator gives a different law.

## 1. A shifted-power estimate over an extension field

Let \(Q=p^f\), take \(s,b\in\mathbb F_Q^\times\), and let \(\delta>0\) be a lower bound for the proportion of **all** \(t\in\mathbb F_Q\) satisfying
\[
                   (t+s)^M-t^M=b.                                   \tag{2}
\]
For one absolute constant \(C\ge2\), write \(D(\delta)=\lceil(C/\delta)^C\rceil\). Then
\[
 \min\left\{\frac{p-1}{\gcd(M,p-1)},\
            \frac{p-1}{\gcd(M-1,p-1)}\right\}\le D(\delta).           \tag{3}
\]
In fact, if \(p>D(\delta)\), either the image of \(x\mapsto x^M\) on \(\mathbb F_Q^\times\) has size at most \(D(\delta)\), or for some \(0\le i<f\),
\[
                    \frac{Q-1}{\gcd(M-p^i,Q-1)}\le D(\delta).        \tag{4}
\]
All constants below are absolute. Increasing \(C\) finitely many times in the proof gives one effective constant for (3) and (4).

Put \(G=\{(x,x^M):x\in\mathbb F_Q^\times\}\), a multiplicative subgroup of the product ring \(\mathbb F_Q\times\mathbb F_Q\). If \(\delta Q<4\), (3) follows from \(p\le Q<4/\delta\). Otherwise at least \(\delta Q/2\) solutions have \(t,t+s\ne0\). Each gives an ordered pair of graph points with difference \((s,b)\). Multiplying the pair by each member of \(G\) gives as many representations of every member of \((s,b)G\), with \(|G|=Q-1\) distinct differences. Thus the additive energy, the sum of squared difference multiplicities, is at least \(c\delta^2 |G|^3\).

The quantitative Balog–Szemerédi–Gowers theorem supplies \(A\subset G\) with \(|A|\gg\delta^{O(1)}Q\) and \(|A+A|\ll\delta^{-O(1)}|A|\). For example use the energy-to-small-difference-set theorem with a fixed loss, then the Plünnecke–Ruzsa inequality \(|A+A|\le |A-A|^2/|A|\). Since \(AA\subset G\), the same type of doubling bound also holds for \(|AA|\). [Reiher and Schoen, Theorem 1.1](https://arxiv.org/abs/2308.10245) · [Petridis, Theorem 1.2, iterated sumsets](https://arxiv.org/abs/1101.3507)

Apply Tao's theorem for a product of two division rings. Either one coordinate projection of \(A\) has size \(\ll\delta^{-O(1)}\), or \(A\) lies in \(\ll\delta^{-O(1)}\) translates of \(aS\), for \(a\in A\) invertible and \(S\) a subring of size \(\ll\delta^{-O(1)}|A|\). The number of ring factors is two regardless of \(f\). A small first projection forces \(Q\ll\delta^{-O(1)}\), since projection to the first coordinate is injective on \(G\). A small second projection puts \(\gg\delta^{O(1)}Q\) graph points on a single horizontal line. Such a nonempty fiber has exactly \(\gcd(M,Q-1)\) elements, proving the first large-characteristic alternative. [Tao, published Theorem 5.2, pp. 74–75](https://cdm.ucalgary.ca/article/download/61994/46683#page=16) · [arXiv version 5, Theorem 5.4](https://arxiv.org/abs/0806.2497)

In the covering alternative, the first projection of \(S\) has size \(\gg\delta^{O(1)}Q\). If \(p>D(\delta)\) with \(C\) large enough, this exceeds \(Q/p\), the largest possible size of a proper additive subspace. Hence \(S\) projects onto \(\mathbb F_Q\). Also \(|S|<pQ\). A nontrivial additive kernel has at least \(p\) elements, so the projection is injective as well. Its inverse identifies \(S\) with the graph of a ring homomorphism \(\mathbb F_Q\to\mathbb F_Q\). A nonzero homomorphism sends \(1\) to \(1\), is injective, and is a Frobenius automorphism. The zero homomorphism gives horizontal lines.

Some covering translate contains \(n\gg\delta^{O(1)}Q\) graph points. In the automorphism case its equation is \(y=c x^{p^i}+e\) with \(c\ne0\). If \(e\ne0\), the stabilizer under multiplication by \(G\) is trivial. Indeed a stabilizing element with first coordinate \(v\) has \(v^{M-p^i}=v^M=1\), so \(v^{p^i}=1\) and \(v=1\). Two distinct dilates meet in at most one point, since the Frobenius is bijective. Counting ordered pairs of distinct \(G\)-points on the \(Q-1\) dilates gives \(n(n-1)\le Q-2\). This contradicts the lower bound on \(n\) for \(p>D(\delta)\). The remaining translate has \(e=0\), and its nonempty intersection has exactly \(\gcd(M-p^i,Q-1)\) points, proving (4). For \(f=1\) these are ordinary affine lines.

Restrict the character \(x\mapsto x^{M-p^i}\) to \(\mathbb F_p^\times\). Its image order there divides its full image order, and \(x^{p^i}=x\) on that subfield. The horizontal character \(x\mapsto x^M\) restricts the same way. This proves (3) for \(p>D(\delta)\); for smaller \(p\), both base indices are at most \(p-1\). In particular \(p-1\) divides the **single** public exponent
\[
       W(M,D)=M(M-1)\operatorname{lcm}(1,2,\ldots,D),
       \qquad D=D(\delta).                                           \tag{5}
\]
This last step requires neither the location of a rich graph nor \(p,f,i\).

## 2. What a resultant sees

Fix \(p\mid N\) for the proof and write \(F\bmod p=\prod_j F_j^{e_j}\) with distinct monic irreducibles. Put \(Q_j=p^{\deg F_j}\). An element of \(\mathbb F_p[X]/(F)\) is a unit precisely when its reductions in all residue fields are nonzero. Since multiplication acts on a finite-dimensional vector space, its determinant is zero precisely when the element fails to be a unit. A random coefficient vector modulo \(N\) reduces uniformly modulo \(p\); the simultaneous residue-field projections are surjective by CRT, hence the projected coordinates are independent and uniform. If \(\delta_{p,j}\) is the probability of (2) in component \(j\), then
\[
  \Pr[p\mid\det(\times((T+s)^M-T^M-b))]
      =1-\prod_j(1-\delta_{p,j})\le d\max_j\delta_{p,j}.             \tag{6}
\]
Repeated factors of \(F\bmod p\) do not change this formula. The initial form (1) uses \(s=b=1\). More generally both may be predictable units in \(R\), including elements depending on past rounds, so their component reductions are nonzero. The guarantee does not extend as stated to a component in which both shifts vanish.

## 3. Adaptive exponent choices and expected work

Consider a publicly executable experiment on an odd composite \(N\), with at most \(t\ge1\) attempted rounds and degree at most \(d\) in every round. The experiment may change \(F,M,s,b\) and stop on the basis of its transcript. All of these choices are made before that round's fresh whole-algebra draw. Suppose the probability of at least one **proper resultant gcd** is at least \(\eta>0\). Use a supplied dyadic lower bound of the form \(\eta=2^{-h}\), with the unary precision cost \(O(1+h)\) included in (8). Rounding down to such a bound costs at most a factor two in probability. Reading a longer supplied rational encoding is charged separately. Set \(r=L\) (or a known smaller upper bound for \(\omega(N)\)), and put
\[
                 \delta_*=\frac{\eta}{2trd},\qquad D=D(\delta_*).     \tag{7}
\]
Call a visited pre-draw state prepared if \(p-1\mid W(M,D)\) for at least one prime \(p\mid N\). This definition is used only in the proof. At an unprepared state (3)–(6) give conditional probability at most \(rd\delta_*\) of **any nonunit resultant**, including a gcd equal to \(N\). The union bound over reached rounds is valid after conditioning on the full past, the decision to continue, and any fresh coins used to choose the descriptors. Therefore the probability of a nonunit at an unprepared state before the first prepared state is at most \(\eta/2\). The original run sees some nonunit with probability at least \(\eta\), so it reaches a prepared state at or before the first nonunit with probability at least \(\eta/2\).

For each reached exponent, try the following base-ring test with independent coins. Detect exact prime powers first by standard integer root and primality computations; even integers have the factor \(2\). We can thus assume that \(N\) has two distinct odd prime factors. Draw \(a\) uniformly from \(1,\ldots,N-1\) and return any proper gcd with \(N\) immediately. Otherwise \(a\) is a uniform unit. Write \(W=2^v u\) with \(u\) odd and test the gcds of \(a^{2^j u}-1\) with \(N\) for \(0\le j\le v\). This finds a proper factor with probability at least \(1/2\) whenever the state is prepared. Indeed, if \(p-1\mid W\) and \(q-1\nmid W\) for some other prime, the stage \(j=v\) contains \(p\) and misses \(q\) with probability at least \(1/2\). If all prime factors are covered, the 2-adic valuations of the orders of \(a\) modulo two distinct native primes are independent. In each cyclic unit group every valuation atom has probability at most \(1/2\), so the valuations differ with probability at least \(1/2\). At their smaller valuation one prime divides the gcd and the other does not. These arguments use only reductions modulo primes, so repeated factors of \(N\) are allowed.

The simulator tries this test **before** drawing \(T\); failures of the added test are private and do not change any public choices. There are two precise implementations.

* A direct simulation generates the real public transcript and charges its cost, including any oracle needed to supply public data. It may return a proper original gcd immediately if computed. Coupling with an unaltered run and preassigning independent test coins to all visited states shows that the extra base-ring tests alone succeed with probability at least \(\eta/4\) in one run.
* If the only unavailable return from each algebra trial is its gcd, simulate the **all-one** gcd transcript. Generate every other required public value using its actual sampler, including \(T\) if it is visible. Couple the samples and public coins to the original process up to its first nonunit. The prepared state in the preceding probability bound is reached before needing that first nonunit reply, even if the real first nonunit gcd is \(N\) and a proper gcd would occur later. The same success bound therefore holds. This variant uses no algebra determinant calls. A policy revealing further unavailable, outcome-dependent values on the all-one prefix requires a supplier for those values. The work of the all-one path itself must be bounded or charged.

Let \(B\) bound the expected bit work of the chosen transcript simulation for one capped run, \(\ell\) bound the written bit length of \(M\), and \(w=O(\ell+D\log(2D))\). Precompute the lcm once by successive gcds using \(\operatorname{poly}(D)\) bit work and \(O(D\log(2D))\) bits. A trial uses \(O(w)\) modular multiplications/gcds of \(O(L)\)-bit numbers and \(O(w^2)\) bit work suffices to form its exponent by schoolbook multiplication. Exact uniform base sampling takes expected \(O(L)\) random bits. Independent restarts thus give a verified proper divisor with expected bit work bounded by
\[
   \operatorname{poly}(L,D)+
   O\!\left(\frac{B+t\,[w^2+w\,\operatorname{poly}(L)]}{\eta}\right). \tag{8}
\]
If only the real expected number of rounds \(t_0\) is known, cap at \(\lceil2t_0/\eta\rceil\) and use success lower bound \(\eta/2\) in (7)–(8), by Markov's inequality. A real expected runtime bound by itself does not bound an unrestricted all-one simulation. A wall-clock cap also resolves this case when the simulator can generate a common all-one prefix at cost at most \(c\) times the corresponding real work, excluding the separately charged base-ring tests. If the whole real run has expected work \(B_0\), discard real runs exceeding \(4B_0/\eta\), losing at most \(\eta/4\) probability, and impose the public-simulation cap \(4cB_0/\eta\) on the altered path. The two processes then still agree through the relevant pre-draw states of the retained runs; use the reduced success bound in (7). Equivalently, in the preceding union bound discard the long real runs as an exceptional event without conditioning the fresh draws on their future runtime. If an explicit numerical \(C\) is unavailable, try successive doubled cutoffs \(D\), repeating \(O(1/\eta)\) capped runs at each cutoff. The repetition constant can make the failure probability per sufficient stage smaller than the reciprocal of twice the fixed polynomial growth factor of its cost; the expected work is still polynomial in the first sufficient cutoff and the displayed parameters.

In particular, for \(\mathcal Q=(\log N)^{1/4}(\log\log N)^{3/4}\), if \(B,t,d,\ell,\eta^{-1}\le \exp(O(\mathcal Q))\), (7) and (8) have the same scale. This is a comparison for experiments with a measured or proved success probability. It supplies neither exponents of that quality on arbitrary input nor the transcript of an unprovided oracle. Full factorization by recursion requires the experiment's promise on the resulting composite inputs.

## 4. Finite checks

The standard-library Python program below compares independent counts using field tables and multiplication determinants. The six field sizes are \(7,31,25,49,121,27\); the tests include all exponent classes and one 132-bit exponent. All 3,822,300 affine graphs with nonzero slope and intercept counted across the 260 field/exponent cases satisfy \(n(n-1)\le Q-2\). For \(Q=121, M=11\), all 119 arguments with unit successor pass. The index for the ordinary linear graph is 12, while the base-prime index is 1.

For \(F=(X-1)^2(X^2+2)\), the program compares all 124,236 element/exponent cases over \(p=3,5,7,11\) to the exact distinct-component formula (6). At \(p=7,M=5\), 1,456 of 2,401 multiplication determinants vanish and the algebra element itself vanishes on only 16 inputs. In 1,024 fixed-seed trials modulo 35 the direct gcds \(1,5,7,35\) occur respectively 229, 251, 231, 313 times, matching the independently reduced determinants. These finite cases check the formulas and do not estimate the unspecified absolute exponent in (3).

Save the code block as `check_shifted_power_field_components_20261212.py` and run it with Python 3. The exact script is 6,795 bytes, SHA-256 `7c4e4ccb045cd287f427baf964e149bb372cffdfa2e33d8da316679ba6e6a586`. Its JSON stdout is 8,147 bytes, SHA-256 `56077159b6ee99f72adfbbaf976d8f7f577a0e269f57bfa3bb45bfa69a2b7e26`.

```python
"""Exhaustive small fields and quotient algebras for the shifted-power graph test."""
from collections import Counter
from itertools import permutations
from math import gcd, prod
from random import Random
import json


class Algebra:
    """Coefficient tuples in ascending power order; monic modulus and base p."""
    def __init__(self, p, polynomial):
        self.p, self.f = p, len(polynomial)-1
        self.polynomial = polynomial
        self.zero = (0,)*self.f
        self.one = (1,)+(0,)*(self.f-1)

    def decode(self, x):
        out = []
        for i in range(self.f):
            x, digit = divmod(x,self.p)
            out.append(digit)
        return tuple(out)

    def encode(self, a):
        out = 0
        for v in reversed(a):
            out = out*self.p+v
        return out

    def plus(self,a,b):
        return tuple((x+y)%self.p for x,y in zip(a,b))

    def minus(self,a,b):
        return tuple((x-y)%self.p for x,y in zip(a,b))

    def times(self,a,b):
        f, p = self.f, self.p
        c = [0]*(2*f-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                c[i+j] += x*y
        for j in range(2*f-2,f-1,-1):
            for i in range(f):
                c[j-f+i] -= c[j]*self.polynomial[i]
        return tuple(v%p for v in c[:f])

    def power(self,x,m):
        acc = self.one
        while m:
            if m&1:
                acc = self.times(acc,x)
            x = self.times(x,x)
            m >>= 1
        return acc

    def difference(self,a,m):
        return self.minus(self.minus(self.power(self.plus(a,self.one),m),
                                     self.power(a,m)), self.one)

    def norm(self,a):
        n = self.f
        columns = [self.times(a,self.decode(self.p**j)) for j in range(n)]
        result = 0
        for pi in permutations(range(n)):
            inv = sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n))
            result += (-1)**inv * prod(columns[j][pi[j]] for j in range(n))
        return result%self.p


def field_checks(p,polynomial):
    ring = Algebra(p,polynomial)
    f = len(polynomial)-1
    q = p**f
    elems = [ring.decode(v) for v in range(q)]
    plus, minus, times = [[
        [ring.encode(op(x,y)) for y in elems] for x in elems]
        for op in (ring.plus,ring.minus,ring.times)]
    assert all(len(set(row)) == q for row in times[1:])
    fr = [[ring.encode(ring.power(x,p**i)) for x in elems] for i in range(f)]
    units = range(1,q)
    total_lines = largest = triples_checked = 0
    frobenius = []
    exponents = list(range(2,q+1))+[2**131+1]
    for m in exponents:
        vals = [ring.encode(ring.power(x,m)) for x in elems]
        passing = [x for x in units if plus[x][1] and vals[plus[x][1]]==plus[vals[x]][1]]
        triples = sum(plus[x][y]!=0 and vals[plus[x][y]]==plus[vals[x]][vals[y]]
                      for x in units for y in units)
        assert triples == len(passing)*(q-1)
        triples_checked += triples
        full = gcd(m,q-1)
        base = gcd(m,p-1)
        assert ((q-1)//full)%((p-1)//base)==0
        horizontals = Counter(vals[x] for x in units)
        assert set(horizontals.values()) == {full}
        for i, g in enumerate(fr):
            through = gcd(m-p**i,q-1)
            idx = (q-1)//through
            assert idx % ((p-1)//gcd(m-1,p-1))==0
            assert idx % ((q-1)//gcd(pow(m,f,q-1)-1,q-1))==0
            for slope in units:
                counts = Counter(minus[vals[x]][times[slope][g[x]]] for x in units)
                assert counts[0] in (0,through)
                largest_oblique = max((v for b,v in counts.items() if b),default=0)
                assert largest_oblique*(largest_oblique-1)<=q-2
                largest = max(largest,largest_oblique)
                total_lines += q-1
        if m in [p**i for i in range(1,f)]:
            assert len(passing)==q-2
            frobenius.append(dict(M=m,successful_unit_arguments_with_unit_successor=len(passing),
                                  base_index=(p-1)//gcd(m-1,p-1),
                                  field_linear_index=(q-1)//gcd(m-1,q-1)))
    return dict(p=p,f=f,q=q,polynomial=polynomial,exponents=len(exponents),
                tested_oblique_offset_graphs=total_lines,max_oblique_occupancy=largest,
                scaled_additive_triples=triples_checked,frobenius=frobenius)


# (X-1)^2*(X^2+2)
F = (2,-4,3,-2,1)


def base_unit_success(p,m):
    return sum((pow(t+1,m,p)-pow(t,m,p)-1)%p==0 for t in range(p))


def algebra_checks(p,ms):
    R = Algebra(p,F)
    # Distinct irreducible quotient degrees, independent of the nilpotent exponents.
    residual_roots = {t for t in range(p) if (t*t+2)%p==0}
    sizes = [p]*len({1}|residual_roots)
    if not residual_roots:
        sizes.append(p*p)
    # Count successes in the component fields, then compare to direct determinants.
    counts = []
    for m in ms:
        component = []
        for size in sizes:
            if size==p:
                component.append(base_unit_success(p,m))
            else:
                field = Algebra(p,(2,0,1))
                component.append(sum(field.difference(field.decode(x),m)==field.zero for x in range(size)))
        predicted = p**4 - (p**4//prod(sizes))*prod(q-s for q,s in zip(sizes,component))
        detected = scalar_zero = 0
        for j in range(p**4):
            b = R.difference(R.decode(j),m)
            detected += (R.norm(b)==0)
            scalar_zero += (b==R.zero)
        assert predicted == detected
        counts.append(dict(M=m,field_hits=component,zero_resultant=detected,zero_element=scalar_zero))
    nilpotent = tuple(c%p for c in (-2,2,-1,1))
    assert nilpotent!=R.zero and R.times(nilpotent,nilpotent)==R.zero and R.norm(nilpotent)==0
    return dict(p=p,distinct_component_sizes=sizes,cardinality=p**4,cases=counts)


def composite_checks(p,q,ms):
    R, Rp, Rq = [Algebra(v,F) for v in (p*q,p,q)]
    rng = Random(20261212)
    counts = Counter()
    for m in ms:
        for _ in range(128):
            a = tuple(rng.randrange(p*q) for _ in range(4))
            g = gcd(R.norm(R.difference(a,m)),p*q)
            expect = 1
            for ell,ring in ((p,Rp),(q,Rq)):
                if ring.norm(ring.difference(tuple(x%ell for x in a),m))==0:
                    expect *= ell
            assert g==expect
            counts[g] += 1
    return dict(modulus=p*q,hits=counts)


if __name__ == '__main__':
    fields = [(7,(0,1)),(31,(0,1)),(5,(2,0,1)),(7,(2,0,1)),(11,(1,0,1)),(3,(1,-1,0,1))]
    ms = [2,3,5,7,11,26,31]
    print(json.dumps(dict(fields=[field_checks(p,F0) for p,F0 in fields],
                          algebras=[algebra_checks(p,ms) for p in (3,5,7,11)],
                          composite=composite_checks(5,7,ms+[2**131+1])),indent=2))
```
