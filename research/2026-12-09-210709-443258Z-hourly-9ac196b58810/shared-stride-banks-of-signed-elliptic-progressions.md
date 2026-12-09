# Shared-stride banks of signed elliptic progressions

Let \(n>1\) be odd, let \(E:y^2=x^3+ux+v\) have unit discriminant modulo \(n\), and supply an affine point \(P\) with unit ordinate. Write \(o_p\) for the order of its reduction at a prime \(p\mid n\). Supply a common signed binary stride \(D\) and \(R\) written progressions
\[
             s_{i,k}=A_i+Dk,\qquad 0\le k<K_i,\qquad 1\le i\le R,
\]
where \(K_i\ge0\). Omit the scalar zero from every mask. Put \(K=\sum_iK_i\), \(L=\lceil\log_2(2n)\rceil\), and let \(\lambda\) bound the bit lengths of the written integers and of \(R\).

There is a deterministic algorithm returning a tag \(i\), an in-mask index \(k\), and a divisor \(g>1\) of \(n\) such that
\[
                   o_p\mid A_i+Dk\quad\text{for every }p\mid g,
                                                               \tag{1}
\]
or certifying that no such tagged index exists. Its bit work is
\[
                 \widetilde O\!\left((R+\sqrt K)
                                    \operatorname{poly}(L,\lambda)\right).
                                                               \tag{2}
\]
The bound includes exact signed masks, higher prime powers, and saturated gcds. A verified proper factor discovered during the computation may instead be returned immediately when factoring is the requested output.

The [single-progression source](signed-elliptic-progression-search-by-ordinate-interpolation.md), 12551 bytes, SHA256 \(\texttt{195032b934dc61c9e0ae13e5b2c51e8d79e3997f29204c96ac1ffcdd57467b03}\), supplies signed ordinate interpolation and its composite-ring safeguards. Applying it separately costs a sum of square roots. The improvement here shares one baby list and its ordinate interpolants across all offsets, while retaining the short final prefix of every progression.

## One baby list, including the short final masks

Empty progressions are discarded. If \(D=0\), test the nonzero \(A_i\)'s directly by division polynomials. Otherwise remove each possible zero scalar, splitting its progression into at most two pieces and retaining the original tag and index offset. This changes neither \(K\) upward nor \(R\) by more than a factor two. All remaining scalar differences are nonzero.

Choose a positive integer baby width \(b\). Choose a positive binary integer \(C\) large enough that every index below is positive, for example
\[
           C=1+\max_i|A_i|+2|D|(\max_iK_i+b).
\]
Use the common babies and tagged giants
\[
 \beta_j=C-Dj\quad(0\le j<b),\qquad
 \alpha_{i,\ell}=C+A_i+D\ell b .
                                                               \tag{3}
\]
The difference \(\alpha_{i,\ell}-\beta_j=A_i+D(\ell b+j)\) is exactly the requested scalar. For each \(i\), its \(\lfloor K_i/b\rfloor\) full blocks permit every \(j<b\). If \(r_i=K_i\bmod b\) is positive, add one last giant and permit only \(0\le j<r_i\). Thus there are at most
\[
                      G\le \sum_i\lfloor K_i/b\rfloor+R       \tag{4}
\]
tagged giant records. Their bit lengths are \(O(\lambda)\). Repeated giant values may be cached, but their tags and masks remain distinct.

Work on a current divisor \(m\mid n\), initially \(m=n\). Binary division-polynomial evaluation identifies indices reducing to infinity at every prime of \(m\), or produces affine coordinates, or exposes a proper divisor. A proper divisor \(g\) permits recursion on \(g,m/g\) with the same original lists. These children may share prime bases when \(m\) has powers; this is harmless because (1) is a residue-field statement. The products of leaf moduli equal \(n\), so there are at most \(L\) leaves. An actual tagged hit found on any child is valid for the original problem.

Among babies marked infinity retain the smallest original \(j\). An infinity giant matches a prefix of length \(r\) exactly when this minimum is less than \(r\), with \(r=b\) for a full block. If only one side of a comparison is infinity it cannot match. This handles the infinity records without scanning every prefix.

For finite babies, sort canonical abscissas. Within an equal-abscissa group compare ordinates with one representative. As in the cited source, ordinates differing from both global signs expose a proper gcd. Otherwise keep the **minimum original baby index for each identical signed point**. Put the first sign at each abscissa in one list and the optional opposite sign in a second list. In either list the canonical abscissas are distinct.

Keeping the minimum preserves every prefix mask: a signed point occurs among the original \(j<r\) if and only if its retained representative does. The two lists are then ordered by these retained original indices. No arbitrary representative or abscissa-sorted prefix is substituted for the actual mask.

## One ordinate interpolant per sign list

For a sign list with representatives \((X_j,Y_j)\), form
\[
          F(Z)=\prod_j(Z-X_j),\qquad
          B(Z)=\sum_j\frac{Y_j}{F'(X_j)}
                                \frac{F(Z)}{Z-X_j}.          \tag{5}
\]
First test all \(F'(X_j)\) for invertibility modulo \(m\). A nonunit derivative yields a nonunit difference between two distinct canonical abscissas; a scan of that single row gives a proper divisor and a restart. This also handles a derivative gcd equal to \(m\). After this check, every two retained abscissas in the list are distinct modulo every prime of \(m\), and (5) is legal over the composite ring.

The same \(B\) works for **every** baby prefix. For a prefix length \(r\), only the product
\[
                         F_r(Z)=\prod_{j<r}(Z-X_j)           \tag{6}
\]
changes, where \(j\) denotes retained original indices. For a finite giant \((X_\alpha,Y_\alpha)\),
\[
             \gcd\bigl(m,F_r(X_\alpha),Y_\alpha-B(X_\alpha)\bigr)>1
                                                               \tag{7}
\]
holds exactly when that giant matches an allowed baby at at least one residue prime. At such a prime the root in the full list is unique. Thus the full-list ordinate interpolant gives its correct ordinate even though the first test uses a smaller root set. A separate prefix interpolant is unnecessary.

Build a binary product tree with leaves in retained original-index order. A permitted prefix is a disjoint union of \(O(\log(2b))\) tree nodes. For its giant, test (7) with each node product in place of \(F_r\). The disjunction is exact, including when different nodes match at different primes. Evaluate \(B\) once at every finite giant.

At a successful node, keep the gcd in (7) and descend its product subtree using gcds with the child evaluations. At least one child retains a prime witness. The resulting leaf gives its actual baby index and hence the original tagged index \(k\). A saturated successful gcd \(m\) is handled in exactly the same way; no prime label needs to be chosen in advance. One may finally return
\[
        \gcd\bigl(n,\psi_{|A_i+Dk|}(P)\bigr)
   \quad\text{or}\quad
        \gcd\bigl(n,\psi_{|A_i+Dk|}(P)^L\bmod n\bigr).        \tag{8}
\]
The latter retains the full prime powers at every covered base. Both certify (1).

## Shared product evaluation and total work

For full blocks, evaluate the root product \(F\) at all their giants by one multipoint remainder tree. For final prefixes, attach each queried giant to its \(O(\log(2b))\) prefix nodes and batch the queries separately at each node. At one tree depth, node degrees sum to at most \(b\), and the number of assigned tail queries is at most \(R\). The sum of their fast monic multipoint costs is therefore \(\widetilde O(b+R)\). Summing over the logarithmic number of depths preserves this soft bound.

The full-block queries, the one full-list ordinate interpolation and its evaluations, sorting, division-polynomial coordinates, and gcd tests cost
\[
           \widetilde O\!\left(
              \left(b+\sum_iK_i/b+R\right)
                                  \operatorname{poly}(L,\lambda)\right).
                                                               \tag{9}
\]
All polynomial divisions used for evaluation are monic. The only interpolation inverses are the already certified units \(F'(X_j)\). A successful subtree descent or a single derivative-failure scan has at most linear additional cost in \(b\). The modulus-restart tree adds only a polynomial factor in \(L\).

For \(K>0\), choose \(b=\lceil\sqrt K\rceil\), obtaining (2). Oversized babies when many progressions are very short are harmless: their construction is bounded by \(\sqrt K\), while the written \(R\) records are charged separately. The case \(K=0\) is empty. This is a bit bound over \(\mathbb Z/n\), not a field-arithmetic bound that hides divisions by unknown nonunits.

## All tagged hit patterns and positive weights

The same batch can return the existence bit for every written progression: continue evaluating all tagged queries instead of stopping at the first success. This adds no new polynomial inventory. Run parallel prefix bisections to find the first hit of every nonempty mask. Each round consists of at most \(2R\) common-stride pieces whose total lengths are at most \(K\), so (2) pays a whole round.

Use the full-support gcd in (8) on each found index. If it is a proper divisor of the current component, split that component into the two coprime prime-support parts and restart the parallel searches there. Otherwise every base of that component hits the same first index. Search all strict suffixes in parallel for the second hit and split in the same fashion. The single-progression proof then applies separately to each nonzero contiguous piece, retaining its original tag: no second hit means a singleton; two common first hits \(k_0<k_1\) imply the exact local period \(k_1-k_0\), since a smaller period would force an intervening hit. An empty search gives an empty pattern. The excluded scalar-zero hole is never crossed in this period argument.

At most \(L-1\) proper prime-support refinements occur. There are \(O(\lambda)\) bisection rounds per refinement, and the masks retain their common stride. Thus one obtains at most \(2RL\) finite index progressions describing all tagged hit sets, with the same bound (2) multiplied by a polynomial in \(L,\lambda\). Internal raw-modulus restarts remain those already paid above; the outer support splits are coprime and retain full prime powers. No supplied prime count is needed.

This also gives exact normalized sampling with arbitrary nonnegative written rational weights \(w_i\) on the tags, charging their bit lengths. Choose a listed hit progression with probability proportional to \(w_i\) times its cardinality, draw a uniform index there, and accept with probability \(1/c_i(k)\), where \(c_i(k)\) is the number of listed progressions of that same tag containing the index. Each eligible tagged index then has weight exactly \(w_i\). The mean number of trials is at most the number of prime-support components, hence at most \(L\). Zero weights are omitted and an empty positive support is detected.

For \(D\ne0\), if tags overlap as scalar masks, dropping the tag gives the law whose weights add across the written masks. To sample uniformly from their distinct scalar union instead, use all weights one and divide by the total number of listed progressions containing the proposed scalar; this costs at most \(2RL\) mean trials. For \(D=0\), coalesce the directly tested nonzero \(A_i\)'s before a uniform scalar-union draw. These operations use written progression membership tests. They do not infer an exact signed union count by cancelling overlapping masks.

## Public multipliers and CRT descriptions

A written positive multiplier \(H\), factored or otherwise, is incorporated by replacing every scalar by
\[
                              H(A_i+Dk).                    \tag{10}
\]
The common stride becomes \(HD\), and only \(\log H\) enlarges the index bit length. Use the original point \(P\), so no goodness assumption on \([H]P\) is needed. At a base \(p\), the hit condition is exactly divisibility of \(A_i+Dk\) by \(o_p/\gcd(o_p,H)\). Constructing \(H\) and writing its bits are separate costs; an exponentially long least common multiple is not an admissible short input.

For example, if a wheel \(W\) is explicitly expanded into \(R\) permitted residues and clipped to one integer interval, those classes are common-stride progressions of stride \(W\). Formula (2) charges \(R\) and the sum of their actual class lengths. A factored description of \(W\), or a compact Boolean condition on its local residues, does not by itself supply this residue list or its elliptic root products.

Canonical index reduction modulo \(W\) is also not equality of elliptic points unless \([W]P=O\). In a CRT-digit description, the integer carries therefore remain in the scalar indices. The fixed-dimensional lattice tools for additive phases do not supply a product of division-polynomial values at those indices. The present theorem acquires shared written progression masks and their normalized hit sampling; it does not acquire a quarter-cost covering of the unknown local orders or an all-input \(L_n[1/4,O(1)]\) factoring algorithm.
