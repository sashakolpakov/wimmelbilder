# Exact translation extrema for a modular rotation

Let \(n\ge2\), let \(s\) be a unit modulo \(n\), and let \(0\le H,K\le n\) be integers. Write \([z]_n\in[0,n)\) for the canonical residue. Define
\[
 F(t)=\#\{0\le j<K:[t+sj]_n<H\}.
\]
Both \(\min_t F(t)\) and \(\max_t F(t)\), over all integer phases modulo \(n\), can be computed exactly in deterministic bit work polynomial in the input lengths. The same holds on any specified nonempty cyclic interval of phases. The algorithm uses Euclidean division and integer prefix sums. Its work has no numerical factor \(n,H,K\). When \(H=0\) or \(K=0\) the result is zero. When \(K=n\) it is \(H\), and when \(H=n\) it is \(K\). For \(n=1\) use the direct answer \(HK\).

## Computing the extrema

For the remaining cases let \(b=s^{-1}\bmod n\). Increasing \(t\) by one admits a term whose previous residue was \(n-1\) and removes a term whose previous residue was \(H-1\). Each such term, if present, has a unique index modulo \(n\). Thus
\[
 F(t+1)-F(t)=f([-bt]_n),\qquad
 f(X)=\mathbf1_{\{[X-b]_n<K\}}-\mathbf1_{\{[X+b(H-1)]_n<K\}}.       \tag{1}
\]
This is a step function on a constant number of half-open integer intervals, obtained by splitting the two cyclic intervals at zero. Compute the initial value from
\[
 F(0)=\sum_{j=0}^{K-1}\left(
 \left\lfloor\frac{sj}{n}\right\rfloor-
 \left\lfloor\frac{sj-H}{n}\right\rfloor\right).
\]
Each ordinary affine floor sum has a polynomial-bit Euclidean algorithm: reduce its slope and intercept modulo the denominator, summing the removed affine part, then interchange the counts of points below the remaining line. For slope \(0<a<n\), intercept \(0\le v<n\) and summation length \(K>0\), put \(J=\lfloor(a(K-1)+v)/n\rfloor\). The reduced sum is \(KJ-\sum_{i=1}^J\lfloor(ni-v+a-1)/a\rfloor\). Zero slope or an empty summation ends the recurrence. The new denominator is \(a\), and slope reduction performs the Euclidean step.

It remains to find the minimum and maximum prefix sums of the word
\[
             f(0),\ f([a]_n),\ldots,f([(n-1)a]_n),\qquad a=[-b]_n.
\]
Include the empty prefix. The full prefix returns to \(F(0)\), so including it does not change either extremum. The following construction works for any unit rotation step and any explicit partition into \(k\) intervals carrying integer letters.

Store for a word its length, sum, least prefix sum and greatest prefix sum. Concatenating two words adds their lengths and sums. Its least prefix sum is the smaller of the first minimum and the first sum plus the second minimum. Use the larger of the analogous maxima. The empty word has four zero entries. Consequently a word repeated a binary number of times has a computable record by repeated squaring.

For current modulus \(n>1\), if \(a>n/2\) replace \(X\) by \([-X]_n\), the step by \(n-a\), and the stored letter function by its reflection. This preserves the chronological word starting at zero. An old interval \([l,h)\) reflects to the cyclic integer interval \([1-h,1-l)\bmod n\), of length \(h-l\). Split at zero if needed. A full-length interval stays the whole domain. After reflection \(1\le a\le n/2\).

Starting from \(0\le r<a\), the orbit visits \(r,r+a,\ldots\) as long as the ordinary integer is less than \(n\). The next residue after this block is \([r-n]_a\), again in \([0,a)\). The letters of the block come from the old intervals in increasing order. The number from an old interval \([l,h)\) equals
\[
                 \left\lceil\frac{h-r}{a}\right\rceil
                 -\left\lceil\frac{l-r}{a}\right\rceil .            \tag{2}
\]
For a cut \(c\), \(\lceil(c-r)/a\rceil=\lfloor c/a\rfloor+\mathbf1_{r<[c]_a}\). Thus all counts in (2) are constant between successive residues modulo \(a\) of the old cuts, **including \(n\)**. Partition \([0,a)\) by those residues and its two endpoints. For each resulting interval form one new letter by concatenating the indicated powers of the old letters. The original chronological word is the concatenation of the new letters in rotation order for modulus \(a\), step \([-n]_a\), starting at zero. Indeed the returns visit every \(r\bmod a\) once by coprimality, and their blocks partition the old residues according to their residue modulo \(a\). At modulus one, the sole stored letter encodes the entire original word.

Each reduction at least halves the modulus. Reflection adds at most one interval, and reduction to the residues of the cuts adds at most one more. Hence the number of intervals at any depth is \(O(k+\log n)\). Sorting the cuts, evaluating (2), and powering and concatenating the letters therefore take polynomially many integer operations in \(k,\log n\). Encoded word lengths are at most the original \(n\), since each nonempty letter expands into a contiguous block of its orbit word. Sums and prefix bounds have \(O(\log(n+1)+\log(2+\max|f|))\) bits. Adding the outer minimum and maximum to \(F(0)\) proves the full-cycle claim.

To limit the phase range, retain the concatenations as a straight-line program with lengths and the four records. Binary powers are stored as repeated doublings and concatenations. This gives polynomially many binary nodes and polynomial depth. A contiguous substring aggregate is found by descending the two boundary paths and using stored records for every fully covered subtree. For \(0\le u\le v<n\), use the first \(u\) letters to obtain \(F(u)\). Add the minimum or maximum prefix sum of letters in positions \([u,v)\) to obtain the corresponding extremum on phases \(u,\ldots,v\). A cyclic wrap requires two such intervals. Individual prefix sums or a phase attaining an extremum can likewise be recovered by descent, assigning a tie to either child.

## What the phase measures in a canonical rectangle

Consider a dyadic graph modulo \(M\) with base label \(c_0=[x+\beta y]_M\). On a regular chart site of multiplicity \(n\), the represented \(y\)'s form one class modulo \(P=M/n\). Inversion takes that class to one class of \(x\)'s with the same multiplicity. For \(n>1\) the regular-site valuation rule implies \(\beta\) is odd, because an even base slope has derivative of valuation zero. This includes a saturated dyadic cylinder with multiplicity greater than one. The same description is immediate at a singleton. [Joint folded-label compiler and exact conditional fibers](compiling-joint-folded-labels-at-arbitrary-dyadic-slopes.md)

Let \(x_*,y_*\in[0,P)\) be the two low residues. The actual words are \(y=y_*+Pj\), \(x=x_*+Pi\) with \(0\le i,j<n\) and
\[
            i=[t-\beta j]_n,\qquad
            t=\left[\frac{c_0-x_*-\beta y_*}{P}\right]_n .
\]
The quotient is integral. For physical half-open integer intervals \([A_x,B_x),[A_y,B_y)\subseteq[0,M)\), including intervals ending at \(M\), the retained \(x\) indices start at \(i_0=\lceil(A_x-x_*)/P\rceil\) and end before \(i_1=\lceil(B_x-x_*)/P\rceil\). Define \(j_0,j_1\) in the same way for \(y\). All these endpoints are in \([0,n]\). The exact count on this site is \(F([t-\beta j_0-i_0]_n)\) for slope \(s=-\beta\) and lengths \(H=i_1-i_0,\ K=j_1-j_0\). Given a specific chart record, its low residues can be recovered by the cited inverse routine and the count by two floor sums. An empty physical interval gives zero.

There is also a bound uniform in the unknown low residues, without visiting the individual records of a stratum. Put \(H_-=\lfloor(B_x-A_x)/P\rfloor,\ H_+=\lceil(B_x-A_x)/P\rceil\), and define \(K_-,K_+\) from \(y\). The actual numbers \(H,K\) are between their respective endpoints. Since \(F\) is nondecreasing in either length at a fixed phase, compute the minimum for \((H_-,K_-)\) and the maximum for \((H_+,K_+)\). These two integers enclose every actual count with that multiplicity, at polynomial cost in the written slope and \(\log M\). There are at most \(1+\log_2 M\) possible dyadic multiplicities. When lengths are known, use them directly. The computed extrema are sharp over the modeled translations. The canonical low residues may realize only some of those translations.

Knowing \(c_0\) can narrow this range even before recovering \(x_*,y_*\). The unshifted phase is \(\lfloor(c_0-\beta y_*)/P\rfloor\bmod n\), since \(x_*=[c_0-\beta y_*]_P\). The two floors at \(y_*=0,P-1\) therefore bound a lifted integer interval of possible phases. Reduce it modulo \(n\), taking the whole circle if it contains at least \(n\) integers. Independently, \(i_0\) is either \(\lfloor A_x/P\rfloor\) or \(\lceil A_x/P\rceil\), and the corresponding two choices for \(j_0\) follow from \(A_y\). Shifting the phase interval by the at most four possible values of \(-\beta j_0-i_0\) gives a certified superset. On its union use the same smaller lengths for the lower bound and larger lengths for the upper bound.

One geometric consequence uses the minimum for varying \(H\) and fixed \(K>0\). The least \(H\) for which that minimum is positive equals the largest circular spacing of the residues \(0,s,\ldots,(K-1)s\bmod n\), including the closing gap. Indeed an empty run between consecutive occupied residues has length their spacing minus one. This spacing is therefore available by binary search in \(O(\log(n+1))\) calls, including \(K=1\) and \(K=n\). For a fiber with \(n>1\), set \(1\le k\le n/2\). The \(2k\) possible reference reindexings \(1-k,\ldots,k\) yield such a gap \(G\) for their multiples by \(\beta\bmod n\). Given any real \(0\le u<1\), some reindexing \(h\) satisfies \(|u-h|\le k\) and the circular distance of \(\beta u\) from \(\beta h\bmod n\) is at most \(G/2\). Taking \(u=y_*/P\) compares the physical orbit with the reference orbit \(Y=Pj,\ X=[c_0-\beta Pj]_M\) after a single common reindexing. The simultaneous circular coordinate discrepancies are at most \(kP\) in \(y\) and \(GP/2\) in \(x\). These aspect-dependent bounds and the translation extrema are finite rotation calculations. Neither requires enumerating the represented words.
