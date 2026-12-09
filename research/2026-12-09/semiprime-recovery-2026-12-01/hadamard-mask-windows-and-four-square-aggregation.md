# Short mask sequences and the four-square analogy

## What holds at a prescribed width

The [short-interval theorem](/Users/sasha/butson_towers/manuscripts/hadamard_orders_in_short_intervals.tex) gives, for every sufficiently large integer \(n\), a real Hadamard donor of order \(h=n+d\) with \(0<d\le 2^{C3^{\log^* n}}\). Keep \(n\) columns. With all \(h\) rows the rectangular sign matrix has column Gram \(hI_n\). Delete \(d\) rows as well to obtain an \(n\)-square \(A\). Writing \(D\) for the deleted rows of the retained columns gives
\[
 A^{\mathsf T}A=hI_n-D^{\mathsf T}D .
\]
The diagonal is \(n\). Every off-diagonal magnitude is at most \(d\), and at least \(n-d\) squared singular values equal \(h\). The remaining directions need their own estimates. For example, deleting one row and one column from a Hadamard matrix of order \(n+1\) leaves one singular value equal to 1 and the other \(n-1\) equal to \(\sqrt{n+1}\). The short-interval estimate is asymptotic. A power-of-two donor covers any finite width if a larger number of extra readings is affordable.

A separate [construction at widths divisible by four](/Users/sasha/butson_towers/theory/README.md:342) permits a prescribed pairing of pixel positions, with \(H^{\mathsf T}H(e_i+e_j)=n(e_i+e_j)\) for every pair. Thus the transpose applied to the complete noiseless signed scan \(Hx\), divided by \(n\), recovers each pair sum exactly. This applies to arbitrary scene intensities \(x\).

**Full-scan conditioning at every sufficiently large integer width.** There is a stronger construction from the same donor. Normalize the order-\(h=n+d\) Hadamard matrix by \(\sqrt h\) and partition it into blocks \(U,V,W,Z\), with \(U\) of size \(d\times d\). For \(d<\sqrt h\), the submatrix orthogonalization of Alexeev, Jasper and Mixon gives a real orthogonal \(Q=Z+W(I-U)^{-1}V\) with entries of magnitude at most \(1/(\sqrt h-d)\). Put \(a=\sqrt h-d\), and independently round each entry to a sign with mean \(aQ_{ij}\). The expected operator norm of the rounding error is at most \(E=\sqrt{2(n-a^2)\log(2n)}+(2/3)\log(2n)\), since each row and column has total variance \(n-a^2\). Hence one sign matrix has singular values in \([a-E,a+E]\). With the local manuscript's gap \(d=n^{o(1)}\), this yields condition number at most \(1+n^{-1/4+o(1)}\) at every sufficiently large integer \(n\). This concerns the full repaired and rounded scan. For the raw 7,571 crop the smallest singular value is exactly one. Independent of the local donor theorem, their Theorem 1 gives condition number tending to one at every integer width using earlier donor bounds. [Local donor theorem](/Users/sasha/butson_towers/manuscripts/hadamard_orders_in_short_intervals.tex:76) · [Alexeev, Jasper and Mixon, Theorem 1 and Lemmas 3–4](https://arxiv.org/html/2511.14653v2#S2)

## Two-pixel displacements in a short scan

Assume a static registered one-dimensional profile and a boundary of known contrast \(\Delta\ne0\). Moving the boundary two pixels changes the signal by \(\pm\Delta(e_j+e_{j+1})\). In a signed reading, the ideal difference is zero when the two column signs disagree and has magnitude \(2|\Delta|\) when they agree. For a sequence of surviving readings the squared Euclidean separation is \(4\Delta^2\) times the number of agreements. This measures the differential signal. Individual photon counts, the common brightness channel, registration uncertainty and noise require a physical observation model.

Suppose the inner products of adjacent columns have absolute value at most \(d\). In a uniform random permutation of the \(n\) rows, the probability that some cyclic window of length \(k\le n\) can lose all responses to some two-pixel step after at most \(r<k\) dropped readings is at most
\[
 n(n-1)\binom{k}{r}\left(\frac{1+d/n}{2}\right)^{k-r}.
\]
Indeed each adjacent pair has at most \((n+d)/2\) disagreeing rows. For any specified \(k-r\) positions in the cyclic window, their distinct rows form a sample without replacement. All disagree with probability at most the indicated power. Union over the exceptional \(r\) positions, the \(n\) starts and the \(n-1\) spatial pairs. In particular the nearby-donor construction admits an ordering with a response to every such step in every \(O(\log n)\) consecutive readings, for any fixed erasure allowance. This is an existence result for a freely laid-out mask order and a specified signal difference.

### The saved order-7,572 matrix

I checked the [packed sign matrix and layout](/Users/sasha/butson_towers/artifacts/hadamard-7572/README.md). The packed sign-bit SHA256 was bc3cb6fca9243a6ef01c82de2a446080c8866e0f30d76c0f23ef0508ae5e2e9b. Columns are adjacent in file order, without spatial wrap. For a stride \(a\) coprime to 7,572, the time ordering is row \(aj\bmod 7572\), with cyclic time windows. The table gives the minimum number of responding signed readings over all 7,571 spatial pairs and all 7,572 time starts.

| Row stride | 16 readings | 17 | 21 | 22 | 32 | 64 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 1 | 3 | 9 |
| 7 | 0 | 1 | 1 | 1 | 2 | 9 |

For each spatial pair I summed the Boolean row-agreement sequence over circular sliding windows. A second calculation intersected packed row-disagreement bitsets across consecutive times. The longest invisible stretches were 21 and 16, respectively. I selected stride 7 in a small search over coprime strides. At length 32, the native ordering tolerates two arbitrary erasures while retaining at least one response, and stride 7 tolerates one. These are exact properties of the recorded masks under the stated model. Performance with physical motion, photon noise and optical implementation costs remains to be measured.

### The 7,571 crop

Deleting the last row and column, keeping the native row order and wrapping time at 7,571, gives minima of 0, 1 and 3 responding readings at window lengths 21, 22 and 32. The calculation covers every time start and all 7,570 adjacent spatial pairs. I verified these minima both by sliding counts and by an independent bitset computation of the sets of pairs responding at least one, two, three or four times. The 32-reading two-erasure guarantee survives the crop.

There is also a full-scan bound for any \(n\)-column crop of a donor of order \(h=n+d\). If an intensity difference \(x\) has support of size at most \(k\), then for the \(d\) deleted rows \(D\), Cauchy–Schwarz gives \(\|Dx\|^2\le dk\|x\|^2\). Thus \((h-dk)\|x\|^2\le\|Ax\|^2\le h\|x\|^2\). For \(h=7572,d=1,k=2\) the deleted reading removes at most \(2/7572\) of the squared separation of any such pair of scenes, even though the crop has a smallest singular value of 1. This is a noiseless energy comparison with the same retained columns and all donor readings.

## Direct transfer to four squares

The [short-ordinate construction](prime-power-scales-and-constant-sparse-ordinate-readings.md) gives a separate application of signed mask readings to factoring. On one of a polynomial number of public scales, between one and 24 primitive points occur on each tested conic with at most one exception. The bins are their positive half-ordinates. Deterministic short Walsh scans recover these integer histograms if their signed counts are supplied. Computing the counts from the public integer is the outstanding acquisition problem.

For every sufficiently large \(m\) and every integral \(z\) of squared length \(m\), the [four-track construction](/Users/sasha/butson_towers/theory/proofs/cyclic_zero_correlation_zone.md) gives a word \(F(x)\in\{\pm e_0,\dots,\pm e_3\}\) with sum \(z\) and combined cyclic autocorrelation zero at every nonzero displacement up to \(b\gg m\log\log m/\log m\) in magnitude (using the representatives \(-b,\ldots,b\)). Thus nearby shifted templates in the expanded space are exactly orthogonal. Summing all sites of any shift returns the same four-vector \(z\).

Take odd \(m=N\), as in the [four-square twin criterion](uniform-four-square-and-orthogonal-twins.md). For any signed mask on the sites, even one chosen from the current word, the four-vector \(w=\sum_x\epsilon_x F(x)\) satisfies \(w\equiv z\pmod2\). Consequently \(z\cdot w\equiv \|z\|^2\equiv1\pmod2\). Every such signing with the same channel labels therefore gives a nonorthogonal aggregate. Allowing omissions changes the parity condition. If a subset \(S\) has aggregate \(w=\sum_{x\in S}F(x)\) with \(\|w\|^2=N\) and \(w\perp z\), then \(|S|\ge\lceil\sqrt N\rceil\) and \(|S^c|\ge\lceil\sqrt{2N}\rceil\), by the triangle inequality applied to \(w\) and \(z-w\). This measures the number of occupied sites. A compressed description could use fewer operations. Acquiring a compact mask or channel change that yields a factor-revealing twin at the required rate remains open.

## Shared pointing jitter on the exact matrix and its crop

Consider two candidate edges of known contrast \(\Delta\) separated by two pixels. At each exposure both candidates undergo the same displacement in \(\{-1,0,1\}\). The displacement may vary between exposures. This gives three possible adjacent column pairs at an interior location. The signed reading differs by \(2|\Delta|\) for every allowed displacement precisely when all four signs covering these pairs agree. Thus a cyclic window with at least \(g\) such readings retains a response after any \(g-1\) erasures. With different unknown pointing offsets under the two hypotheses, a shift of \(+1\) for one and \(-1\) for the other can give identical edges. An on/off implementation of the signed metric uses simultaneous complementary channels or matched exposures with the same registration.

I checked the stored order-7,572 matrix and the 7,571 crop obtained by dropping the last row and column. The spatial quadruples stay inside each row, and time wraps at the tested order \(n\). Stride \(a\) uses row \(aj\bmod n\) at time \(j\). The entries below are minima over every interior quadruple and every time start, with the original column signs.

| Width | Row stride | 128 readings | 256 readings | Shortest window guaranteeing three responses |
|---|---:|---:|---:|---:|
| 7,572 | 1 | 0 | 2 | 341 |
| 7,572 | 7 | 2 | 11 | 132 |
| 7,571 | 1 | 0 | 2 | 341 |
| 7,571 | 7 | 2 | 11 | 152 |

One computation took sliding sums of the indicator that four adjacent signs agree. A second unpacked individual columns directly, recorded the cyclic times \(t_i\) of agreement for each quadruple, and took the maximum of \(t_{i+g}-t_i\) over all \(i\) and quadruples. This maximum is the shortest window guaranteeing \(g\) responses. Both computations used the packed matrix identified above. These are exact ideal signed contrasts. The edge displacement changes the total amount of bright material. The [equal-light strip experiment](cyclic-strip-short-window-distance.md) controls for total light by translating a strip of fixed width. Photon-counting error and absolute pointing estimation need their own models.

There is also an every-width consequence for freely laid-out masks with unnormalized column inner products of magnitude at most \(d\). A change of column signs preserves this bound. Keep the first three column signs and choose each successive one to make the sum over rows of the product of the newest four column signs nonnegative. On a row with four entries \(v_1,\dots,v_4\),
\[
 8\,\mathbf 1_{\{v_1=v_2=v_3=v_4\}}
 =1+\sum_{a<b}v_av_b+v_1v_2v_3v_4 .
\]
Each interior quadruple of an \(n\)-row square therefore has at least \((n-6d)/8\) robust readings. If \(d=o(n)\), a uniformly permuted row order has positive probability of detecting every interior two-pixel displacement in every cyclic window of length \(O(\log n)\), with any fixed number \(e\) of erasures. The union bound for failure is at most \(n(n-3)\binom{k}{e}[1-(n-6d)/(8n)]^{k-e}\) for a window of length \(k>e\). The construction permits freely choosing the spatial column signs and temporal order. A layout that requires all rows to be translates of one physical mask imposes an additional constraint.

For the exact stored square, the greedy column signs raise the minimum full-scan number of four-equal readings from 920 to 948. At stride seven the minimum in 256 readings falls from 11 to 10. Full-scan optimization and short-window scoring can rank the same two layouts differently.
