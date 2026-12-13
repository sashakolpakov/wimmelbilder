# Drawing the sign outcome of the first Fourier harmonic

For the shifted parity product in the accompanying article let C be its first Fourier cosine moment, n=pq with 3≤p<q. The elementary interference experiment with outcomes +1,-1 and expectation C is itself exactly simulable with expected polynomial bit work on the unfactored input. It supplies a single random bit.

The article gives
\[
 P_-=(1-C)/2=\frac{(n-1)(p+q)}{2(n+1)(p-1)(q-1)}
 <\frac{1/p+1/q}{2(1-1/p)(1-1/q)}\le 2/p.
\]
Draw a uniform binary ticket U in [0,1). Trial-divide until the least prime appears, with an early positive exit as follows. After clearing through R, if U>2/R, return +1. On finding p compare U to the exact rational P_- and give the indicated sign. Correctness follows from p>R at any clearance. A test of the next integer j occurs with probability at most min(1,2/(j−1)), giving O(log n) expected trial divisions. Lazy rational-ticket comparisons have polynomial expected bit cost; alternatively test the bound only at dyadic R, at O(log n) possible stages. The squarefree semiprime promise is as in the article.

The factor readout from the cosine moment requires an estimate of its mean with absolute error 1/(8n). The sampler makes no such numerical estimate. The credited independent checks of the exact expression and the two-sided perturbation are in the article's finite protocol.
