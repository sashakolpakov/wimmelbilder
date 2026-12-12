# Independent check of sharp Cartesian Jacobi frequency packets

For each odd block modulus \(m\), let \(K_m\) be its packet, with at most \(B=2F+1\) distinct addresses and supplied marks of modulus at most one. Write \(A_m(x)=\sum_{\nu\in K_m}w_m(\nu)\widehat\chi_m(\nu)e(\nu x/m)\). In one three-block row the exact restricted inverse transform has the form
\[
 \tfrac12\left(D_i+\eta_i\prod_{m\ {m in\ row}\ i} A_m(x)\right).
\]
Here \(D_i\) is the product of the three zero-frequency marks if all three packets contain zero, and vanishes otherwise. The soft rows and their frequency marks factor because all block moduli are pairwise coprime. The full interval reading sums the product of these row expressions over the odd physical integers in the interval. This accounts for the dyadic parity indicator. It applies to the stated congruence choices giving row numerators equal to one modulo four.

A row with any packet missing zero has no constant term. Its three packet centers contribute one additive carrier, leaving offsets bounded in magnitude by \(F\). Every other row has signed centers within \(F\) of zero, hence all its frequencies admit representatives of magnitude at most \(2F\). These rows can retain their constant terms in the polynomial amplitude. This gives one total carrier for all the forced rows combined. The normalized Jacobi Fourier coefficient on a general odd leading block has magnitude at most one. Each private prime endpoint contributes at most \(1/\sqrt\ell\) by its Gauss sum. Thus each row expression has magnitude at most \((1+B^3/T)/2\), giving the bound \(W2^{-t}(1+B^3/T)^t\) on the sum of an interval of integer length \(W\). For a forced row its numerator bound improves to \(B^3/T\).

The frozen protocol tested the coprime rows \((33,5,29)\) and \((49,53,101)\). A Euclidean Jacobi implementation directly evaluated the soft physical rows over their complete periods 4,785 and 262,297. Their full normalized FFTs provided a reference for direct expansion of the sharp Cartesian packet. Independent arithmetic prime-power lookups provided the input to the demodulated product and the polynomial evaluator. For the latter, centered geometric moments were computed by binary splitting of the odd progression and translating its power basis in each half. All four sign choices, both weight conventions and all four physical intervals were retained.

All 270 local transforms and 534,164 full-row coefficients were checked. On 256 packet readings the largest discrepancy from direct expansion was below \(4.51\cdot10^{-16}\) for the product and \(1.046\cdot10^{-14}\) for Taylor polynomials with geometric moments. A forced singleton gave absolute reading greater than \(5.31\cdot10^{-5}\). Both an incompatible singleton and a packet supported only on vanishing prime-square frequencies gave zero in the arithmetic implementation. These are floating-point comparisons on synthetic inputs with prespecified tolerance \(10^{-9}\). The analytic truncation bound calculated by the evaluator excludes floating-point roundoff.

Run the check with Python and NumPy, setting the BLAS thread count to one. The following SHA-256 hashes bind the protocol, implementation and recorded results.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| protocol.md | 3188 | fa920a167c4d1b97c6b234d94c1db6483b38da000d46cfab1c1157f1c937ae6a |
| check.py | 10878 | e109eba5b7fb5e0c0e051494c456ebee8618c0df2b415ce274a57d530cbad424 |
| results.json | 3276 | 9a0b6d36e27221deaf9056d6671b11c4781582a0f2ff61a5078695bcc84a9e03 |

Independent mathematical and numerical audit by the connected-relations research collaborator, 12 December 2026.
