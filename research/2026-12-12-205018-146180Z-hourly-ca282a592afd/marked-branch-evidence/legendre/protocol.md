# Legendre common-right-component controls

Frozen before the new extension-field or fiber experiments, 12 December 2026.

This records exact known-field controls of a mathematical common-component claim. The fields and their characteristics are explicit reference inputs. It is not an extraction algorithm over an unfactored composite ring, and no measured work is presented as a factoring cost.

An earlier exploratory, unsaved command already checked the base-field fixtures `(p,n)=(5,5),(7,7),(5,15),(5,25),(7,21)` at `lambda=2`. Those cases are retained as disclosed regressions, not retrospectively preregistered discoveries. Before any new mathematical run, this protocol adds `(5,35),(7,35)` and four non-base-parameter fixtures: `(5,5),(5,15),(5,25)` over `F_25=F_5[a]/(a^2-2)`, and `(7,7)` over `F_49=F_7[a]/(a^2-3)`, each with `lambda=a`. Only library-constructor introspection preceded this registration.

The script will implement rational functions with exact finite-field polynomial arithmetic, using Python FLINT solely as the polynomial backend. It will implement the Legendre group law directly, retaining the parity-normalized triple `x_i=F_i(x), y_i=y H_i(x), b_i=y C_i(x)`. Binary addition gives `F=F_n` and `G=x(x-1)(x-lambda) H_n C_n`. No numerical square root of the input curve ordinate is chosen.

For every fixture, compute `W=F_(n/p)^p` with the known grading characteristic. Independently compute the characteristic-index pair and remove its exponent multiples of p, without taking roots of coefficients, to obtain `U,V`. Require exact rational-function identities `F=U(W)` and `G=V(W)`, degrees `deg(F)=n^2`, `deg(G)=2n^2`, `deg(W)=n^2/p`, and regular marked values `W(0)=0`, `W(1)=1`, `W(lambda)=lambda^p`, `W(infinity)=infinity`. Check also `F(lambda)=lambda` and `G(lambda)=0`. Every extension fixture must have `lambda^p != lambda`.

Explicitly grade the shared-fiber pitfall at the marked point 0: compare the gcd of the reduced numerator polynomials of F and G with the numerator of W. Require divisibility by the latter but strictly greater gcd degree, and report multiplicities/degrees; equality of the two output values at a marked input is not extraction of the normalized component value. At the outer level, scan every element of the fixed field in canonical coefficient order, omitting poles, and record all degrees of the common numerator gcd for `U(X)=U(t), V(X)=V(t)`. Require at least one degree-one regular fiber. This is a finite forward grade, not a uniform generic-fiber algorithm.

Results will be sorted deterministic JSON with fixture parameters and all exact checks. Run the completed script twice in fresh Python processes and compare complete stdout byte for byte. Freeze code, output, README and a SHA-256 manifest. Any failed assertion or changed fixture will be disclosed before revising this protocol; no silent fixture search is authorized.
