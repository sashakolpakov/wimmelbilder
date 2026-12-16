# Frozen quadratic-diagonal and Jacobi-torus repeat

Run both formulas on the full original vertical-section input manifest in its written order. This includes 247, 48 generated small products, and 28 historical/hard/size-matched triplets with the four structured smooth-successor inputs inserted at their original positions. The solver receives only $n$. Use scale one and precisely $c=1,2,3$.

For the curve section let $u^2=10+6\sqrt5,\ v^2=10-6\sqrt5$ and $s=uv$ with $s^2=-80$. Write $a=c^4-20c^2-80$. Record the gcd of $a$ with $n$ as a setup test. On unit $a$ form
$$Z=\frac{2(c^4+20c^2-80+4c^2s)}{a}.$$
At $L=\operatorname{lcm}(1,\ldots,8192)$ and $E=(n^4-1)L$, compute the scalar norm $\operatorname N(V_j(Z)-2)$, using one ordinary Lucas recurrence in the quadratic algebra for each of the two exponents. Here $V_j(x)$ is the $j$-th Lucas trace. Implement the second by $V_{n^4-1}(V_L(Z))$. Save both raw quadratic traces, both gcds and CPU times.

For the separate one-seed ordinary torus reuse the original smooth-successor archive procedure and numerator exactly. From its archived SHAKE rejection stream keep the first $x$ with Jacobi symbol $(x^2+1\mid n)=-1$, charging any proper denominator gcd as an early hit. Put $t=2(x^2-1)/(x^2+1)$ and report the single $\gcd(V_{\operatorname{oddpart}(L)}(t),n)$. No extra multiplier or doubling scan is part of this comparator.

After sealing the second pass, verify every proper divisor by exact division. On the small controls, compare the diagonal residues to direct quartic powers at these same clocks and also to the original sealed $B=256$ diagonal; the norm signs are opposite. Keep each source's factors, setup counts, timings, and structured successes separate.

