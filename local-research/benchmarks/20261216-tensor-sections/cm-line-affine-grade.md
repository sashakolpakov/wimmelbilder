# Affine verification of the base-field CM line experiment

The base-field program found one small ordinary sample where a two-line section alone gave the factor. On $344283083=18217\cdot18899$, seed 1, $\ell=5$, both prepared points had exact order five. Their respective affine coordinates were $(12543,1088)$ and $(1441,16390)$ on $Y^2=X^3-D^2X$; here $D=x_{\rm raw}^3-x_{\rm raw}$. Only the first point satisfied $x([2]Q)=-x(Q)$. The order gcd was the full modulus and the section gcd was **18,217**. No other seed on that input had a proper earlier gcd.

| Input panel | Screen covered | Seed trials | Moduli with any proper split | Moduli with a genuine section and no earlier split on any trial |
|---|---:|---:|---:|---:|
| 48 generated small products | 21 | 84 | 13 | 1 |
| 28 historical solved challenges | 16 | 64 | 0 | 0 |
| 28 newly generated size-matched products | 15 | 60 | 0 | 0 |
| 28 hard challenges | 11 | 44 | 0 | 0 |
| Sanity modulus 247 | 1 | 4 | 1 | 0 |

On the 48 small inputs, 24 trials at nine moduli already split at point preparation; 11 trials at four moduli had a proper torsion gcd. A proper final section appeared on nine trials at four moduli. Eight of the nine had a preceding proper torsion gcd on the same trial. The exclusive ninth was the $344283083$ example. The union across stages was 36 trials at 13 inputs. On the sanity modulus $247=13\cdot19$, three seeds had true order-five points at both primes and gave 13 from the section. The fourth seed gave 13 at point preparation.

After the 133-row modulus-only seal, a separate grader used PARI's elliptic-curve arithmetic at every known native prime, independently reconstructing the affine seed $(Dx_{\rm raw},D^2)$ and evaluating $Q,[\ell]Q,[a]Q$ on its actual curve. For every small or sanity prime it repeated all three evaluations with a separate ordinary affine chord-and-tangent implementation. In all 424 graded local records, the curve was smooth, no prepared finite point had normalized abscissa zero, and there were no disagreements with the modulus-only gcd fields. Neither an infinite prepared point nor a point of order $\ell$ appeared on any of the 128 eligible historical or 120 size-matched native records. The hard modulus-only rows have no factor-aware affine grade.

The base-field Kummer ladder can leave the valid projective chart when restarting at abscissa zero. For instance $(0,0)$ on $y^2=x^3-x$ is an actual point of order two, so $[5](0,0)=(0,0)$ is finite; the x-only ladder started at normalized zero returns the invalid projective pair $[0:0]$ for multiplier 5. Grading the true affine point avoids crediting that degeneracy as an order-five witness. The new quadratic protocol explicitly checks its restart abscissa and homogeneous charts.

The [modulus-only receipt](cm-line-section-blind.jsonl) has SHA-256 965a12ba3f10fef32a746849036a9c0ebae1709931fc0eded027c9cb565443b1. The [independent finite grades](cm-line-affine-grade.json) have SHA-256 c0e491e68295f9f323f4f879ee4cc16c09610645c2f7ed1d26327521a261bec5. Running the [grader](cm-line-affine-grade.py) requires python-flint and PARI/GP; it checks the sealed input digest before reading any grading factors.

