# Full Gaussian quartic symbols on rational moduli

The missing squarefree determinant digit records \(s(N)=\#\{p\mid N:p\equiv5\pmod8\}\bmod2\). For a full rational denominator in the Gaussian quartic symbol, the split and inert primes contribute different exponents. The resulting symbol at \(1+i\) is determined by \(N\bmod16\). The general complex numerator has a paid reciprocity evaluation, and its square is an ordinary rational Jacobi symbol. [The determinant digit](orbit-parity-of-the-binary-norm-count.md)

## The local product over the rational denominator

Write \([a/b]_4\) for the Gaussian quartic Jacobi symbol, defined at an odd Gaussian prime \(\pi\) by reduction of \(a^{(\operatorname{Nm}\pi-1)/4}\), and multiplicatively over denominator primes. Here \(N\) is odd and squarefree, and numerators are assumed coprime to the denominator in \(\mathbb Z[i]\). The symbol depends on the denominator ideal. In particular \([a/N]_4=[a/N^*]_4\), where \(N^*=(-1)^{(N-1)/2}N\equiv1\pmod4\) is the primary rational associate.

At a split rational prime \(p=\pi\bar\pi\), conjugation gives
\[
 [\alpha/p]_4=[\alpha/\pi]_4[\alpha/\bar\pi]_4
 =\frac{[\alpha/\pi]_4}{[\bar\alpha/\pi]_4}.           \tag{1}
\]
At an inert prime \(p\equiv3\pmod4\), Frobenius on \(\mathbb F_{p^2}=\mathbb Z[i]/(p)\) is conjugation, and thus
\[
 [\alpha/p]_4\equiv
       (\bar\alpha/\alpha)^{(p+1)/4}\pmod p.           \tag{2}
\]
For a rational numerator both expressions are one. In (2) this is also because the exponent \((p^2-1)/4\) is a multiple of \(p-1\) and the rational residue lies in \(\mathbb F_p^\times\).

For \(\alpha=1+i\), the split ratio in (1) is the quartic symbol of \(i\), giving \(i^{(p-1)/4}\). In (2) the ratio is \(-i\), giving \(i^{-(p+1)/4}\). With \(p^*=p\) at split primes and \(p^*=-p\) at inert primes, both are \(i^{(p^*-1)/4}\). Each \(p^*\) is one modulo four. For integers \(a,b\equiv1\pmod4\), \((ab-1)/4\equiv(a-1)/4+(b-1)/4\pmod4\), so
\[
                  [1+i/N]_4=i^{(N^*-1)/4}.            \tag{3}
\]
The square counts primes in classes three and five modulo eight, and equals \((2/N)\). For example, \(21\) and \(85\) are both five modulo sixteen and have the same full symbol at \(1+i\), while their prime-residue pairs modulo eight are \(\{3,7\}\) and \(\{1,5\}\). If every prime is split, (3) squared does give \((-1)^{s(N)}\), already paid by \((2/N)\) under that promise.

There is an exact square identity for every Gaussian numerator:
\[
                       [\alpha/N]_4^2=(\operatorname{Nm}\alpha/N).       \tag{4}
\]
The right side is the ordinary rational Jacobi symbol. At split primes, square the two local symbols and use that conjugation fixes their quadratic values, giving the quadratic symbol of \(\alpha\bar\alpha\) modulo \(\pi\). At an inert prime, \(\alpha^{(p^2-1)/2}=(\alpha\bar\alpha)^{(p-1)/2}\) in the residue field. Thus (4) holds even when \(\alpha\) is chosen using \(N\). If the numerator is a nonunit in the quotient by \(N\), both symbols vanish, and \(\gcd(\operatorname{Nm}\alpha,N)>1\) detects this case.

## The reciprocal numerator computation

Write \(\alpha=i^j(1+i)^e\gamma\), with \(\gamma\) odd and primary. Exponent removal and normalization use only Gaussian arithmetic. The quartic reciprocity sign for \(\gamma,N^*\) is one because \(\operatorname{Nm}(N^*)=N^2\equiv1\pmod8\). The supplementary unit law is \([i/N^*]_4=i^{-(N^*-1)/2}\). Combining this law with (3) gives the paid formula
\[
              [\alpha/N]_4=i^{(e-2j)(N^*-1)/4}[N^*/\gamma]_4.          \tag{5}
\]
The last symbol takes the written Gaussian numerator part as its denominator. The Gaussian Euclidean reciprocity algorithm evaluates it in polynomial bit work in the written input size, removing the ramified factor and normalizing between remainder steps. It needs no Gaussian prime decomposition of \(N\) or \(\gamma\). The square in (4) can be evaluated directly by rational Jacobi arithmetic. The full symbol can carry more than this square. For example, at \(\gamma=-1+2i\) its value records the quartic character of \(N^*\bmod5\), with the identification \(i\mapsto3\) in that quotient. [Bach and Sandlund, §7, equations (17)–(20) and the Gaussian algorithm](https://arxiv.org/pdf/1807.07719#page=13)

## Scope of the fixed-numerator obstruction

For each fixed \(\alpha\), (5) is determined by \(N\bmod 16\operatorname{Nm}(\gamma)\), since the residue of \(N^*\) modulo \(\gamma\) is determined by its residue modulo \(\operatorname{Nm}(\gamma)\). For a fixed finite list, take a common multiple \(L\) of these moduli. Choose units \(R,c\bmod L\) with \(R\equiv5\pmod8\), \(c\equiv3\pmod8\), both one modulo the odd part of \(L\). This is possible by CRT. Dirichlet's theorem supplies primes in each of the pairs of classes \((1,R)\) and \((c,Rc^{-1})\) modulo \(L\). The resulting semiprimes are all \(R\bmod L\), with unordered prime residues \(\{1,5\}\) or \(\{3,7\}\) modulo eight. Their bits differ, while every symbol in the fixed list agrees. This existence argument imposes no balance condition or prime-search bound. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)

The same fixed-list observation covers a numerator obtained by evaluating a fixed Gaussian polynomial at \(N\), which reduces modulo \(N\) to its constant term. An unrestricted numerator chosen using the full integer is outside this argument. Formula (5) evaluates such a query, but supplies no way to choose a query whose value extracts \(s(N)\).
