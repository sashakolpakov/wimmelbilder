# Deriving global affine relations from a Boolean tree decomposition

Let written Boolean polynomial equations have a supplied tree decomposition. Every equation's variables belong to one bag, every variable occurs, and the bags containing it form a connected subtree. Write \(b\ge1\) for the largest number of variables in a bag. In \(2^{O(b)}\operatorname{poly}(\text{input size})\) bit operations one can compute a basis of **all affine equations valid on the global solution set**, together with derivations of squarefree degree at most \(b\). The coefficients and the derivations are over \(\mathbb F_2\), using \(x_i^2=x_i\). If there is a unique solution, these affine equations determine every bit. A separate collection of dense affine input equations increases the bag size bound by at most three times a computable intersection dimension on a supplied binary tree.

The local enumeration is the usual method of passing tables of compatible assignments along a tree. Related work gives compact extended formulations for bounded-treewidth constraint satisfaction. The argument below tracks what can be derived from the supplied Boolean polynomial equations, including an affine observable whose variables span many bags. [Kolman and Koutecký](https://arxiv.org/abs/1502.05361) · [Written syndrome messages](wimmelbilder/notes/syndrome-message-sharing.md) · [Degree-limited consequence computation](wimmelbilder/notes/incremental-quadratic-saturation.md)

## Proof of local exclusions

Assign each input equation to one containing bag. For an assignment \(a\) to a set \(B\), let \(\delta_{B,a}\) be the product of \(x_i\) for its one bits and \(1+x_i\) for its zero bits. If a word in a bag violates an assigned equation \(f=0\), multiplication by the literals of the bag derives \(\delta_{B,a}f=\delta_{B,a}=0\). Every intermediate squarefree polynomial uses only variables of that bag.

Across an oriented tree edge, compute the separator assignments which have a solution on the sending side. A sending bag word is impossible there if it violates its own equations or disagrees on a separator with every possible word in an incoming neighbor. These are complete reasons because the incoming components, once their overlaps with the bag are fixed, can be joined independently. A rejected incoming separator word already has an indicator proved zero. Multiplying it by literals of the extra bag variables gives the full word's indicator. To send a rejection across the outgoing edge, sum the excluded bag-word indicators over all assignments extending the outgoing separator word. As polynomials their sum is precisely its indicator, since \(x_j+(1+x_j)=1\) for every forgotten bit. All manipulations stay within degree \(b\).

An upward and a downward pass furnish both directions of every edge message. Testing each word against all directions now gives exactly the globally extendible bag words, and an indicator derivation for every other word. Empty separators are allowed. If the global solution set is empty, summing the indicators at one bag derives \(1=0\); multiplication by individual variables then yields a basis of all affine equations.

## Recovering all affine consequences from one linear system

For a nonempty instance, write \(L(x)=a_0+\sum_j a_j x_j\). Give every term to exactly one owner bag containing its variable, with the constant assigned to the root. Write \(g_v\) for the resulting partial expression at node \(v\). If \(L=0\) on all solutions, the sum of the terms owned by a subtree has a fixed value \(m_e(s)\) at each globally completable state \(s\) of its edge to the parent. Indeed, fix a completing exterior. Replacing the inside by any other legal filling at that same \(s\) gives a global solution and leaves the exterior subtotal unchanged. Set \(m_e=0\) on states with no completion. Use zero for the missing parent message at the root.

For node \(v\), the bag function
\[
 g_v(x)+m_{\mathrm{parent}}(x_{\mathrm{sep}})+
                 \sum_{e\ {\rm to\ children}} m_e(x_{\mathrm{sep}(e)})
\]
vanishes at every globally extendible word there. Every Boolean function on a bag is the sum of the indicators of the words where it equals one. Hence its zero equation is a sum of proven bag exclusions. Adding these bag equations over the entire tree cancels each separator table twice and gives \(L=0\) as a polynomial identity in the calculus. The table functions may be nonlinear. For example, if the adjacent bags assert \(a=s_1s_2\) and \(b=s_1s_2\), the separator subtotal for the global relation \(a+b=0\) is \(s_1s_2\).

To discover the relations, make the \(a_j\) and completable separator-table entries unknowns. For every globally extendible bag word impose the displayed bag equation. The linear solution space projects exactly to the valid coefficient vectors, by the two implications just proved. Gaussian elimination yields a basis of this projection along with corresponding message vectors. Each local polynomial or table has at most \(2^b\) entries. The number of linear equations and unknowns is polynomial in the written input and \(2^b\), and the certificate can reuse previously derived local exclusions. Thus the bound charges both discovery and output of a basis and its derivations. A generic degree-\(b\) closure that writes all monomials on \(n\) variables has the different upper bound \(n^{O(b)}\).

## Additional dense affine constraints

Suppose the local equations have the preceding decomposition on a rooted binary tree, and the input also requires \(Hx=t\). Use Gaussian elimination to reject inconsistent linear constraints, including an affine derivation of the contradiction. Otherwise assign the column of each variable to one bag containing it. For a node \(v\), let \(S\) be the variables owned anywhere in its subtree. The possible contribution \(H_S x_S\) under the linear equations alone belongs to
\[
 D_v=\operatorname{im}H_S\cap(t+\operatorname{im}H_{\bar S}).
\]
Every value in this affine intersection has such a linear completion. Its dimension \(w_v\) is \(\dim(\operatorname{im}H_S\cap\operatorname{im}H_{\bar S})\). Compute a particular value, a basis of the direction space, and \(w_v\) original row indices on which this space projects injectively. The selected coordinates \(u_v\) parametrize \(D_v\) bijectively. Denote the affine inverse by \(J_v\). All these operations are polynomial in the written matrix and tree. At the root \(J_{\rm root}=t\) is a constant with zero state bits. [Intersection of column spans and exact target compatibility](../morerumor/MIXED_PLACE_SEPARATORS.md)

At each node impose the vector of affine equations
\[
 J_v(u_v)=H_{\mathrm{owned}(v)}x_{\mathrm{owned}(v)}
                                  +\sum_{c\ {\rm child\ of}\ v}J_c(u_c).
\]
Keep this equation at the root. Every original solution uniquely determines the selected coordinates of its true partial sums. Conversely the link equations force each \(J_v\) to be the true partial sum, bottom-up, and the root enforces \(Hx=t\). A link bit occurs only in two adjacent enlarged bags. With \(w=\max_v w_v\), the new maximum bag size is at most \(d=b+3w\), and the expanded system has polynomial written size. The preceding algorithm computes affine consequences in the original bits by retaining only those coefficient vectors with zero link coefficients. Its total work is \(2^{O(b+w)}\operatorname{poly}(\text{input size})\). This width is measured for all included linear rows, even those with large original support.

There is also a degree statement on the **original** variables. Replace each \(u_v\) by its actual selected coordinates of \(H_Sx_S\). Each new link equation then becomes affine and vanishes on the nonempty affine solution space of \(Hx=t\), hence is a linear combination of its input rows, constants included. Substitution preserves Boolean identities and never raises squarefree degree. Multiplication by a substituted affine form is a linear combination of the previous polynomial and its original-variable multiples. Thus the filtered rule that takes their joint span before imposing the degree cap derives the substituted step at degree \(d\). The original local equations remain available. This supplies an original-coordinate degree certificate even if expanded polynomials would cost \(n^{O(d)}\) to write. The faster work bound uses bag tables and the specified affine substitution as its certificate representation.

The theorem takes the tree, the equations, and the linear readouts as input. Its bounds depend on their measured bag sizes and cut dimensions. A width bound proved before adding an output or a hash needs to be checked again on the augmented system.
