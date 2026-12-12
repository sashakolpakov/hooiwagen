# Searching families of artificial symmetries at a split prime

Given an affine family of multipliers with \(a\) field parameters, one can list every bounded vector obeying a modular symmetry up to \(s\) coefficient errors in \(n^{O(1+a+s)}\operatorname{poly}(S)\) bit operations at polynomial energy. This includes all field values of the parameters and errors. The algorithm constructs the coefficient polynomials for the [representative-prefix search](ALGEBRAIC_CHART_SEARCH.md#keeping-all-represented-words-in-a-polynomial-basis). On the single-prime benchmark every bounded word admits some multiplier with \(O(\log n)\) errors. Selecting a small family containing a multiplier for a shortest word remains open.

## Native input and a transitive artificial substitution

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and let \(p\)
be a prime with \(p\equiv1\pmod{2n}\). The input supplies \(\omega\in\mathbb F_p\)
of order \(2n\). Put
\[
 P=(p,X-\omega),\qquad q(f)=\sum_{i<n}f_i^2,\qquad
 \mathcal R=\{\omega^{2j+1}:0\le j<n\}.
\]
The objective is to recover nonzero integer words \(f\in P\) with \(q(f)\le B\).
Write \(R_B=\lfloor\sqrt B\rfloor\), \(A=2R_B+1\), and assume
\[
                              2R_B<p.                    \tag{1}
\]
Thus the bounded integer alphabet \(\{-R_B,\ldots,R_B\}\) has distinct labels
in \(\mathbb F_p\). Native budgets \(B=\operatorname{poly}(n)\) and
\(p=2^{n/4+O(1)}\) satisfy (1) for sufficiently large \(n\).

Set \(h=\omega^2\). Multiplication by \(h\) is one cycle on \(\mathcal R\).
The substitution
\[
 \sigma_h:R/pR\longrightarrow R/pR,\qquad f(X)\longmapsto f(hX)
\]
is an algebra automorphism, since \(h^n=1\). It is an artificial **modular**
substitution; an integral lift preserving the original energy is unnecessary.

Suppose the input supplies an affine multiplier family
\[
 u(T;X)=u_0(X)+\sum_{\alpha=1}^{a}T_\alpha u_\alpha(X)
                \quad\text{in }(R/pR)[T_1,\ldots,T_a],           \tag{2}
\]
and a coefficient support \(J\subseteq\{0,\ldots,n-1\}\), \(|J|=s\).
We search all bounded native words for which some common
\(T\in\mathbb F_p^a\) satisfies
\[
       \sigma_h f-u(T)f=\sum_{j\in J}E_jX^j
                         \quad\text{in }R/pR.                 \tag{3}
\]
The \(E_j\in\mathbb F_p\) are unknown and unrestricted. The actual integral
defect may be dense or arbitrarily large; only its residue has this support.

## An explicit chart including all phase and error values

Introduce the \(a+s\) shared variables \(T_\alpha,E_j\). Start with
\(V_\omega=0\) and propagate around the root cycle, omitting the closing edge:
\[
 V_{h\rho}=u(T;\rho)V_\rho+\sum_{j\in J}E_j\rho^j.                \tag{4}
\]
Every \(V_\rho\) is an explicit polynomial in these same variables. There are
**no seed variables**: the native congruence supplies \(f(\omega)=0\), and
the substitution visits every root. If the supplied multiplier family is
polynomial of parameter degree at most \(\Delta\), a safe degree bound is
\[
                           d=1+(n-1)\Delta.                    \tag{5}
\]
In particular \(d\le n\) for affine families. Recover coefficient outputs by
the inverse split Fourier transform
\[
 F_i(T,E)=\frac1n\sum_{\rho\in\mathcal R}\rho^{-i}V_\rho,
                         \qquad 0\le i<n.                     \tag{6}
\]
These also have degree at most \(d\). The identity follows from
\(n^{-1}\sum_{\rho\in\mathcal R}\rho^{j-i}=\mathbf1_{i=j}\) for \(0\le i,j<n\).

Every actual solution of (3) is represented by (4)--(6), at its actual phase
parameters and actual error coefficients. Omitting the closing equation
only enlarges the image. No inverse multiplier is used: zeros of
\(u(T;\rho)\), exceptional parameters and rank drops are included.

## Simultaneous equations and rooted forests

More generally supply root permutations \(g_1,\ldots,g_t\), affine multiplier
families \(u_\ell(T)\) sharing \(a\) parameters, and supports \(J_\ell\). Put
\(s=\sum_\ell |J_\ell|\). The equations are
\[
 f(g_\ell\rho)=u_\ell(T;\rho)f(\rho)
                  +\sum_{j\in J_\ell}E_{\ell,j}\rho^j.          \tag{7}
\]
Choose a directed out-spanning tree in each orbit of the generated root
action. An orbit containing a supplied known root value needs no seed; give
each other orbit one seed variable. Propagate (7) only on tree edges.
With \(b\) unanchored orbits, the resulting chart has
\[
                             q_{\rm par}=a+s+b                 \tag{8}
\]
variables and degree at most (5). Each error coefficient is shared across
all occurrences of its equation, rather than being independent at each
root. Tree edges are traversed forward, so no division is needed.

For the single transitive substitution \(X\mapsto hX\), \(b=0\) and
\(q_{\rm par}=a+s\). For genuine Galois substitution \(X\mapsto X^5\), the
root action has two orbits; the native anchor leaves one seed. Adding
\(X\mapsto X^{-1}\) connects the orbits and removes that seed as well.
All omitted equations are checked at the end.

## Paid search, branch count, and exact membership

Apply the representative-prefix algorithm to the \(n\) polynomial outputs
\(F_i\) and the \(A\)-element integer alphabet. The coefficient space has
dimension at most
\[
                M=\binom{q_{\rm par}+n(A-1)d}{q_{\rm par}}.     \tag{9}
\]
For coordinate \(i\) and label \(v\), use the indicator polynomial
\(\prod_{w\ne v}(F_i-w)\). Extend retained prefix products and keep a basis
**subset of those original products with their actual word labels**.
At a parameter representing a bounded word, exactly its true prefix
evaluates nonzero. It therefore survives every basis selection. Intermediate
lists and the final candidate list have size at most \(M\).

Constructing and expanding the chart, then searching it, costs
\[
                    \operatorname{poly}(S,n,t,A)M^{O(1)}.     \tag{10}
\]
The input size \(S\) includes all supplied coefficients and circuits.
Finite-field arithmetic has polynomial bit cost in \(\log p\). The bound
charges expanded polynomial degree, not merely circuit length or \(\log d\).

For each retained word check nonzeroness, original integer energy, and the
original native congruence. For the **exact structured-class list**, also
check phase membership. Once \(f\) is fixed, the coefficients outside
\(J_\ell\) of
\[
 \sigma_\ell f-u_{\ell,0}f-\sum_\alpha T_\alpha u_{\ell,\alpha}f
\]
are affine linear equations in the shared \(T\in\mathbb F_p^a\).
Gaussian elimination decides existence and supplies a phase witness.
This tests the original equations, including omitted tree/closing edges.
An algebraic-closure parameter is not silently treated as an
\(\mathbb F_p\)-parameter.

With \(H\) supplied family/forest choices and support budgets
\(s_1,\ldots,s_t\), unknown supports multiply the cost by at most
\[
                    H\prod_{\ell=1}^t
                         \sum_{j=0}^{s_\ell}\binom nj.         \tag{11}
\]
Known supports have no such factor. For \(B,d=\operatorname{poly}(n)\),
\(M=n^{O(q_{\rm par})}\). A polylogarithmic total number of parameters,
and a quasipolynomial family count, give quasipolynomial total cost.
When \(q_{\rm par}=O(\log^*n)\), the cost is
\(n^{O(\log^*n)}\operatorname{poly}(S)\), under corresponding bounds in (11).

For general polynomial multiplier families, one may omit exact phase
membership and retain all candidates passing the original lattice/energy
checks. These are valid original witnesses and include every represented
minimum. This gives minimum recovery under coverage, but not exact
membership in a polynomial family.

## Every bounded witness admits a small-prefix modular defect

There is an unconditional existential statement with an **unrestricted**
multiplier. Let \(0\ne f\in R\), \(q(f)\le B\), and let \(k\) be its number
of zeros in \(\mathcal R\). Irreducibility of \(X^n+1\) over \(\mathbb Q\)
makes \(N_{\mathbb Q(\zeta)/\mathbb Q}(f)\) a nonzero integer. The distinct
split primes at these zeros divide \((f)\), so
\[
 p^k\mid N(f),\qquad
 |N(f)|\le
 \left(\frac1n\sum_{\rho^n=-1,\ \rho\in\mathbb C}|f(\rho)|^2\right)^{n/2}
 =q(f)^{n/2}\le B^{n/2}.
\]
Consequently
\[
                         k\le\frac{n\log B}{2\log p}.          \tag{12}
\]
Interpolate a polynomial \(e\in\mathbb F_p[X]\), \(\deg e<k\), satisfying
\[
                   e(\rho)=f(h\rho)
                           \quad\text{at every zero of }f.   \tag{13}
\]
If \(k=0\), use \(e=0\). At every other root put
\[
                 u(\rho)=\frac{f(h\rho)-e(\rho)}{f(\rho)};
\]
at zeros of \(f\), choose \(u(\rho)\) arbitrarily. Split interpolation gives
\(u\in R/pR\), and (13) ensures
\[
                              \sigma_h f-u f=e.
\]
Thus every bounded witness has a modular defect on the **known first
\(k\) coefficient positions**. For \(p=2^{n/4+O(1)}\) and
\(B=\operatorname{poly}(n)\), \(k=O(\log n)\). One may use the single larger
known prefix of size
\(\min(n,\lfloor n\log B/(2\log p)\rfloor)\), avoiding any guesses of the
zeros or support. For a native word, \(f(\omega)=0\), hence \(k\ge1\).

This constructs the multiplier only if \(f\) is already known. Allowing
all \(n\) multiplier coefficients as parameters supplies coverage but
does not make (9) quasipolynomial. The remaining problem is an input-derived
small dictionary of low-dimensional families containing an appropriate
multiplier for at least one minimum.

## Why independent random offsets do not supply that family

Fix \(f\ne0\) and suppose it has \(k\le s\le n\) roots in \(\mathcal R\).
For a uniformly random \(u\in R/pR\), the residual
\(e=\sigma_h f-u f\) has its \(k\) root values fixed by (13); its other
\(n-k\) root values are independent uniform field elements. There are
\(p^{n-k}\) equally likely residuals. Evaluation of degree-\(<s\)
polynomials on the \(k\) zero positions is surjective, with kernel
dimension \(s-k\), by Vandermonde interpolation. Exactly \(p^{s-k}\)
such errors are compatible. Therefore
\[
        \Pr_u[\deg(\sigma_h f-u f)<s]=p^{s-n}.                \tag{14}
\]
Here degree means the unique coefficient representative of degree \(<n\);
the zero polynomial is included.

Let a fixed affine parameter family have at most \(p^a\) elements, and add
a uniform independent offset in \(R/pR\). A union bound over the family
gives at most \(p^{a+s-n}\) probability of covering this particular \(f\).
This remains valid if the fixed family depends on the native input, but
it must be independent of the random offset.

The number of shortest nonzero vectors of any \(n\)-dimensional Euclidean
lattice is at most \(3^n\): disjoint open balls of radius \(\sqrt\mu/2\)
around minimum vectors fit in the ball of radius \(3\sqrt\mu/2\).
If all these minima have \(k\le s\), the probability that the random-offset
family covers **any minimum** is at most
\[
                              3^n p^{a+s-n}.                 \tag{15}
\]
For native \(p=2^{n/4+O(1)}\) and \(a+s=\operatorname{polylog}(n)\), this
is exponentially small in \(n^2\). Arbitrary independent shifts therefore
do not turn existential coverage into a uniform small-family constructor.

## Two comparisons sharing an unknown error

At \(n=4,p=17,\omega=2,h=4\), impose \(f(hX)=t f(X)+z\) and \(f(h^2X)=h^2f(X)+c z\) over \(\mathbb F_p\), with the same error \(z\). For \(c=5\) the exact list at energy five is \(\pm(2-X)\). For \(c=2\) it is empty even though each comparison separately admits \(2-X\). The implementation builds the common tree polynomial, runs the coefficient-prefix basis search and verifies all equations by linear algebra. The ordinary integer ball independently gives the native minimum five. [Exact joint replay](../code/experiments/modular_symmetry_search.py)

A further construction chooses comparisons from previously known words and composes changes of tree before imposing an energy cap. [Repeated modular cuts](REPEATED_MODULAR_CUTS.md)
