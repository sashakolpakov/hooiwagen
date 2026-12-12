# Conditional moments on one original-lattice box

Let the current affine lattice be \(x=x_0+Uz\), where the columns of \(U\) are an integral lattice basis and \(z\in\mathbb Z^D\). The original congruences are built into this presentation. For a split-prime ideal, for example, an integer kernel basis enforces evaluation zero at the original prime on every record. Let \(G\) be the positive definite rational physical metric, let \(B\) be a squared-energy cap, and put \(q=3^t\) for \(t\ge1\).

One box of distinct original words contains every word through \(B\). On that same box one can price any number of affine linear equations modulo \(q\), together with \(b\) scalar quadratic equations modulo \(q\) and an integral monomial weight of degree \(k\). The cost per monomial is \(q^{\min(k,D)+b+O(1)}\) times polynomial bit work in the written input and the degree. An additional partially clipped coordinate costs at most one factor of \(q\). All the conditions and the weight refer to the same physical word. The box can also contain words above the cap.

## Constructing the box

Write \(A=U^t G U\), \(c=-A^{-1}U^tGx_0\), and \(B_\perp=(x_0+Uc)^tG(x_0+Uc)\). Completing the square gives
\[
 x^tGx=B_\perp+(z-c)^t A(z-c).
\]
If \(B<B_\perp\) the physical ball is empty. Otherwise every affordable point satisfies
\[
 |z_i-c_i|^2\le(B-B_\perp)(A^{-1})_{ii}.
\]
Compute outward integral bounds by rational arithmetic and integer square roots. Extend each interval to have positive length divisible by \(q\), counting both endpoints. The endpoints have polynomial bit length. Choose the box once for all masks, bins and moment orders at this cap. A common box at the largest tested precision also works at every divisor of that precision. Injectivity of the basis gives one record per word in the box. If the source omits zero, test its unique possible coordinate vector and subtract its weight whenever it meets the queried conditions.

## Integer weights and coordinate prefixes

Consider a monomial \(\prod_i z_i^{d_i}\) and mark the coordinates with \(d_i>0\). To price a coordinate prefix, first substitute all fully specified integer coordinates into the equations and weight, and check their bounds. Mark each further coordinate whose interval is partially clipped. Let \(h\) be the number of marked coordinates left. For every one of their \(q^h\) assignments of residues, append the corresponding linear pin equations. At a marked site with residue \(r\), its factor is
\[
 W_i(r)=\sum_{v\in [L_i,H_i]\cap(r+q\mathbb Z)}v^{d_i}
\]
on the clipped interval, using \(d_i=0\) for an unweighted mark. If the first term is \(a\) and the progression length is \(N\), compute this sum as \(\sum_{j=0}^{d_i}\binom{N}{j+1}\Delta^j[(a+qv)^{d_i}]_{v=0}\). An empty interval contributes zero. Every untouched coordinate has exactly \((H_i-L_i+1)/q\) lifts of each residue. Multiply the residue-solution count by these untouched factors and the marked factors. Summing across assignments is exact even for signed weights.

For a lexicographic prefix in basis coordinates, arbitrarily many known whole digits can be substituted before the computation. Binary subdivision of the next interval introduces at most one partial coordinate. Independent clips on many unfinished coordinates carry their respective residue costs. A physical linear congruence is pulled back by \(x=x_0+Uz\). A physical interval inequality requires a separate price unless it is one of the controlled coordinate restrictions.

## Solving the linear equations

Work over \(R=\mathbb Z/q\). A constraint modulo \(3^a\) for \(a\le t\) can be multiplied by \(3^{t-a}\) to give a constraint in \(R\). Use Smith reduction on the full augmented set of linear rows, including the pins. One implementation pivots at an entry of least ternary valuation, scales its unit part to one, and clears its row and column by invertible operations in \(R\). Apply the row operations to the right side and retain the column change of variables. A zero row must have right side zero. At a nonzero diagonal \(3^{v_i}\) the right side must be divisible by \(3^{v_i}\). These tests decide linear consistency.

In Smith coordinates, each constrained variable has the form \(y_i^0+3^{t-v_i}w_i\), with \(w_i\) running modulo \(3^{v_i}\). For a free variable use \(v_i=t\) and \(y_i^0=0\). Equivalently allow every \(w_i\) to run over all of \(R\) and divide all resulting counts by the common multiplicity \(L=\prod_i3^{t-v_i}\). Composing with the inverse coordinate change gives an affine parametrization \(z=z_*+Tw\). Thus the number of linear conditions enters the matrix work. It adds no independent frequency loops.

## Quadratic conditions and exact arithmetic

Let the scalar conditions be \(Q_j(z)=e_j\) in \(R\) and put \(\zeta=\exp(2\pi i/q)\). After the linear solve the exact number of residue solutions is
\[
 \frac{1}{Lq^b}\sum_{\lambda\in R^b}\sum_{w\in R^D}
 \zeta^{\sum_{j=1}^b\lambda_j(Q_j(z_*+Tw)-e_j)} .
\]
Orthogonality of the scalar additive characters proves the identity. It applies to affine quadratic polynomials with singular or indefinite quadratic parts. Each frequency gives one quadratic polynomial \(w^tCw+u^tw+v\). Since two is a unit, take \(C\) symmetric. Diagonalize by congruence over \(R\). Choose the least valuation of a nonzero entry of the remaining symmetric block. If all diagonals have larger valuation, an off-diagonal entry \(C_{ij}\) attaining the least valuation gives a diagonal pivot of that valuation at \(e_i+e_j\). Every remaining cross entry is divisible by this pivot in \(R\), so an invertible shear eliminates it. Transform the linear term throughout and retain any zero diagonal positions.

The inner sum is now \(\zeta^v\prod_i\sum_{w\in R}\zeta^{a_iw^2+b_iw}\). Each scalar factor can be computed by tallying its \(q\) phases. A zero quadratic coefficient gives \(q\) for a zero linear coefficient and zero otherwise. Arithmetic in \(\mathbb Z[X]/(1+X^{q/3}+X^{2q/3})\) gives an exact integer after the stated divisions. Enumerating the \(q^b\) frequencies and doing this polynomial-in-\(q\) arithmetic gives the claimed bound. For all target tuples at once, compute the spectrum once and apply the inverse transform one coordinate at a time, in \(O(bq^{b+1})\) ring operations. A field-valued quadratic equation with many base-ring coordinates must charge the number of scalar conditions it imposes.

A written polynomial costs the sum over its monomials. A physical polynomial of degree \(k\) expands after pullback into at most \((D+1)^k\) terms per original monomial. The \(j\)-th power of the physical energy has degree \(2j\). Bit lengths of the coefficients and lift sums include these degree factors and the logarithms of the box widths. Thus polylogarithmic \(k,b,t\) and quasipolynomially many written terms give quasipolynomial total work. Large input heights enter through their bit lengths. A conditional box count of zero excludes the corresponding affordable bin. A positive box count still requires the original energy test to establish occupancy of a particular shell.

## Checks on original lattices

The reference implementation handles \(q=3\) and one scalar quadratic. It convolves the three output bins after a single diagonalization on the kernel, retaining radical linear terms. Twelve direct comparisons through dimension eight, an inconsistent linear system, and power sums on a 134-bit interval check the arithmetic. At degree 64, \(p=67073\) and \(\omega=1266\), the basis and offset enforce the original prime equation. Seventeen independent affine equations leave 47 free residue coordinates. A degree-three monomial and a clipped third coordinate leave 44 free. An independent recurrence in physical coordinates agrees in all three bins. [Run the affine-box replay](../code/experiments/affine_box_gauss.py)

At degree eight and \(p=337\), the same principle can be combined with the multiplicity of each candidate orbit. Jointly priced moments at two trits certify all lower grades empty and leave one orbit at energy six. A physical check in its affine fiber recovers a shortest word. [Native joint trit selector](NATIVE_JOINT_TRIT_GRAMS.md)
