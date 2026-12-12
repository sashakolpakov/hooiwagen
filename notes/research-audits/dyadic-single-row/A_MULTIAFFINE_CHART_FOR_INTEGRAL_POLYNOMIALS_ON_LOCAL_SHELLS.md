# A multiaffine chart for integral polynomials on local shells

Let \(L\) be an integral unimodular lattice of rank \(N\), with squared norm \(q\). Fix an integer grade \(c\) and \(k\) independent integral linear readings with nonempty integral affine fiber \(A=x_0+K\). Suppose \(N-2k\ge16\). If the grade parity occurs on \(A\), choose \(x_0\) of that parity and put \(K_e=\{v\in K:q(v)\in2\mathbb Z\}\) and \(A'=x_0+K_e\). The index of \(K_e\) in \(K\) is at most two. At an odd prime one can use \(A\) directly, including when the grade parity fails at two.

Write \(W_h(A')\) for the image of the integral coefficient polynomials of total degree at most \(h\) in the rational quotient by \(q-c\), in integral affine coordinates of \(A'\). Let \(F\) be a rational class of degree at most \(h\) that takes integral values on every point of the exact grade in \(A'(\mathbb Z_p)\). Then
\[
     p^{b_p(h)}F\ \in\ W_h(A')\otimes\mathbb Z_p,\qquad
     b_p(h)=\max_{\substack{0\le\nu_i\le h\\\sum_i\nu_i\le3h}}
                 \sum_i v_p(\nu_i!).
\]
Indices of a finite tuple can be padded by zeros. In particular, for \(p>h\) the class has an integral coefficient representative over \(\mathbb Z_p\). Transport to \(A\) adds at most \(h\) to the dyadic exponent if the parity sublattice has index two. For incompatible parity the odd-prime assertion still holds and the dyadic localization is unrestricted. The result concerns the entire local quadric at the specified grade, including grades below the global minimum.

## An integral parameterization

Primitivity of \(K\) implies that the radical of its reduction mod \(p\) has dimension at most \(k\). Consequently \(K_p\) has a unimodular summand of rank at least \(N-2k\). Split three mutually orthogonal unimodular hyperbolic planes, taking them successively from ranks at least \(16,14,12\). Use null bases with inner product one. The local plane lemma applies also to an odd unimodular summand at two. All the plane vectors belong to \((K_e)_2\). Their orthogonal projections are integral, so the planes split there as well. [Local plane lemma](SHORT_LINEAR_READINGS_ON_AN_OCCUPIED_FILTERED_TENSOR_SHELL.md)

Translate the affine origin by subtracting its projections onto the first two planes. Label their four coordinates by a matrix \(B\), negating one coordinate so that their contribution to \(q/2\) is \(\det B\). The equation is now \(\det B=H(w)\) for an affine quadratic \(H\) in the remaining coordinates. Its coefficients are integral. At two this follows from the parity of the translated origin, the even norms of the directions in \(K_e\), and integrality of the bilinear form.

Denote the third hyperbolic basis by \(e,f\). For each vector \(r_i\) in a basis of its orthogonal complement among the remaining directions, replace \(r_i\) by
\[
                          r_i+e-\tfrac12q(r_i)f .
\]
Together with \(e,f\) the result is a basis by an integral triangular change. Every basis vector is null. Thus \(H(w)\) has degree at most one in each coordinate and total degree at most two. This construction works in the parity lattice even when its complement is nonunimodular.

With three further parameters \(a,b,d\), take
\[
 B=\begin{pmatrix}
      1+ab & (1+ab)d+aH(w)\\
      b    & bd+H(w)
    \end{pmatrix}.
\]
The determinant is \(H(w)\). Each entry has separate degree at most one and total degree at most three in all parameters. These are integral points at every integral parameter tuple. The pullback of the coordinate ring on the quadric is injective after reduction modulo every \(p\). Indeed, \(\det B-H\) is prime over \(\mathbb F_p\): as a polynomial in \(B_{12}\), its leading coefficient \(B_{21}\) is coprime to \(B_{11}B_{22}-H(w)\). Over \(B_{21}\ne0\) the inverse is \(b=B_{21},\ a=(B_{11}-1)/b,\ d=(B_{22}-H(w))/b\), with \(w\) fixed. Localization is injective in this domain. This argument also applies when \(H\) reduces to zero.

## Saturation and the prime cutoff

Order the matrix variables before \(w\), with \(B_{11}\) first in lexicographic order. Division by the monic leading term \(B_{11}B_{22}\) gives the same normal monomials over \(\mathbb Z_p\) and \(\mathbb F_p\). Replacement uses terms of degree at most two and preserves the degree bound. They thus form a basis for the integral degree-filtered quotient, agreeing with the image definition of \(W_h\). Mod-\(p\) injectivity proves that a primitive class in this basis has at least one unit coefficient after polynomial pullback.

The pullback of \(F\) is integer-valued on every integral parameter tuple. It has total degree at most \(3h\) and degree at most \(h\) in each parameter. Its expansion in products of binomial polynomials has integral Newton coefficients by finite differences and has indices satisfying the same two degree bounds. Consequently \(p^{b_p(h)}\) clears all ordinary coefficients of the pullback. If the class itself required a higher denominator, clearing that denominator would give a primitive integral class whose pullback vanished mod \(p\), contradicting injectivity. Finally, Smith coordinates for \(K_e\subseteq K\) introduce at most one coordinate divided by two. Substitution costs at most \(2^h\).

The odd-prime range is sharp for denominators relative to \(W_h\). In the cubic lattice with no readings, \(\binom{x_1}{h}\) is already integer-valued on the whole source. Using the monic pivot \(x_N^2\) in \(q-c\) leaves this polynomial unchanged in normal form. Its leading coefficient forces \(p^{v_p(h!)}\) for every odd \(p\le h\), at any grade. The exact small-prime exponents of individual classes can be computed by the finite-cylinder algorithm. One may take the smaller of the two proved denominator bounds before running it. The cost for \(h=O(\log N)\) remains quasipolynomial with fixed exponent on input bit length. [Full module algorithm](INTEGER_VALUED_POLYNOMIAL_LIFTS_FROM_A_QUADRATIC_SHELL.md)

A finite check used \(H(r,s)=1+rs\). At degrees two and three the normal-form dimensions were 27 and 77. The formal pullback attained these ranks at each of \(p=2,3,5\). Evaluation on the finite parameter grids gave ranks \(20,27,27\) at degree two and \(24,70,77\) at degree three, in the same prime order. The proof uses formal pullback for saturation and integer-valued interpolation for the denominator bound.
