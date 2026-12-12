# Prescribed shells at a Gaussian prime of norm five

Let \(L\) be a positive integral unimodular lattice of dimension \(D\ge8\), \(8\mid D\), in the ordinary genus of \(\mathbb Z^D\) or of \(E_8^{D/8}\). Let an integral isometry \(i\) on \(L\) satisfy \(i^2=-1\), put \(\lambda=2+i\), and keep the original squared norm \(q\). The named address is one full point of \(L/\lambda L\), an \(\mathbb F_5\)-space of dimension \(D/2\). In particular one may name a full residue in the degree-\(n/2\) residue field on a canonical unary dyadic ideal of degree \(n\ge8\).

Set \(w=D/2\) and \(K=\lceil\log_2(3w/2-2)\rceil\). At every positive grade \(g\) with \(v_2(g)\ge1+K\), the raw count in every specified nonzero address is odd exactly when
\[
                  g/(2^{v_2(g)}5^{v_5(g)})\quad\text{is a square}.
\]
The zero address has even count at every positive grade. In dyadic dimension \(D=n\), **every nonzero address occurs at the same grade \(g=2n\)**. Zero cannot occur at this grade since \(5\nmid 2n\). This computes the complete one-place residue image of the physical shell, including on nonprincipal canonical ideals. Testing the bit takes polynomial time in the original written data and \(\log g\).

## Reduction to level ten

For the doubled pairing on \(M=\lambda L\), the dual is \((2\bar\lambda)^{-1}L\), with \(q\)-denominators dividing 20. Its Gram determinant is square and \(4\mid w\). In the Weil action at level 20, the integral value \(q(c)\) removes the phase at the address \(c\in L/M\). The diamond action takes the address to a unit multiple, and every unit modulo five lifts to one of the four actual Gaussian rotations. Thus its theta series has trivial character on \(\Gamma_0(20)\). [Scheithauer, Proposition 4.5](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14)

At five the two roots of \(i^2=-1\) give a splitting into free summands \(U,V\). Each is totally isotropic because its eigenvalue squared is minus one and \(i\) is an isometry. The original unimodular form pairs the summands perfectly. Order them so that \(M_5=5U\oplus V\). Any invertible transformation of \(U\) together with its inverse adjoint on \(V\) is a local isometry. Such transformations act transitively on the nonzero residues of \(U/5U\). Consequently each nonzero address is locally isometric at five to the chosen single-coordinate comparator below. Away from five the address condition is vacuous and the ordinary genus suffices. These local isometries match the finite quadratic modules with distinguished components. Their Weil theta components have equal constant at each cusp, since before transformation only the zero component has a constant. Hence the difference of actual and comparator theta series is an integral cusp form. [Affine cusp comparison in the ternary case](PRESCRIBED_SHELLS_AT_EVERY_TERNARY_ADDRESS.md)

One application of \(U=U_2\) lowers cusp level 20 to 10. For the two representatives \(M_j=\left(\begin{smallmatrix}1&j\\0&2\end{smallmatrix}\right)\) and \(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\Gamma_0(10)\), choose \(j'=b+jd\bmod2\). Then \(M_j\gamma M_{j'}^{-1}\in\Gamma_0(20)\) and the two \(j'\) form a permutation. [Level-lowering calculation](LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md)

For an eta quotient indexed by divisors \(1,2,5,10\), use the following forms. Orders are given in the same order of cusp denominators, with 10 representing infinity.

| Form | Exponents | Weight | Cusp orders |
|---|---|---:|---|
| \(A\) | \((20,-10,-4,2)\) | 4 | \((6,0,0,0)\) |
| \(X\) | \((-3,1,-1,3)\) | 0 | \((-1,0,0,1)\) |
| \(C\) | \((8,-2,0,2)\) | 4 | \((3,1,1,1)\) |

The two eta congruences hold and the products of divisor powers are squares. Applying the cusp order formula gives the displayed orders. At infinity all three Laurent series have unit leading coefficient and integral coefficients. For \(w=4a\), \(a\ge1\), the cusp forms
\[
                   C A^{a-1}X^j,\qquad 0\le j\le6a-4
\]
start in respective degrees \(1,\ldots,6a-3\). The index of \(\Gamma_0(10)\) is 18. Valence permits total order \(6a\), and the three cusps away from infinity consume at least three. Subtracting the unit-leading forms successively gives a basis of the full cusp lattice integral at infinity. [Rouse and Webb, eta-quotient criterion and orders at cusps](https://arxiv.org/abs/1311.1460)

Write \(E_d=\prod_{m\ge1}(1-t^{dm})\). Modulo two one has \(A=1\), \(X=tE_5^5/E_1\) and \(C=H=t(E_1E_5)^4\). Thus \(UH=0\), and \(HX=t^2 E_1^3 E_5^9\). The coefficients at degrees 2, 4 and 6 of this last series are 1, 0 and 0. They are the first three coefficients of \(H\) after applying \(U\). The weight-four basis then proves \(U(HX)=H\) modulo two. Since \(U(af^2)=fU(a)\) in characteristic two, the even-indexed basis elements die, and the element indexed by \(2j+1\) maps to the one indexed by \(j\). The power \(U^b\) survives on index \(j\) exactly when \(2^b\mid j+1\). The largest index plus one is \(6a-3\), so \(K\) is sharp for this entire cusp space. By dividing the integral cusp form by two after each block of \(K\) steps, the original and comparator counts agree modulo \(2^h\) whenever \(v_2(g)\ge1+hK\).

## The physical comparator

On the cubic source, use paired Gaussian coordinates and the address \((1,0,\ldots,0)\). Sign reversal on each of the unused Gaussian coordinates cancels every contribution except those supported on the first coordinate, modulo two. It remains to count Gaussian integers of norm \(g\) in one nonzero residue modulo \(2+i\). Each unit orbit coprime to \(2+i\) contributes exactly once, because the four Gaussian units have distinct residues. Gaussian factorization gives one choice at two, and forces the whole exponent at five into \(2-i\). Any other split prime of exponent \(e\) gives \(e+1\) choices, while an inert prime contributes precisely when its exponent is even. This proves the stated square test.

On the even comparator write \(E_8=D_8\cup((1/2,\ldots,1/2)+D_8)\), with \(D_8\) the integral vectors of even sum. Quarter-turn all four Gaussian pairs simultaneously; the four sign changes preserve \(E_8\). Take address \(1+i\) in the first pair and zeros elsewhere. Sign reversal on each unused pair and on the other factors preserves the lattice and address. Only integral words supported on the first pair survive modulo two. There \(z\in\mathbb Z[i]\) must have even coordinate sum, automatic at the even grades in question. The condition \(z-(1+i)\in\lambda D_8\) in that plane is precisely the named Gaussian residue: division by the odd-norm \(\lambda\) preserves even coordinate sum when the quotient is integral. Hence the same Gaussian count applies.

## Finite equations on the residue

An affine linear system on the one-place coordinates has either no solutions or an odd number of solutions. Its nonzero-point count is therefore odd exactly when it is consistent and excludes zero. Multiply that bit by the square test. For \(t_0\) additional affine quadratic equations over \(\mathbb F_5\), the corresponding raw bit takes \(5^{t_0}\operatorname{poly}(D,\log g,\text{input length})\) time. Parametrize the linear solutions and use a primitive fifth root \(\omega\in\mathbb F_{16}\). For each equation \(P=0\), its indicator is \(\sum_{j=0}^4\omega^{jP}\). For each joint Fourier coefficient the exponent is a single affine quadratic. A nonzero linear term on the radical makes the sum zero; otherwise solve for a center, and pairing opposite displacements leaves only the centered value in characteristic two. Subtract the physical zero residue if admitted. This prices joint tests even for \(t_0=O(\log^2 D)\).

For the prescribed dyadic grade this also prices actual one-place feature spans with any explicitly affordable downward monomial list: propagate the translated evaluation-vector spans of linear readings across the independent coordinates, keeping a separate flag for the zero residue, and project at the end. Each of the five transitions is a linear binomial translation. The equality between physical and finite residue supports proved above justifies using every nonzero point. A residue query neither names the integral lift nor determines the first occupied grade of that address.

An independent coefficient calculation used the degree-32 split twist at prime 193 and root 94. Pair coefficient sites \(j,j+16\) and reduce their combination \(x_j-2x_{j+16}\bmod5\). At grades 64, 128 and 192 the raw bits were respectively \((1,1,0)\) for both the address \(e_0\) and the dense address \(c_j=1+3j\bmod5\). The zero address gave \((0,0,0)\). The calculation imposed the address in each of the 192 fractional fibers and separately on the integral syndrome, using the exact energy on each. [Physical membership and energy formulas](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/solver.py)
