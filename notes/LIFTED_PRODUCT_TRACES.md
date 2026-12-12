# Measuring relative product traces at high precision

At a trial native energy \(e\) one full trace of the unknown product is supplied by the original objective. For a dyadic cyclotomic coefficient word of degree at least four, written \(n\), \(\operatorname{Tr}_{K/\mathbb Q}(x\bar x)=n q(x)\). At 3 its two conjugate components each contribute the same unramified trace. Hence \(\operatorname{Tr}_{O_t/(\mathbb Z/3^t)}(uv)=(n/2)e\bmod 3^t\) for every word of energy \(e\). On this energy-congruent population the integer guard \(1-((q(x)-e)/3^t)^2\) is positive precisely at the desired energy. Further relative traces of the product can be imposed jointly before specifying either factor. [Physical Fourier reduction](TERNARY_PRODUCT_FIBERS.md)

Choose a common subfield \(k_0\subseteq k\), and put \(d=[k:k_0]\), \(A_t=W_t(k_0)\), \(O_t=W_t(k)\), \(Q=|k|\). Take \(\beta_1,\ldots,\beta_l\in O_t\) independent over \(k_0\) after reduction. For specified \(s_i\in A_t\), impose
\[
        \operatorname{Tr}_{O_t/A_t}(\beta_i uv)=s_i,\qquad 1\le i\le l.
\]
This calculation includes nonunit products. Each physical Fourier term has the form \(\psi_t(Au+Bv)\). Expand the trace constraints by additive orthogonality over \(A_t^l\) with normalization \(|A_t|^{-l}\). The zero tuple contributes \(|O_t|^2\) if \(A=B=0\), otherwise zero. Group all other tuples by their least valuation \(j<t\). Write the tuple as \(3^jT\), where \(T\in A_m^l,\ m=t-j\), and at least one coordinate of \(T\) is a unit. Then \(C=\sum_i\beta_iT_i\in O_m^\times\). Summing over \(v\) first constrains \(3^j C u=-B\) at precision \(t\). Summing over the lifts of \(u\) gives zero unless \(A,B\in3^jO_t\). With \(A'=A/3^j,\ B'=B/3^j\), the contribution before normalization is
\[
  |O_t| Q^j \sum_{T\ {\rm primitive}}
  \psi_{0,m}\left(-\sum_i T_i s_i-\operatorname{Tr}_{O_m/A_m}(A'B'/C)\right).
\]
Here \(\psi_{0,m}\) uses the absolute trace of the subring.

Choose an \(A_m\)-basis of \(O_m\) and write \(D(T)\) for the multiplication matrix of \(C\), \(D_0\) for that of \(A'B'\). Put \(N=\det D(T)\), \(J=\mathrm{tr}(D_0\operatorname{adj}D(T))\). They have ordinary total degrees at most \(d\) and \(d-1\). For primitive \(T\) the relative trace in the character is \(J/N\). The auxiliary equation \(NZ=1\) in \(A_m\) enforces primitivity and recovers its inverse.

Let \(F\) be Witt Frobenius on \(A_m\). The image of \(F-1\) is precisely the kernel of the absolute trace to \(\mathbb Z/3^m\). The trace telescopes on the image, it is onto (lift an element of nonzero field trace and scale by a base unit), and the kernel of \(F-1\) is \(W_m(\mathbb F_3)\), of size \(3^m\). For each \(b\in\mathbb Z/3^m\) choose a constant \(a_b\) of trace \(b\). Count solutions in \(A_m^{l+2}\) to
\[
       N(T)Z=1,\qquad F(Y)-Y=-\sum_iT_i s_i-J(T)Z-a_b .
\]
Divide by \(3^m\) to count precisely the tuples of phase \(b\), multiply by \(\exp(2\pi i b/3^m)\) and sum. [Finite-length Witt vectors and Frobenius](https://empslocal.ex.ac.uk/people/staff/ms220/Site/Publications_files/hiroshima.pdf)

In Witt coordinates these are \(2m\) field polynomial equations in \(a=m(l+2)\) variables. Frobenius cubes each component. The coordinate of index \(i\) of an ordinary ring polynomial of degree \(D\) has field degree at most \(\max(1,D)3^i\). Give the \(i\)-th component weight \(3^i\) in the universal ghost identities before reduction. Addition is homogeneous of weight \(3^i\), and multiplication bihomogeneous of weight \(3^i\) in each operand. The bound follows by products, then sums of monomials. Substituting constants can only lower it. The field equations therefore have degree \(O((d+3)3^m)\). To construct them, expand the determinants by division-free polynomial arithmetic, collect at most \(\binom{d+l}{l}\) monomials in each, then evaluate these by the universal Witt coordinate polynomials. The latter can be expanded from the triangular ghost identities over the integers, performing the divisions by \(3^i\) before reduction. Dense polynomial sizes and coefficient bit lengths are quasipolynomial for \(m,l\) polylogarithmic and \(d\le n\). For example the basic two-input Witt polynomials through level \(i\) have at most \((2\cdot3^i+1)^{2(i+1)}\) monomials and log coefficient norm bounded by \(3^{O(i^2)}\) by the triangular recurrence. In subsequent operations one can work with coefficients in the finite field.

For a set of these field equations the Lauder–Wan bit bound is polynomial in \(3^a D_*^{a^2}(\log_3 |k_0|)^a 2^{2m}\), with \(D_*\) the sum of their degree bounds. Handle identically constant equations separately. This is quasipolynomial in the input for polylogarithmic \(t,l\). At most \(t3^t\) such calls per physical Fourier term suffice. The precision-one calculation admits a smaller Artin–Schreier equation. [Lauder and Wan, Corollary 2](https://arxiv.org/pdf/math/0612147) · [Precision-one proof and replay](RELATIVE_PRODUCT_TRACES.md)

The readings in the relative trace tuple are inputs. For the single absolute energy trace one can also price the bin directly from the coefficient quadratic form. The additional relative traces couple the two field components. A rule selecting informative readings on every native first shell remains open.

The finite replay verifies 4,986 Fourier-weighted bin counts with one and two relative traces over the quadratic unramified ring through precisions nine and 27, including zero products and unequal frequency conductors. [Exact lifted trace replay](../code/experiments/lifted_product_traces.py)

## Joint agreement of projected products

The same point counter can test products of different linear projections. Let \(S=W_t(k_0)\) and let \(b\) be the number of projected \(S\)-coordinates in a query. Compute their joint linear image \(G\) on the full physical basis periods modulo \(3^t\) by Smith form, keeping the affine offset separate. Form its \(S\)-span \(H\) and charge the actual index \(I=[H:G]\). The \(S\)-module \(H\subseteq S^b\) has a Smith presentation with at most \(b\) cyclic factors, since \(S\) is an unramified principal ideal ring. Parametrize it by at most \(b\) unrestricted \(S\)-variables with known constant fiber size, also for nonfree images.

After fixing the at most \(k_1\) touched digits of a physical monomial, the remaining image has index at most \(I\,3^{tk_1}\) in \(H\). Expand its indicator by the annihilator on \(H\), computed over the base ring. Pull each character back to the free \(S\)-parameters. The perfect absolute trace pairing there writes it as the trace of an \(S\)-linear form. Impose the equations on products of the projected coordinates as additional Witt equations, using the actual affine offset. To compute the exact weighted count add \(F(Y)-Y=\mathrm{linear\ form}-a_b\) for each base phase. Divide out the constant fiber sizes of the Witt equation and the parametrization of \(H\), and include the physical preimage multiplicity from the box. Boolean combinations of finitely many polynomial equalities can be expanded by inclusion-exclusion. The cost is quasipolynomial when \(b,t,k_1\), the number of local equations and \(\log(2I)\) are polylogarithmic, with quasipolynomial written sizes and degrees. This computation requires no product value from a target.

Let \(c(x)\) count the positions where a prescribed window on neighboring projected products succeeds, across \(N\) positions. A joint moment in \(q(x)\) and \(c(x)\) of agreement order \(j\) expands over at most \(N^j\) tuples. Only the probes of those positions have to pass the image and cost tests. Suppose \(e>0\) is occupied and the box contains every whole native rotation orbit at energy \(e\). If a rational polynomial \(F\) satisfies
\[
 F(e,a)\ge1\quad(0\le a<H_0),\qquad
                \sum_{\rm box}F(q(x),c(x))^2<2n ,
\]
each such orbit contains a rotation passing at least \(H_0\) windows. An orbit entirely below the threshold would contribute at least \(2n\). For a written feature space the squared norm is a joint-moment quadratic form, so an input search can minimize it subject to these rational linear inequalities. Verify the resulting certificate by rational arithmetic. This tests the agreement hypothesis. A uniformly affordable detecting degree on an arbitrary first shell remains open.
