# Null tensors in filtered value lattices at every degree

Let \(L\) be a rank-\(N\) positive integral unimodular lattice which splits an integral hyperbolic plane over every \(\mathbb Z_p\). Canonical unitary dyadic ideals of degree \(N\ge32\) meet this condition. Use an integral basis and write \(G\) for its Gram matrix. Let \(h\ge2\), and let \(b\) be a rational polynomial integer-valued on integral grades with \(b(0)=\pm1\). Write \(\Lambda_{b,h}\) for the actual integer span of \(b(q(x))x^{\otimes h}\) on \(x\in L\). The ambient \(A_h\) is the lattice of integer symmetric arrays in this basis, one freely chosen integer for each multiset of \(h\) indices. Let \(T:A_h\to A_{h-2}\) contract any two tensor indices against \(G\), and \(W_h=A_h\cap\ker T\). Then
\[
                     2^h(2h)!\,W_h\ \subseteq\ \Lambda_{b,h}.          \tag{1}
\]
This uniform multiple is independent of the dimension and the degree or coefficient heights of the scalar filter. The following metric consequence is concerned with the entire prescribed pure-value polynomial. If \(h\le N\), a positive integral bilinear form on \(\Lambda_{b,h}\) having raw squared values \(q(x)^h/c^h\) requires
\[
                               c\le C h^6                                \tag{2}
\]
for an absolute constant. This excludes polynomially growing \(c\) at every polylogarithmic raw degree, even allowing indefinite corrections to a proposed Gram matrix so long as the final form is positive definite.

For the binomial proposal \(h=2d,\ b(T)=\binom{T-1}{c-1}^{d}\), prescribing squared values \(\binom{q(x)}c^{2d}\) on the filtered integral points gives precisely the raw polynomial in (2), by cancellation on the polynomially dense set where \(b\ne0\). At degree two the sharper local module in the companion note excludes every integer \(c\ge2\). The filter was proposed in the parallel Socratic discussion. [Degree-two result and explicit local planes](FILTERED_SQUARE_TENSORS_AND_INTEGRAL_COMPLETIONS.md)

## Coefficients from two charts on one hyperbolic plane

Work over \(\mathbb Z_p\). Every integral local null vector \(v\) gives \(v^{\otimes h}\) in the closure of the actual filtered span, by continuity and the value of \(b(0)\). Identify a rational dual linear functional on symmetric arrays with its degree-\(h\) homogeneous polynomial \(F(v)\). Its monomial coefficients are its values on the integral multiset basis, without any extra multinomial factor. Suppose \(F\) is integral on local null powers.

In an integral hyperbolic basis write \(q=2uv+Q(z)\). Over \(\mathbb Q_p\), reduce \(F\) modulo \(q\) to the form
\[
         \sum_{i=0}^h u^i A_{h-i}(z)+\sum_{j=1}^h v^j B_{h-j}(z).
\]
Here the subscripts are homogeneous degrees. Eliminate each factor \(uv\) using \(-Q/2\). Every multiple of \(q\) as a polynomial functional vanishes on the trace kernel since it factors through contraction of two indices. The integral change of basis to these coordinates is an automorphism of the symmetric array lattice.

Evaluate on the null vectors \((1,-2Q(t),2t)\) for all \(t\in\mathbb Z_p^{N-2}\). The result is an integer-valued polynomial of degree at most \(2h\). Its homogeneous terms of degrees zero through \(h\) are exactly \(2^{h-i} A_{h-i}(t)\), since each term involving \(v^j\) has degree \(h+j\). Swapping \(u,v\) gives the coefficients \(2^{h-j}B_{h-j}(t)\) at degrees less than \(h\). In several variables an integer-valued polynomial of total degree at most \(2h\) has all monomial coefficients in \(((2h)!)^{-1}\mathbb Z_p\): its forward differences at the origin are integral and the product of the factorials from any Newton basis term divides \((2h)!\). Thus \(2^h(2h)!\) times the reduced representative has integral monomial coefficients. The resulting bound on the restriction of every such \(F\) to \(W_h\) proves the local lattice inclusion by duality (or by Smith form on its rational span). Local null powers span the trace kernel rationally as well, since a functional zero on both charts has zero reduced representative. Applying the inclusion at every prime gives (1).

## The size of the harmonic lattice

Use the Euclidean tensor metric induced by \(G\), i.e. after applying \(G^{1/2}\) in every input slot. For \(P_j=\binom{N+j-1}{j}\) the rank of \(W_h\) is \(m=P_h-P_{h-2}\). Surjectivity of the real contraction follows by duality since multiplication by \(q\) is injective. In a standard orthonormal basis the multiset-array basis is orthogonal with squared lengths \(j!/\prod_i a_i!\). The determinant of \(\operatorname{Sym}^j(G^{1/2})\) is one since \(\det G=1\); this follows also by diagonalizing \(G\) and permuting the eigenvalues. Consequently the ambient Gram determinant lies between 1 and \((j!)^{P_j}\). The lattice \(T A_h\) has full rank in \(A_{h-2}\), so its Gram determinant is at least 1. Since the operator norm of contraction in orthonormal coordinates is at most \(\sqrt N\) by Cauchy–Schwarz, \(\det(TT^*)\le N^{P_{h-2}}\). Volume decomposition into the kernel and its orthogonal complement gives
\[
                g(W_h)\le(h!)^{P_h/m}N^{P_{h-2}/m}.
\]
Here \(g\) is the Gram determinant to the reciprocal rank. The volume formula uses the kernel lattice, the actual image lattice and the Jacobian of the map from the orthogonal complement onto the range.

For a uniform real unit vector \(y\), the moment operator of \(y^{\otimes h}\) acts on the trace kernel by \(\lambda=h!/\prod_{j=0}^{h-1}(N+2j)\). Indeed in Gaussian pairings all \(h\) legs of a traceless tensor must connect to the other tensor. There are \(h!\) such pairings and division by the Gaussian radial moment gives the displayed denominator. Pairing with an arbitrary second tensor proves the eigenvalue statement, including the absence of cross terms with the orthogonal complement. Positivity of the value metric, the pure-value condition and averaging on the sphere give \(\operatorname{tr}(H|_{W_h})/m\le 1/(m\lambda c^h)\) in Frobenius-orthonormal coordinates. The filtered lattice has full rational span by polynomial density. On the sublattice (1) its integral Gram determinant is at least one; arithmetic–geometric mean yields
\[
 c^h\le [2^h(2h)!]^2 (h!)^{P_h/m}N^{P_{h-2}/m}
               \frac{\prod_{j=0}^{h-1}(N+2j)}{m h!}.                    \tag{3}
\]
For \(2\le h\le N\), \(P_{h-2}/m=h(h-1)/[(N-1)(N+2h-2)]<1\). Thus \(P_h/m<2\) and \(N^{P_{h-2}/m}\le h\), using the monotonic decrease of \((\log N)/(N-1)\) for \(N\ge h\). The last ratio in (3) is at most \(2^{h+1}\) by comparison with \(P_h h!=\prod(N+j)\). Bounding factorials by powers now gives (2), with the remaining \(h^{1/h}\) absorbed into the absolute constant. For binary input the exact inequality (3) is available without an asymptotic constant. The proof allows cap-specific modules and anisotropic pure-value functions to have different behavior.

## A sharper comparison at small degrees

If two local hyperbolic planes exist over every \(\mathbb Z_p\), refine the index estimate by separating monomials that have no repeated index. Set \(L_0=\{x:q(x)\equiv0\bmod2\}\), \(A'_h\) its symmetric array lattice, and \(W'_h=A'_h\cap\ker T\). Write \(s_h=\binom{N-2}{h}\), interpreted as zero outside its usual range. Then
\[
 [W_h:W_h\cap\Lambda_{b,h}]
       \le [L:L_0]^{hP_h/N} ((2h)!)^{m-s_h}.                 \tag{4}
\]
Indeed over \(\mathbb Z_p\) the first hyperbolic plane splits integrally off \(L_0\) and \(q/2=uv+Q_0(z)\) has integral coefficients in a basis of that module. This needs only one plane once \(L_0\) is used. Reduction to normal form modulo this polynomial is integral, since the leading coefficient of \(uv\) is one in a term order eliminating \(u,v\) pairs. Thus the integral dual of \(W'_h\) is identified with the lattice of integral normal forms: every functional extends across a primitive sublattice and the reduction gives an integral representative, unique on the rational trace kernel.

Use the two charts \((1,-Q_0(t),t)\) and \((-Q_0(t),1,t)\) for \(L_0\). Each coefficient of the reduced representative of a functional integral on null powers has denominator dividing \((2h)!\). Of the \(m\) normal coefficients, \(s_h\) are squarefree pure monomials in the \(z\) coordinates. If all the other coefficients are integral, subtract their integral monomials. The remaining polynomial is multilinear in \(z\) and integer-valued on every \(t\) by the first chart, so mixed first differences show its coefficients are integral as well. The quotient injects into the local residue groups of just the \(m-s_h\) exceptional coefficients. Taking the product of the local index bounds gives the factorial term in (4). Finally \([W_h:W'_h]\le[A_h:A'_h]=[L:L_0]^{hP_h/N}\), by the determinant of the symmetric power.

Replace the square of the uniform multiple in (3) by the right-hand side of (4) raised to \(2/m\); the Gram determinant lower bound uses only the actual index of \(W_h\cap\Lambda_{b,h}\). For fixed \(h\), \(m-s_h=O_h(N^{h-1})\), \(m\asymp_h N^h\), \(P_{h-2}/m=O_h(N^{-2})\), and the last ratio in (3) tends to one. Hence the sharper necessary condition is \(c^h\le h!(1+o_h(1))\) as \(N\) grows. Here the notation means a quantity tending to zero with \(N\) at fixed \(h\). In particular any fixed \(c,h\) with \(c^h>h!\) eventually fails. The finite-rank tests (3) and (4) do not require taking this limit.
