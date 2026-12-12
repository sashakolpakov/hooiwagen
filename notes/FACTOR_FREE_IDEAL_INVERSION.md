# Factor-free inversion of Galois operators on ideal valuations

Let \(K=\mathbb Q(\zeta_{2n})\) with \(n\) dyadic, \(R=O_K\), \(G=\mathrm{Gal}(K/\mathbb Q)\), and \(j\in G\) complex conjugation. For \(T=\sum_g c_g g\in\mathbb Z[G]\), write \(B^T=\prod_g(gB)^{c_g}\) for a nonzero fractional ideal. Ideals in the input and output are given as rational lattice bases.

**Theorem.** Suppose the inputs are \(Y_0=B\bar B\) and \(Y_i=(B^{\psi_i})^2\) for \(1\le i\le s\), with \(B\) an unknown integral ideal. Set \(T_0=1+j\) and \(T_i=2\psi_i\). Suppose the simultaneous multiplication map
\[
  b\longmapsto(T_0b,\ldots,T_sb)\quad\text{on }\mathbb Q[G]
\]
is injective. One can decide whether the specified integral ideal \(B\) exists and recover it in deterministic polynomial bit time. The algorithm uses ideal arithmetic, integer roots and rational or integer linear algebra. All of its inputs may have arbitrary composite norms.

## Inverting the operators in a compact representation

Test the stated injectivity by rational linear algebra on the regular representation. In that representation \(T^*=\sum c_g g^{-1}\) is the transpose of \(T\). The element \(P=\sum_i T_i^*T_i\) has an invertible multiplication matrix by the injectivity assumption. Solve \(Pv=1\) in \(\mathbb Q[G]\) and put \(h_i=vT_i^*\), giving \(\sum_i h_i T_i=1\). Rational minor bounds give polynomial bit lengths for these coefficients, including their denominators. They can have large numerical values.

Take all conjugates of the given \(Y_i\). For each fractional ideal \(J\) form the coprime integral numerator \(J(J+R)^{-1}\) and denominator \((J+R)^{-1}\), as seen from each prime valuation. Build a list of distinct pairwise coprime nonunit integral ideals \(U_l\) and nonnegative integer exponent vectors expressing all these integral inputs. Start from the given integral ideals with their input labels. For any two distinct current ideals \(A,D\) with \(H=A+D\ne R\), replace them by \(A/H,D/H,H\). If their exponent columns across the input family were \(u,v\), use columns \(u,v,u+v\) respectively. Omit unit ideals and merge duplicate ideals by adding their columns.

The sum of the logarithms to base two of the norms of distinct current ideals decreases by at least \(\log_2 N(H)\ge1\) on each refinement. Each ideal HNF has polynomial bit length, since its integer index is bounded by the product of the original integral norms. Each coefficient in a column is at most the logarithm to base two of its corresponding input norm. This proves polynomial termination and bit complexity. The resulting ideals may each have several prime divisors and differing valuations among those divisors.

In these coprime-base coordinates, conjugated input ideals are signed integral vectors. Form the rational exponent vector \((a_l/b_l)_l\) for \(\prod_i Y_i^{h_i}\), with each fraction reduced and \(b_l>0\). This computation consists only of rational additions and multiplications on the recorded vectors. It avoids expanding an integral power whose exponent is the common group-ring denominator. In the free abelian group of fractional ideals tensored with \(\mathbb Q\), every solution must satisfy
\[
                        B=\prod_l U_l^{a_l/b_l}.
\]
The supports of the \(U_l\) are disjoint. Consequently \(a_l\ge0\) on each nonzero coordinate and \(b_l\) divides every prime valuation of \(U_l\). This provides the individual ideal roots required by the algorithm.

## Extracting an exact ideal root

Given a nonunit integral ideal \(J\) and an integer \(k\ge1\), the following deterministic procedure tests whether \(J=B^k\) for an integral ideal \(B\) and returns it on success. Reject \(k>\log_2 N(J)\) because the norm of a nonunit root is at least two. For the unit ideal return the unit ideal directly.

The unique prime \(\mathfrak p=(1-\zeta_{2n})\) above two has residue degree one. Its valuation in \(J\) is \(v_2(NJ)\), computed by dividing the integer norm by two. Reject unless it is divisible by \(k\). Remove this ideal power and write the remaining odd ideal as \(J'\). A Smith form of \(J'\subset R\) with transformations gives a unimodular \(\mathbb Z\)-basis \(u_1,\ldots,u_n\) of \(R\) and positive invariant factors \(d_i\) such that \(J'=\bigoplus_i d_i\mathbb Z u_i\). Test that each \(d_i\) is an ordinary integer \(k\)-th power, and put \(s_i=d_i^{1/k}\).

To prove necessity, suppose \(J'=(B')^k\). At any odd rational prime \(p\) the extension is unramified. Thus \(R\otimes\mathbb Z_p=\prod_{\mathfrak q\mid p} R_{\mathfrak q}\) in completed local coordinates, and the uniformizer of each factor is \(p\). If \(v_{\mathfrak q}(B')=t_{\mathfrak q}\), the local elementary-divisor exponents of \(J'\) are the integers \(k t_{\mathfrak q}\), each repeated the residue degree of \(\mathfrak q\). Hence every \(v_p(d_i)\) is divisible by \(k\). The factors \(d_i\) are odd, so this proves that they are integer \(k\)-th powers.

Set \(S=\bigoplus_i s_i\mathbb Z u_i\). If an actual root \(B'\) exists, it equals \(S\), even though the Smith basis need not split the prime ideals. Indeed, for \(\mathfrak q\mid p\) odd let \(e_i=v_p(d_i)/k\). Integrality of \(u_i\) and membership \(d_i u_i\in J'\) give
\[
 v_{\mathfrak q}(s_i u_i)\ge e_i+\max\{0,k(t_{\mathfrak q}-e_i)\}\ge t_{\mathfrak q}.
\]
Thus \(S\subseteq B'\), and their indices in \(R\) coincide since \([R:S]^k=[R:J']=N(B')^k\). This proves equality. For unrestricted test inputs, verify that \(S\) is an ideal by scalar stability, and check \(S^k=J'\) by HNF. On success reattach \(\mathfrak p^{v_2(NJ)/k}\). All matrices have polynomial bit length using the standard polynomial-time Smith algorithm with transformations. The final power has norm determined by \([R:S]^k=[R:J']\); its intermediate powers can be restricted to exponents at most \(k\). This gives a polynomial-bit calculation.

## Bounding the final output and checking the equations

Discard zero coordinates and test the \(b_l\)-th root of each remaining \(U_l\). If a sign or root test fails, reject. An integral solution has \(N(B)^2=N(Y_0)\). Reject nonintegral \(Y_0\), test the integer norm square, and use its integer root \(M\) as the output norm bound. For each nonunit root \(V_l\), reject \(a_l>\log_2 M\) before forming any ideal power. Also test \(\prod_l N(V_l)^{a_l}=M\), stopping as soon as the bound is exceeded. Form \(B=\prod_l V_l^{a_l}\). Its HNF has polynomial bit length since its index is \(M\).

Verify the original operator equations, including \(B\bar B=Y_0\). If the operator coefficients have large numerical values, add the conjugates of \(B\) to the same kind of coprime-base computation and compare signed exponent vectors. This keeps verification polynomial even when individual terms in an operator product would have large valuations before cancellation. A verified result is a solution. The rational group-ring identity makes its valuations unique. No prime ideal factorization or integer factorization oracle enters these computations.

The PARI/GP replay uses three joint maps on \(\mathbb Q(\zeta_8)\), namely \(1+j\) and \(2(1-j)(1\pm\sigma)\), with \(\sigma(\zeta_8)=-\zeta_8\). Their rational inverse has coefficients \(1/2,1/8,1/8\). The input includes negative initial valuations, unequal valuations above 17 and a ramified factor over two. The replay recovers the nontrivial ideal exactly, extracts a separate fifth power with mixed valuations, and rejects the same test after a single valuation is changed. [Executable replay](../code/experiments/factor_free_ideal_inversion.gp)
