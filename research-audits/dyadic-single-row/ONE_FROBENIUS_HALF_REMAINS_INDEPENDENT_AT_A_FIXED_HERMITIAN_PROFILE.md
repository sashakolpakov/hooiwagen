# One Frobenius half remains algebraically independent at a fixed Hermitian profile

Let \(K=\mathbb Q(\zeta_{2n})\) for \(n\ge4\) a power of two. Write \(G=\operatorname{Gal}(K/\mathbb Q)\), \(c\) for complex conjugation, \(\sigma(\zeta)=\zeta^5\), \(H=\langle\sigma\rangle\) and \(m=n/2\). Then \(H\) has order \(m\) and \(G=H\times\{1,c\}\). Fix any invertible rational linear map \(B:K\to K\), optionally followed by an affine translation \(a\in K\). Extend the map and the automorphisms by real linearity to \(K\otimes_{\mathbb Q}\mathbb R\). Identify one complex site with each \(i\in H\). Fix strictly positive real numbers \(h_i\) and impose
\[
                         |x_i|^2=h_i\qquad(i\in H).
\]
These may be all the physical values of \(x\bar x\) for a particular nonzero integral shortest word. A prescribed positive Hermitian weight in each equality is absorbed by division. Choose any one embedding to read a field expression, here the identity embedding.

The \(m\) complex-valued functions \(\big(g(a+Bx)\big)_{g\in H}\) on this phase torus satisfy **no nonzero polynomial identity over \(\mathbb C\)**. In particular no polynomial in a shorter sequence of distinct \(\sigma\)-shifts vanishes there identically. This holds separately for every invertible rational \(B\), including a map chosen after learning the original Gram, the entire profile or the ideal. The coefficient field of the proposed identity can include all of that data.

The physical reader for an attained short equation can use an equation that vanishes at just one original first. This theorem concerns deductions valid on the entire real set with the exact Hermitian profile. It leaves open selection using integrality, a finite-index congruence, or a more restricted set of phases. [The short Frobenius-equation reader](BOUNDED_INTEGRAL_WORDS_FROM_A_SHORT_FROBENIUS_EQUATION.md)

## A selection of independent columns

In the complexification \(K\otimes_{\mathbb Q}\mathbb C\) use all \(n\) embedding coordinates \(z_j,\ j\in G\). A rational linear transformation \(B\) has a unique representation \(B=\sum_{t\in G} b_t t\), \(b_t\in K\), since the field automorphisms are linearly independent over \(K\) and \(\dim_K\operatorname{End}_{\mathbb Q}(K)=n\) for scalars acting on outputs. After a fixed embedding of the coefficients, the matrix of all conjugates of \(B\) in the embedding coordinates is
\[
                       M_{g,j}=g(b_{g^{-1}j}),\qquad g,j\in G .
\]
Indeed \(g B(x)=\sum_t g(b_t)z_{gt}\). The full matrix is invertible because \(B\) is invertible and the embedding-coordinate change is invertible after scalar extension. Keep only the \(m\) rows \(g\in H\). For each \(i\in H\) group the two columns at \(i,ci\). If \(S\subset H\), let \(r(S)\) be the rank of all selected row entries in the \(2|S|\) columns of those pairs. In particular \(r(H)=m\). The formula \(M_{\sigma g,\sigma j}=\sigma(M_{g,j})\) in \(K\) proves \(r(\sigma S)=r(S)\): the row labels are permuted, the site pairs rotate together, and applying \(\sigma\) preserves the vanishing of every minor.

Order the \(m\) pairs and put \(\Delta_j=r([j])-r([j-1])\) for the rank increments along their prefixes. The dimension formula for vector spaces gives diminishing returns, so \(r(S)\ge\sum_{j\in S}\Delta_j\). Sum this over all \(m\) cyclic shifts of \(S\). Each pair occurs \(|S|\) times and the total increment is \(m\); therefore
\[
                               r(S)\ge |S| .
\]
Consequently one can select exactly one column from every pair so that the selected \(m\)-by-\(m\) minor is invertible. Here is the vector-space transversal argument. Induct on the number of pairs. For a nonempty proper subset \(S\) with \(r(S)=|S|\), induction selects a basis of its span from its pairs. After quotienting by that span, the rank on any remaining subset \(T\) is \(r(S\cup T)-r(S)\ge |T|\), and induction finishes. If there is no such proper subset, choose a nonzero column in one pair and quotient by it. Every nonempty subset of the other pairs had rank exceeding its size and loses at most one rank. Apply induction and lift. The one-pair case follows from its positive rank.

## Independence on the physical phases

On the complex torus use coordinates \(t_i=z_i\ne0,\ z_{ci}=h_i/t_i\), \(i\in H\). Its restriction to \(|t_i|=\sqrt{h_i}\) is the physical phase torus. The \(m\) outputs are Laurent polynomials. Their Jacobian column at \(t_i\) is
\[
                        M_{\bullet,i}-h_i\,t_i^{-2} M_{\bullet,ci}.
\]
By multilinearity, the determinant is a sum over the choices of one column in each pair. Different choices of the second column give distinct Laurent monomials in the \(t_i^{-2}\). The independent selection proved above contributes a nonzero coefficient since every \(h_i\) is nonzero. Hence the Jacobian determinant is not the zero Laurent polynomial. There is a point in \((\mathbb C^\times)^m\) where it is nonzero. The complex inverse function theorem then puts an open set of \(\mathbb C^m\) in the image, proving that its coordinates are algebraically independent. Output translations leave the Jacobian unchanged.

Any Laurent polynomial vanishing for all the physical phases is zero: with all other coordinates fixed, one variable ranges over an entire circle, and clearing its negative powers makes a one-variable polynomial with infinitely many roots. Iterating in the independent variables proves the assertion. Thus a polynomial relation on all the real phases would extend to the complexification and contradict independence. The same proof applies to any subset of this half or to the other coset of \(H\) in \(G\), by using those rows instead. The statement about a half matters. With \(B\) the identity and the two slots \(1,c\), the full profile itself supplies the equation \(z_1z_c=h_1\). Restricting to integral words with a given profile may supply relations that hold at none of the other physical phases.

The independent reviews gave a stronger real-linear formulation. Allow any invertible real-linear \(B:\mathbb C^m\to\mathbb C^m\) and retain arbitrary output coordinates choosing one from each conjugate pair after complexification. Use coordinates \((z_i,z_{\bar i})\) on both sides, with the physical real structure conjugating entries and interchanging each pair. The complexified matrix commutes with this structure. On the \(2|S|\) columns of any set \(S\) of input pairs, its complementary output rows are the complex conjugates of the selected rows with the two columns of each pair interchanged and the rows reordered. Both restricted half matrices have rank \(r(S)\). The full matrix has \(2|S|\) independent restricted columns by invertibility, hence \(2|S|\le2r(S)\). The same transversal and Laurent determinant prove independence for all these real changes of coordinates and all such output selections, even with an arbitrary affine translation. The cyclic rank proof above recovers this inequality directly from the rational field action in the original application.
