# One signed cyclic shift suffices in the section equations at every fixed rank

For \(R=\mathbb Z[\zeta_{2n}]\) of dyadic degree \(n\ge2\), put \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). At any fixed native rank \(r\), an input with arbitrary invariant positive rational Gram reduces in deterministic polynomial bit time to the shortest word in the full integral solution space of one equation
\[
       (\zeta-t)u+q\sum_{i=0}^{r-1}(-D)^i y_i=0,\qquad u,y_i\in R ,
       \tag{1}
\]
with ordinary coefficient squared norm summed over all tracks. The integers \(q,D,t\) have polynomial bit length, \(q>1\) is odd, \(q\mid D\), and \(t^n=-1\bmod q\). Only one term shifts a coefficient site. There is an explicit inverse on every word, and every section minimizer yields an original minimum. The map can resolve ties. Known antecedents give the sparse field line at unary rank and the one-delay modular graph with \(2r\) tracks at higher rank. The equation here is homogeneous over the field on \(r+1\) tracks, and it holds without a cap test. [Unary line](UNARY_DEGREE_ONE_DYADIC_GRAPH.md) · [Fixed-rank modular graph](ONE_DELAY_DYADIC_FIRST_MINIMUM.md) · [General cyclotomic hyperplane](UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md)

## Building the row

Use the existing coefficient and cyclic quotient reductions, including the simultaneous choice of unit amplitudes. They give a lattice \(V=R^r+\mathbb Z v/q\), a known generator mod \(q\), and an original-word inverse taking any coefficient minimizer of \(V\) to an original minimizer. Its coordinates are \(v_{j,i}\equiv a_j\xi^i\bmod q\) for \(0\le i<n\), with \(\xi^n=-1\bmod q\) and \(a_j,\xi\) units mod \(q\). Let \(\omega=\xi^{-1}\bmod q\) and \(\lambda_j=a_j/a_1\bmod q\), taking centered integer representatives. Then the actual coordinates of the lattice are
\[
              (x,z_2+\lambda_2x,\ldots,z_r+\lambda_rx),\qquad
          x\in C=(q,\zeta-\omega)^{-1},\quad z_j\in R .
\]
Indeed \(C\) consists of the \(x\) with \(qx\) and \((\omega-\zeta)x\) integral. The coefficients of \(qx\bmod q\) are one geometric progression of ratio \(\xi\), as follows directly from multiplication by \(\zeta\) including the signed seam. Every first-track progression occurs because \(a_1\) is a unit; the other tracks have precisely the listed residues for that same parameter. This also shows that \(R\subset C\subset q^{-1}R\). The squared minimum of \(V\) is at most 1 and its squared grade spacing is at least \(1/q^2\). [Cyclic cube](SAME_RANK_CYCLIC_CUBE.md) · [Acquisition of unit amplitudes](POLYNOMIAL_BIT_PATH_CHARTS.md)

The anchor \(((\omega-\zeta)x,z_2,\ldots,z_r,qx)\) has primitive image: for a rational word of this form integrality of all its coordinates says exactly \(x\in C,z_j\in R\). Use its last coordinate as \(u=qx\). In ascending order update its first \(r\) rows so that, writing \(c_j=z_j+\lambda_j x\) for \(2\le j\le r\), the first \(r\) outputs are
\[
  y_0=(\omega-\zeta)x+D c_2,\quad
  y_i=z_{i+1}+D c_{i+2}\ (1\le i\le r-2),\quad
  y_{r-1}=z_r+Dx .
\]
For \(r=1\) the single output is \(y_0=(\omega-\zeta+D)x\). These are integral triangular shears on the ambient cube, using untouched later rows and integer multiples of \(u\) since \(q\mid D\). The inverse shears return the anchor. Summation of \((-D)^iy_i\) cancels every \(z_j\) and gives \((t-\zeta)x\), where
\[
       t=\omega+D\sum_{j=2}^r(-D)^{j-2}\lambda_j+D(-D)^{r-1}.
\]
The output spans an \(r\)-dimensional \(K\)-space and the displayed row cuts out exactly this space. Primitivity therefore identifies the whole integral kernel. Values \(t\) of either sign are allowed. The residue \(t\equiv\omega\bmod q\) gives the stated power identity.

In terms of the Euclidean source coordinates of \(V\) the first \(r\) outputs have matrix \(D\Pi+E\) for a coordinate permutation \(\Pi\). The error consists of \((\omega-\zeta)x\) and coordinates \(c_j-\lambda_j x\). Its ordinary operator norm is bounded by \(K_0=2r(q+2)\), including \(r=1\). The last output has norm at most \(q\) times the input norm. Choose \(D=16q^2(K_0+q+1)\). For every word the ratio of squared norms is between \((D-K_0)^2\) and \((D+K_0)^2+q^2\). We have
\[
             (D-K_0)^2/q^2>4DK_0+q^2
\]
since \(D-K_0\ge15D/16\) and \(D/q^2=16(K_0+q+1)\). This strictly separates the entire \(V\)-minimum grade from any higher grade, using \(\mu(V)\le1\). All parameters and transforms are polynomial-bit at fixed \(r\). If input height must be removed before passing to a larger equation system, the known deterministic compressor first reduces the source description to \(\operatorname{poly}_r(n)\) bits and retains a lift of its first shell. [Original height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)

## Three unit incidences, still with just one shifted occurrence

The other coefficients in (1) are rational integers. Compute the integer linear form \(L=t u-q\sum(-D)^i y_i\) by a signed addition, copy and doubling circuit with distinct terminal output. Distinct copies for repeated uses and binary fanout trees bound each register by one defining equation and two subsequent uses; a doubling uses two distinct registers. Pin only the final equality \(L=\zeta u\), using a fresh copy of \(u\) there. All other edges have coefficients \(1\) or \(-1\).

To ensure that auxiliary squared norms count exactly, run copies of the integer circuit on Walsh-signed and cyclically permuted inputs. For \(m=r+1\), choose \(m\) columns of a Walsh matrix of size \(H=2^{\lceil\log_2m\rceil}\) with all-positive first row; write the signs \(e_{sj}\). A wire with integer coefficients \(d_j\) across the input tracks \(X_j\) obeys
\[
        \sum_{s,k} q_0\!\left(\sum_j d_j e_{sj} X_{j+k}\right)
            = H\left(\sum_j d_j^2\right)\sum_j q_0(X_j).
\]
Track indices are modulo \(m\), and \(k\) runs through all \(m\) cyclic permutations. The identity follows by cancelling distinct-index terms and summing the diagonal terms over \(k\). Separate equal-shaped copy trees feed all the circuits, charging a common multiple of each input norm. Include a dedicated terminal copy of the \(u\)-port in **each** circuit, and impose the shifted equality only on the all-positive, unpermuted one. Thus no Galois copies of a shifted wire are needed. Every other wire is uniquely determined by the original inputs. All grades of (1) are multiplied by one known positive integer, and each row and column of the new native system has at most three unit entries. The whole system has exactly one occurrence of \(\zeta\). Ordinary expansion gives one signed shift across sites, supported by an otherwise identical collection of local circuits. Their sizes and the scale have polynomial bit length. [General exact circuit symmetrization](TRIVALENT_UNIT_EQUATIONS_FOR_EXACT_CYCLOTOMIC_TENSOR_SECTIONS.md)

## Where the search remains

If \(u\) is fixed, integrality first requires \((t-\zeta)u\in qR\). Each coefficient of \((t-\zeta)u/q\) then gives one independent affine integer equation in the \(r\) digits \(y_i\), with coefficients \(1,-D,\ldots,(-D)^{r-1}\). Its least squared digit cost and a witness follow from fixed-dimensional CVP, independently of the numerical radix. For \(u=0\) the best nonzero word in the digit kernel can be found by SVP in one site if \(r>1\); the unary digit kernel is zero. For \(u\ne0\) the condition links all \(n\) sites by \(u_{i-1}=t u_i\bmod q\) with the signed seam. Knowing that a single residue modulo \(q\) determines this progression gives no polynomial-in-\(\log q\) enumeration of the possible residues. The reductions give no shortest-word selection procedure at that cost on arbitrary inputs. Unit systems with only two incidences in every ordinary column do admit a polynomial matching optimizer. [Signed-incidence optimizer](SIGNED_INCIDENCE_TENSOR_SECTIONS_AND_WEIGHTED_CUBIC_SHORTEST_WORDS.md)

The cyclic-cube construction puts the squared minimum of \(V\) strictly below one. Thus every minimizer represents a nonzero class modulo \(R^r\). The residues of its first track \(u=qx\) are that same nonzero class parameter times units at every site, so **all \(n\) ordinary entries of \(u\) are nonzero**. In (1) their columns have one-norm \(|t|+1>2\), since \(n\) is even, \(q>1\) is odd and \(t^n=-1\bmod q\). Thus even the support-based version of the few-exception matching algorithm charges at least \(n\) exceptions in this specific row. The conclusion also holds for the displayed circuit when its equal fanout trees have binary branching: a register copying \(u\) and feeding two further copies occurs in three equations, and its \(n\) coefficient entries are all occupied. Treating the full progression as one modular parameter is a different search problem. [Strict cube minimum](SAME_RANK_CYCLIC_CUBE.md) · [Exact algorithm with exceptional integer coordinates](QUADRATIC_SIGNED_INCIDENCE_FIBERS_WITH_FEW_INTEGER_PARAMETERS.md)
