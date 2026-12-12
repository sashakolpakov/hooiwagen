# Expected time for the complete shortest shell after shuffled shears

For every fixed number of passes, the public-column solver for a shuffled systematic graph can be completed to an always-correct deterministic algorithm. If the graph modulus is at most \(M\) and the ordinary dimension is \(D\), its expected bit cost is \(D^{O(M^2)}\operatorname{poly}(\beta,\log(M+2))\) over the presentation of **each fixed graph and lift**. The proof also permits a visit order chosen from previous passes before any donor in the new pass is seen. It starts with the inverse coordinates of one fixed original axis. [Graph model and public-column theorem](SHUFFLED_SHEAR_GRAPH_SVP.md)

## A tail bound for the inverse support

In one pass, visit every column index once. When visiting \(i\), add a signed copy of column \(j\) to it, where \(j\) is uniform among the \(D-1\) indices distinct from \(i\). Conditional on the past and the full visit order of this pass, these source draws are independent and uniform. This includes independent uniform visit orders. Write \(S_h\) for the product of the column operations in chronological order and \(K_h=|\operatorname{supp}(S_h^{-1} e_i)|\) for a designated original coordinate \(i\).

**Bin lemma.** Fix \(h\), a support fraction \(0<\epsilon<1\), and any rate \(A>0\). For all sufficiently large \(D\), uniformly in the designated original coordinate,
\[
  \Pr(K_h>\epsilon D)\le e^{-AD}.
\]

**Proof.** A column update on the right is \(I+\sigma E_{ji}\). Acting on a coordinate vector, its inverse retains the term at \(i\) and sends a signed copy to \(j\). The inverse updates act on an original coordinate vector in chronological order. Starting from a single site in one pass, only the newly reached site can continue the trajectory, and only if its own visit is later. A jump to an already visited site contributes one terminal endpoint. For \(k\) initial sites the output support lies in the union of \(k\) such paths, even if terms cancel.

Condition on the past and the order. Divide the order into \(b\) consecutive bins of sizes differing by at most one. Let \(W\) count indices whose source lies in their own bin. For \(D\ge 2b\), the conditional distribution of \(W\) is dominated by \(\operatorname{Bin}(D,2/b)\). Indeed the relevant indicators are independent and each success probability is at most \((\lceil D/b\rceil-1)/(D-1)\). A path has at most \(b-1\) forward transitions to a different bin and one terminal jump. In the union, a forward same-bin edge needs to be counted only once, since its tail determines its head. If \(K'\) is the support size after the pass, this gives
\[
 K'\le k+k(b-1)+k+W\le (b+2)k+W.
\]
Choose a fixed \(b\) large enough that
\[
 \Pr(W>\epsilon D/2)\le
 \left(\frac{4e}{b\epsilon}\right)^{\epsilon D/2}
 \le e^{-(A+1)D}.
\]
For \(h=0\) the assertion follows from \(K_0=1\). For the inductive step apply the assertion for \(h-1\) at fraction \(\epsilon/[2(b+2)]\) and rate \(A+1\). Outside the two exceptional events the displayed support bound gives \(K_h\le\epsilon D\). Their probabilities add to at most \(2e^{-(A+1)D}\le e^{-AD}\). The induction uses fixed parameters and allows its starting dimension to depend on \(h,\epsilon,A\). ∎

## The public algorithm

Let \(n\) be a power of two, \(D=2n\), \(R=\mathbb Z[X]/(X^n+1)\), and \(q_0\) the ordinary squared coefficient norm. The underlying graph and metric are
\[
 L=\{(u,v)\in R^2:v=fu\bmod mR\},\qquad
 q(u,v)=(q_0(u)+q_0(v))/m .
\]
Assume \(f\) is a unit modulo \(mR\), the ordinary Gram is integral, and \(2\le m\le M\). The systematic basis consists of the rotations of \((1,f)\) for an arbitrary chosen lift of \(f\), followed by those of \((0,m)\). The only input to the solver is the resulting integral Gram \(G\), the integral isometric action \(J\) of \(X\), and the bound \(M\). Write \(\beta\) for the bit length of the marked input.

For a nonzero written lattice word \(z\), the **line test** takes the saturated intersections of \(L\) with the rational span of its \(J\)-rotations and with the orthogonal complement of that span. The deterministic constructive test for lattices over CM-orders checks whether both marked intersections are copies of \((R,tq_0)\) for the same integer \(1\le t\le M\). A positive answer supplies a square integer matrix \(W_0\) of rotated axes, independently checked by \(W_0^TGW_0=tI_D\). Every word \(x\) then has integer readings \(u=W_0^TGx\) with \(\|u\|^2=tq(x)\). Enumerate all \(u\) of squared norm at most \(t^2\), invert the readings, and retain the integral \(x\). This produces the complete ball through \(t\), which contains the axes and therefore the entire first shell. A rejected line costs polynomial time in its input. A passing line costs an additional \(D^{O(M^2)}\operatorname{poly}(\beta,\log(M+2))\), incurred only once, since every such integer reading has one-norm at most \(t^2\). Any nonzero vector of the original second lane passes, since the two intersections are \((0,mR)\) and \((mR,0)\). Invertibility of \(f\bmod mR\) gives the latter equality. [Full line test and bit bounds](SHUFFLED_SHEAR_GRAPH_SVP.md) · [Lenstra and Silverberg](https://arxiv.org/abs/1706.07373)

First test all written basis columns, stopping at a passing line. On failure enumerate subsets \(U\) of the written coordinate indices in order of increasing cardinality. For each \(U\), enumerate all nonzero words of squared norm at most \(M\) in the ordinary sublattice \(L_U\) generated by the indicated columns. Apply the line test to each word, stopping at the first success. The written coordinates of the designated original axis \((0,m)\) have support of size \(K_h\), and its squared norm is \(m\le M\). Consequently the algorithm stops by the end of subset size \(K_h\) on **every** presentation in the model. The solver receives neither the hidden support nor the native axis.

## Cost of one support

For a rank-\(j\) integral ordinary lattice and a positive integer \(\ell\), the number of words of squared norm exactly \(\ell\) is at most
\[
 \binom{j+2\ell}{2\ell}\le(j+1)^{2\ell}.
\]
For each point \(w\) on the shell form the polynomial
\[
 p_w(x)=\prod_{a=-\ell}^{\ell-1}
            \frac{\langle w,x\rangle-a}{\ell-a}.
\]
It takes value one at \(w\). For a different shell point its inner product with \(w\) is an integer in \([-\ell,\ell-1]\), by Cauchy–Schwarz with its equality case. Thus the polynomials are linearly independent on that shell. Counting monomials of degree at most \(2\ell\) gives the first bound, and encoding a monomial by \(2\ell\) slots with \(j\) variables and a placeholder gives the second. The full ball contains at most \(1+\lfloor M\rfloor(j+1)^{2\lfloor M\rfloor}\) points.

Compute the complete set of signed Voronoi facet vectors of \(L_U\) by the deterministic Micciancio–Voulgaris algorithm in \(2^{O(j)}\operatorname{poly}(\beta)\) time. There are at most \(2(2^j-1)\) such vectors. To use a formulation taking rational Euclidean coordinates, factor the written principal Gram as a rational \(LBL^T\) with positive diagonal \(B\). Express each diagonal entry \(a/b\) as a sum of \(O(\log(ab+1))\) rational squares by expanding the integer \(ab\) in binary. A set bit in an even position contributes a square and one in an odd position contributes two equal squares. Divide the square roots by \(b\) and use separate coordinate blocks for different diagonal entries. Multiplication by \(L^T\) gives a rational Euclidean realization of polynomial bit size and lattice rank \(j\). [Micciancio and Voulgaris, *A deterministic single exponential time algorithm for most lattice problems based on Voronoi cell computations*](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

Start a breadth-first search at zero, adding signed facet vectors and retaining unseen points of squared norm at most \(M\). Every nonzero lattice point \(x\) lies strictly outside the closed Voronoi cell of zero, because it is closer to itself. It violates a facet inequality, so some listed \(v\) has \(2\langle x,v\rangle>q(v)\) and \(q(x-v)<q(x)\). Repeated strict descent stays in the ball and ends at zero. Reversing these paths proves completeness of the traversal. Coordinates of its points have polynomial bit length by the eigenvalue bound for a positive integral Gram and the cap \(M\). Thus, for an absolute constant \(C>1\), the full cost per subset of size \(j\), including rejected line tests, is at most
\[
 C^j D^{O(M+1)}\operatorname{poly}(\beta,\log(M+2)),
\]
apart from the single successful terminal enumeration.

For fixed \(M\) a shorter implementation is possible. Choose an integer \(b>2\sqrt M\), enumerate the \(b^j\) classes of \(L_U/bL_U\), and find a nearest point to zero in each by exact CVP. Two points of the ball cannot belong to one class, since their distance would be at least \(b\), since \(L_U\) is integral, and at most \(2\sqrt M\) by the triangle inequality. Checking the returned points therefore enumerates the entire ball. The facet implementation above keeps \(C\) independent of \(M\).

## Paying for failed presentations

For independent shuffles the raw-column theorem bounds the probability that the first stage fails by
\[
 \exp\!\left(-\lfloor n/2^{h+1}\rfloor\,8^{\,1-2^h}\right).
\]
For fixed \(h\ge1\) this is at most \(e^{-c_hD}\) for large \(D\), with \(c_h=8^{1-2^h}/2^{h+3}>0\). For visit orders fixed conditionally on the preceding passes the pure-ancestry recurrence gives the same conclusion with a different positive \(c_h\). Specifically, if \(s\) pure columns enter a pass, its first \(\lfloor s/2\rfloor\) visits to previously pure targets each have conditional probability at least \(\lceil s/2\rceil/(D-1)\) of receiving a distinct still-unvisited pure donor. Chernoff and induction give failure at most \(h\exp[-(n/2)12^{-2^h}]\) for sufficiently large \(n\). Thus one can use \(c_h=12^{-2^h}/8\) in this model. [Order-uniform recurrence and finite-degree qualifications](research-audits/cm-packet-audit/SHEAR_PRESENTATION_AUDIT.md)

Write \(F\) for the failure event, and \(H(x)=-x\log x-(1-x)\log(1-x)\). Up to the common bit-cost factor from the preceding section, searching through support size \(\epsilon D\), for \(0<\epsilon<1/2\), costs at most
\[
 \sum_{j\le\epsilon D}\binom Dj C^j
 \le (D+1)\exp\!\bigl(D[H(\epsilon)+\epsilon\log C]\bigr).
\]
The unrestricted sum is \((1+C)^D\). Choose fixed \(\epsilon\) such that \(H(\epsilon)+\epsilon\log C<c_h/2\), and apply the bin lemma at any rate \(A>\log(1+C)+1\). On \(F\cap\{K_h\le\epsilon D\}\), bound the cost by the small-support sum and the probability by \(e^{-c_hD}\). On \(F\cap\{K_h>\epsilon D\}\), bound the cost by the unrestricted sum and the probability by \(e^{-AD}\). These two products bound the expected weighted subset work by
\[
  (D+1)e^{-c_hD/2}+\exp\bigl(-D[A-\log(1+C)]\bigr).
\]
No independence between failure and inverse support is needed. Multiplying by the common per-support factor and adding the public trials and the one terminal enumeration gives the stated expected bound. The input bit factor can be taken uniformly over presentations. Each of the \(hD\) elementary shears changes the maximum entry bit length of the Gram and marking by \(O(1)\), so the maximum written bit size is polynomial in the systematic input size and \(hD\). Equivalently the expected running time divided by its common polynomial written-size factor obeys the same dimension bound.

At fixed \(h,M\) this gives classical expected polynomial time, including the cost of presentations that fail the public-column stage. For \(M^2=O(\log D)\) it gives \(D^{O(\log D)}\operatorname{poly}(\beta)\), and for \(M=\operatorname{polylog}D\) it gives \(\exp(\operatorname{polylog}D)\operatorname{poly}(\beta)\). The constants and the starting dimension depend on the fixed number of passes. This expectation concerns the specified random donor law. For even modulus, adversarially dependent donors in two passes can force every nonzero word of either native lane to have \(\Omega(n^{1/3})\) written support. That example limits this fallback's sparsity guarantee without proving a lower bound for shortest-vector search. [Two-pass construction](TWO_PASS_LANE_SUPPORT.md)
