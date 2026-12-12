# Joint energy ceilings on modular guide families

Let \(P=\ker(\sigma:R\to\mathbb F_p)\) be the original split-prime ideal with the squared coefficient norm \(q\). For a written native center \(c_i\in P\), native guide lattice \(\Gamma_i\subseteq P\), and multiplier \(a_i\in R\) with \(\sigma(a_i)\ne0\), consider the modular test

\[
                   f\in c_i+\Gamma_i+a_iR .
\]

The original prime test makes this equivalent to \(f\in c_i+\Gamma_i+a_iP\) on native \(f\). A small image of \(\Gamma_i\bmod a_iR\) can be priced by named fibers. The following different test applies to simultaneous or partial matches regardless of these image sizes. [Named fibers from modular guides](CONGRUENCE_DITHER_ANCHORS.md)

## Repair without identifying a guide residue

Compute \(K_i=a_i^{-1}(\Gamma_i\cap a_iR)\) by integer normal form. This is a sublattice of \(P\), since \(\sigma(a_i)\ne0\). Let \(V_i=\mathbb R K_i=a_i^{-1}\mathbb R\Gamma_i\), let \(\Pi_i\) be the orthogonal projector onto \(V_i^\perp\), and let \(\rho_i^2\) be a certified covering-radius bound for \(K_i\) in \(V_i\). The sum \(\sum_j\|b_j^*\|^2/4\) from any Gram–Schmidt basis gives such a bound. Write \(S_i\) for the rational coefficient matrix of multiplication by \(a_i^{-1}\) and \(M_i=S_i^\mathsf{T}\Pi_i S_i\).

Suppose a shortest \(f\) passes this test. Choose any witnessing \(\gamma_i\in\Gamma_i\), and put \(h_i=(f-c_i-\gamma_i)/a_i\in P\). Its projection onto \(V_i^\perp\) is \(\Pi_i S_i(f-c_i)\), independent of \(\gamma_i\). Round the other projection to some \(k_i\in K_i\) inside the covering-radius bound. If \(h_i-k_i=0\), then \(f\in c_i+\Gamma_i\). Otherwise \(h_i-k_i\) is a nonzero native word, so minimality and orthogonality give

\[
                  q(f)\ \le\ \rho_i^2+(f-c_i)^\mathsf{T}M_i(f-c_i).
\]

Every shortest word that matches several windows is therefore in one of their explicit affine guide lattices or obeys all of these simultaneous inequalities. The proof uses no value of the original minimum. With a certified lower bound \(\mu_0\), its version with \(\mu_0\) on the left holds for every native word in the chart outside the affine exceptions. [Projected separation from one known native sublattice](ANCHOR_QUOTIENT_FIBER_CUT.md)

## Aggregate before listing any residues

For a collection of homogeneous windows \(c_i=0\), take nonnegative rational weights \(w_i\). Put

\[
 A=\Bigl(\sum_i w_i\Bigr)I-\sum_i w_i M_i,\qquad C=\sum_i w_i\rho_i^2 .
\]

The common chart, outside the explicit exceptions, can retain a minimum only where \(f^\mathsf{T}A f\le C\). If \(A\succeq \beta I\) for a written rational \(\beta>0\), every such minimum has \(q(f)\le\lfloor C/\beta\rfloor\). This gives a lower ceiling for the branch without a known \(\mu\). At a tested integer grade above that ceiling, it suffices to price the explicit affine exceptions and check the other modular conditions there. These are linear congruences, intersected with each exception by HNF. For small guide ranks this is exact low-dimensional SVP or affine CVP, with a lower-cost solution returned whenever one exists. The cost of the matrix certificate is polynomial in the written inputs, independent of all guide image sizes.

For translated windows and a tested exact grade \(E>0\), put \(M=\sum_iw_i M_i\), \(b=\sum_iw_iM_i c_i\), \(c=\sum_iw_i c_i^\mathsf{T}M_i c_i\), and \(C_E=(\sum_iw_i)E-\sum_iw_i\rho_i^2\). Every uncovered exception-free minimum on the common chart then has \(\sum_iw_i(f-c_i)^\mathsf{T}M_i(f-c_i)\ge C_E\). A written rational \(\alpha\) with

\[
                  \begin{pmatrix}\alpha I-M&b\\
                       b^\mathsf{T}& C_E-c-\alpha E
                   \end{pmatrix}\succeq0
\]

certifies the reverse inequality on the entire exact grade. Strict positivity proves emptiness in this clause. At equality, \((f,1)\) lies in the rational kernel of this matrix, giving actual affine equations. For a sublevel upper bound in place of the exact grade, the same matrix suffices when \(\alpha\ge0\).

The same price gives a bound on unknown overlap. For a minimum \(f\) at energy \(E\) outside all explicit guide lattices, let \(z_i\) indicate its actual membership in each proposed modular window. Use \(c_i=0\), and let \(mI\succeq\sum_iw_i M_i\). Nonnegativity of the unmatched quadratic forms gives

\[
             \sum_i w_i z_i(E-\rho_i^2)\ \le\ mE .
\]

One can discard windows with \(\rho_i^2\ge E\) from the weighted test. Any proposed overlap requirement that violates this inequality can be pruned without listing the set of matching windows.

In particular take all rotations of one homogeneous scalar window with modulus \(D\), guide radius \(\rho\), and nonzero guide space \(V\). Signed rotations \(J^j\) preserve \(P\), the norm, and the guide covering radius. The average projection onto \(J^j V\) is positive definite since the rotations of any nonzero \(g\in V\) span the field. If its least eigenvalue is at least a known \(\lambda>0\), a minimum of energy \(E>\rho^2\) outside the explicit rotated lattices can match at most

\[
                      \frac{n(1-\lambda)E}{D^2(E-\rho^2)}
\]

of these rotated windows. Any rational lower eigenvalue bound verified by the matrix test suffices. This is a bound on possible overlap, with no premise on the distribution of the native shell.

## A congruence at the energy boundary

At a grade \(E\) with \(C=\beta E\) in the homogeneous certificate, equality forces \(f\in\ker(A-\beta I)\). It also forces equality in every positive-weight nearest-plane estimate if the corresponding \(\rho_i^2\) is the Gram–Schmidt sum. In particular, for a positive-rank \(K_i\) with last Gram–Schmidt vector \(v_i\),

\[
                 2\langle h_i,v_i\rangle/\|v_i\|^2\ \in\ 1+2\mathbb Z .
\]

To see this, the last Babai coordinate contributes error of magnitude at most \(1/2\) independently of all earlier coordinates. Equality in the total sum of squares requires every coordinate to attain its own bound. Changing the witnessing \(\gamma_i\) changes \(h_i\) by an element of \(K_i\); this changes the displayed doubled reading by an even integer. Thus the oddness condition is intrinsic to \(f\) on the chart.

Impose the equation \(f=c_i+\gamma_i+a_i h_i\) with \(\gamma_i\in\Gamma_i,h_i\in P\), add the displayed linear condition on \(h_i\) after clearing denominators, and project by HNF back to \(f\). This gives a genuine affine congruence on the original search space without identifying any guide class. The same argument applies at equality in the augmented translated certificate. On a homogeneous chart the origin fails the congruence, so the intersection, if nonempty, is proper even when the quadratic equality adds no rational equation. One still tests the explicit exception lattices separately.

## Transporting one guide between scalar moduli

For scalar \(D\) coprime to \(p\), \(\Gamma_D=(\Gamma\cap D R)/D\) has the same real span as the original guide lattice. In a Smith basis of the integer saturation of \(\Gamma\), an invariant \(s_j\) becomes \(s_j/\gcd(s_j,D)\). Thus \(D\mid D'\) implies \(\Gamma_D\subseteq\Gamma_{D'}\), and a radius bound at \(D\) is also valid at \(D'\). The singleton energy ceiling is \(\rho_D^2/(1-D^{-2})\) for \(D>1\), so a strict exclusion outside \(\Gamma\) propagates to all tested multiples. For pairwise coprime scalar moduli, matching the same translated \(\Gamma\) at all moduli is equivalent to matching it at their product. Combine coefficients in any fixed guide basis by integer CRT. Consequently a product precision can exclude all new minima on that common chart even when each low-precision certificate misses. Different guide spaces can use the aggregate matrix instead.

## Dividing a written incumbent in its native basis

The underlying repair can also improve an input incumbent directly. For a written nonzero \(f\in P\), choose any written integer basis \(g_1,\ldots,g_n\) of \(P\) and any scalar \(D>1\) coprime to \(p\). Compute the integral basis coefficients \(z_i\) of \(f\). Let \(\Gamma\) be generated by precisely those \(g_i\) for which \(z_i\not\equiv0\bmod D\). The fit \(f\in\Gamma+D P\) now holds by construction, and its divided intersection is \(\Gamma_D=\Gamma\) because a basis subset is primitive in \(P\). The following explicit tail is native.

\[
                         v=\sum_{D\mid z_i}(z_i/D)g_i .
\]

Every choice of representatives for the active coefficients modulo \(D\) changes the divided tail by an element of \(\Gamma\). For a translation-compatible nearest-plane rule, the residual is the same on this entire translated lattice. Thus subtract the nearest-plane point of \(\Gamma\) from \(v\), dropping all other modular choices. If some nonzero \(z_i\) is divisible by \(D\), the residual is nonzero by basis independence. If every such coefficient is zero then \(f\in\Gamma\) and this move gives zero. The generic length bound is \(\|\Pi f\|^2/D^2+\rho_D^2\). The explicit residual energy can be lower, and both its energy and membership are directly verified.

The rotated basis \(J^j g_i\) is another integral basis of the same \(P\). From any native short-row list, try its least rows as incumbents against the whole written menu of rotated bases and moduli. Exact coordinate solving and nearest-plane reduction cost polynomial bit work per attempt, with no physical pattern or named fiber supplied. In an integer cap \(B\), at most \(B-1\) successive strict improvements are possible, but there is no proof that an improving move exists at every nonminimum incumbent.

## Exact native check

Take \(n=8,p=3217,\omega=279\), with the standard last-pivot integer basis and exact-Gram LLL. Its incumbent has energy 11. Use only rows of energies \(12,14,13,14,15\) as guides. Five windows at \(D=2,3,5,7,11\) use rotated subsets of these rows of ranks \(3,3,4,4,4\), respectively. The subsets and rotations were selected in a finite scan of the input guide matrices. No shortest word was used in that selection. Each is a subset of a full rotated native basis; since \(D\) is coprime to \(p\), its divided intersection \(K_i\) equals the original guide lattice.

Each separate energy ceiling is above 11. With weights \(D_i^2\), exact rational elimination certifies \(\sum_i \Pi_i\prec 4I\). The joint ceiling lies strictly between 10 and 11. Each separate code has its full expected size \(D_i^{\operatorname{rank}\Gamma_i}\), and the coprime product of their sizes is over four trillion. The certificate does not enumerate this product.

The independent original split enumeration finds 16 minima of energy 11. Two lie on a supplied guide lattice, both at modulus five. Neither fits the other modular tests jointly. All other minima are ruled out of the common chart by the weighted ceiling. The replay also measures individual native occupancy, with counts \(0,0,2,0,0\), so this example separates the collective analytic certificate from its corresponding individual bounds.

At \(n=16,p=577,\omega=400\), a written LLL row \(b\) of energy four gives the guide \(2J^{28}b-b\) of energy twelve. For its line and scalar two the ceiling is exactly four. Both of the 96 independently enumerated shortest words that match this modular line satisfy the rational orthogonality equation and the odd reading from the tangency cut.

The direct move also works on two inputs where the written basis misses the original minimum. At \(n=16,p=99713,\omega=43978\), all 512 attempts on the least LLL rows, rotations and moduli \(2,3,5,7\) use only the original input. The successful modulus-two move at the first rotation has seven active rows and improves the incumbent from ten to eight. At \(p=47809,\omega=21588\) the corresponding 768 attempts improve nine to eight with nine active rows. Independent split searches certify both minima. The existence or coverage of suitable guide windows across all dense inputs remains open. [Exact replay](../code/experiments/collective_guide_ceiling.py)
