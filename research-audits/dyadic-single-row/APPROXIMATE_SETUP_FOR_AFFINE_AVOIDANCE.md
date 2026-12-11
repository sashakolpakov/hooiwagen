# Pricing the setup for exact affine coset avoidance

Alexander Kolpakov

For a marked lattice of fixed ring rank, all exact setup calls in [Affine submodule avoidance at all binary heights](AFFINE_SUBMODULE_AVOIDANCE_AT_ALL_BINARY_HEIGHTS.md) can be replaced by zero-error expected quantum quasipolynomial preprocessing. Only the final augmented affine CVP calls remain exact. The number of those calls is polynomial in the written input, their field is unchanged, and their added ring rank is still \(O(\log D)\), where \(D\) is the ordinary dimension. This removes the exact initial closest point, exact projected SVPs, and exact dual nearest representatives from the setup. It does not price the final affine optimization or solve unrestricted SVP.

The proof uses the published approximate SIVP and approximate CVP procedures B(b) and B(c). Choose rational upper bounds \(\Phi=16D\) for the first-vector approximation factor and \(\Psi=33D\) for the CVP factor. These follow from \(\Phi_D=(\sqrt D+7)^2/(2\pi)\) and \(\sqrt{1+4\Phi_D^2}\). All setup calls have ring rank at most the original rank. [Theorems B(b) and B(c)](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

## An approximate flag and a computable exterior word

Let the source be \(C\), target \(t\), and forbidden affine coset \(a+S\), initially with \(S\subsetneq C\) full rank. On each orthogonal projected marked lattice use the first B(b) vector, of length \(t_j\), to add its field line to a flag \(U_j\). Then
\[
        t_j\le\Phi\lambda_1(\operatorname{proj}_{U_{j-1}^\perp}C).
\]
Set \(C_j=C\cap U_j\). Its projection to the new block contains \(m\) independent rotations of length \(t_j\), with \(m\) the field degree. Lift these frames and round in preceding frames. The resulting full ordinary frame is contained in \(C\), though its integer span need not equal \(C\). In block \(j\), its Gram–Schmidt lengths are at most \(t_j\).

Take the first \(i\) for which \(C_i\not\subseteq S\), and let \(g_0=\max_{j\le i}t_j\). An exterior vector \(w\notin S\) has nonzero projection off every \(U_{j-1}\), for \(j\le i\), so \(\|w\|\ge g_0/\Phi\). The lifted frames give an explicit exterior vector of length
\[
                         R\le\sqrt{D+1}\,g_0.               \tag{1}
\]
Test the lifted vectors in blocks \(1,\ldots,i\) only. If one is exterior, use it. Otherwise round an exterior HNF witness in \(C_i\) modulo this prefix frame lattice, which is then contained in \(S\). Its class stays exterior and its length is at most \(\sqrt D\,g_0/2\). Later blocks may have much larger scales and are not used to choose this exterior vector.

Run ordinary nearest-plane rounding in the full ordered frame to obtain \(c_B\in C\) near \(t\). With
\[
                 A_j^2=\frac m4\sum_{h\le j}t_h^2,
\]
the final Gram–Schmidt residual coefficients imply
\[
                       \|\pi_{U_j}(c_B-t)\|\le A_j.        \tag{2}
\]
This is a bound on every flag prefix, not an approximation ratio for the whole target alone.

## Bounding exactly the competitors that can affect the answer

Let \(b_*\) be the unknown unrestricted closest squared distance, and let \(\mathrm{OPT}\) be the unknown permitted optimum. The exterior vector from (1) gives
\[
 \mathrm{OPT}\le b_*+R^2\le B_{\rm pub}:=\|c_B-t\|^2+R^2.  \tag{3}
\]
For the first inequality, if an unrestricted closest word is forbidden, one of its two translates by the exterior vector has cost at most \(b_*+R^2\); otherwise that closest word is already permitted. The public bound can likewise be certified directly from \(c_B\) and the exterior vector.

For any \(x\in C\), round within its fiber \(x+C_j\). The frame covering bound gives
\[
                    b_*\le\|\pi_{U_j^\perp}(x-t)\|^2+A_j^2.
\]
Consequently every point with cost at most \(b_*+R^2\), including every forbidden competitor no dearer than \(\mathrm{OPT}\), satisfies
\[
 \|\pi_{U_j}(x-c_B)\|\le A_j+\sqrt{A_j^2+R^2}\le2A_j+R.    \tag{4}
\]
No exact closest point or value is computed here.

Put \(g_j=\max(g_0,t_1,\ldots,t_j)\) and divide the squared metric on block \(U_j\ominus U_{j-1}\) by \(g_j^2\), obtaining a rational invariant metric \(N\). Summation by parts in (4) yields
\[
                    \|x-c_B\|_N^2\le4D+2.                 \tag{5}
\]
The argument is the same weighted prefix sum as in the exact setup: its upper bound is \(2m\sum_j t_j^2/g_j^2+2R^2/g_0^2\).

Every exterior homogeneous vector has \(N\)-length at least \(1/\Phi\). If its last occupied block has scale \(g_0\), use the earlier exterior bound. Otherwise take the first record \(t_k\) attaining that last scale. The nonzero projection off \(U_{k-1}\) has length at least \(t_k/\Phi\), and all its occupied blocks have that same scale.

## Approximate dual representatives still separate all needed classes

The relative transference bound now gives \(\operatorname{dist}_{N,\#}(h,C^\#)\le D\Phi\) for each character \(h\in S^\#\). B(c) therefore supplies a representative of each required multiple with norm at most \(\Psi D\Phi\). [Relative transference proof](RELATIVE_TRANSFERENCE_FOR_SUBMODULE_AVOIDANCE.md)

Split the character order into its odd and dyadic parts as before. For a resulting order \(d>1\), use multiplier base \(a_0=2\) if \(d\) is odd, and \(a_0=3\) otherwise. Let \(h_s\in a_0^s h+C^\#\) be the approximate representative, and define the known centered offset
\[
       \beta_s=\operatorname{center}(a_0^s h(a-c_B))\pmod1.
\]
For \(z=x-c_B\), the numerator
\[
                          d h_s(z)-d\beta_s                 \tag{6}
\]
is integral. On every point controlled by (5), its quotient by \(d\) has absolute value at most \(\Psi D\Phi\sqrt{4D+2}+1/2\). On forbidden points that quotient is an integer.

Use an integer
\[
                   K\ge\Psi D\Phi\sqrt{4D+2}+1,
                         K=O(D^{7/2}).                      \tag{7}
\]
The same base-two/base-three carry proof, with modulus a power of \(a_0\) exceeding \(10(K+2)\), separates every nonzero character difference from the forbidden list \(d[-K,K]\). The offset \(d\beta_s\) translates the tested scalar residue; the promoted physical row stays \(O\)-linear. There are polynomially many multipliers and residues. The auxiliary track count is at most \((7/2)\log_2D+O(1)\).

Choose the auxiliary weight above \(B_{\rm pub}\). A branch containing a permitted optimum has a lift at the exact auxiliary floor. Any exact closest response on that branch must also be at the floor and have physical cost at most \(\mathrm{OPT}\). By (3)–(5), every possible forbidden response at that cost, including ties, obeys the bounded-reading argument and is excluded. Thus this branch returns an actual permitted optimum. Other branches are verified and repriced. It is unnecessary, and generally false, that (5) holds on the entire larger public ball.

## Lower-rank forbidden lattices and total cost

If \(S\) has lower ordinary rank, first compute a nearest-plane point from any written basis and any exterior vector. These give a public preliminary cap by the same two-sign argument. In a Smith presentation of \(C/S\), bound the free coordinates of \(x-a\) on that cap using the physical dual norm and target \(t-a\). Choose a sufficiently large multiple \(b'\) of the torsion exponent. Then \(S+b'C\) is full rank and agrees with \(S\) on the relevant forbidden displacements. Its permitted set is a subset of the original permitted set and still contains an original optimum, so their optima coincide. Apply the full-rank construction to this replacement. Bounds on \(x-c_B\) alone would not suffice for this step.

There are at most \(r\) projected B(b) calls and polynomially many B(c) calls. Approximate output lengths, frame lifts, rational projectors and normalized Grams have polynomial bit size at fixed \(r\), by the same written Gram and basis bounds as in the exact setup. Powers and residues are handled by integer arithmetic. Thus setup has zero-error expected quantum quasipolynomial cost at fixed ring rank, with polynomial dependence on the input bit length. It is not the deterministic polynomial preprocessing of the original oracle reduction.

The exact queries left are same-field affine CVPs at rank \(r+O(\log D)\) for the original physical objective together with digit-floor tracks. No uniform quasipolynomial bound for those final optimizations is supplied. The earlier [oracle-cost audit](AFFINE_AVOIDANCE_ORACLE_COST_AUDIT.md) distinguishes these calls from bounded-radius and graph-superbase instances. Two independent algebraic reviews checked the approximate flag, prefix rounding, offset carries, and all ties. No numerical experiments or published-manuscript edits were made.
