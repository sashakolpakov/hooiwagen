# Quadratic cuts from distinct integer combinations of rotated readings

Use the marked integral lattice, physical cap, coordinate bound \(R\), and integral grade normalization of [the rotation ordering and gap theorem](SEPARATING_ORDERED_ROTATION_READINGS_AND_DECODING_THEIR_SMALLEST_GAPS.md). Write \(J\) for the primitive \(2n\)-th root action and use exactly one selected maximum in each nonzero orbit. The ordering theorem separates the projection obtained by requiring distinct positive rotation magnitudes. The field mark supplies additional exact inequalities on the same first and second moments. Subset sums of physical rotations are distinct before the scalar reading is applied. A reading injective on a suitably enlarged integer box preserves that distinctness. The inequalities below use all these sums while computing just binomial coefficients and powers.

Choose a positive integer \(T\) as part of the reading design. For the original integral coordinates choose a superincreasing row \(b\) of the required characteristic parities, now using \(b_j>2TR\sum_{i<j}b_i\). For the first coefficient use one or two as dictated by its parity, and subsequently the least admissible coefficient. Nearest-integer decoding is injective on \([-TR,TR]^d\), with \(O(d\log(2TR))\) bits per coefficient. Thus a binary-large \(T\) is allowed and changes the numerical reading and potentially the representative. Fix this reading once before a run. Its orbit magnitudes satisfy all the earlier ordering tests for \(T\ge1\), and its original difference decoder works for \(T\ge2\). Let \(M=b(y)\) at a selected vertex, \(z_i=b(J^i y)\) for \(0\le i<n\), \(m=\mathbb E M\) and \(s_i=\mathbb E z_i^2\), with \(s_0=\mathbb E M^2\). These expectation symbols denote linear trial coordinates even at an exterior query. Use \(\Delta=2\) at a single integral grade and \(\Delta=1\) for a cap without a parity constraint.

## Lower bounds from many one-dimensional integer outcomes

For any nonzero word \(y\), the vectors \(J^i y\), \(0\le i<n\), are rationally independent. Indeed a nonzero degree less than \(n\) rational polynomial gives a nonzero scalar in the field and hence an invertible map on every field track. A codebook of distinct integer polynomials in these powers therefore has distinct physical outputs on \(y\). When every coefficient vector in the codebook has \(\ell_1\)-norm at most \(T\), those outputs are in the protected box, so their \(b\)-labels are distinct integers. The source need not admit another description.

For \(N\) equally weighted distinct real numbers on a grid of step \(e>0\), the variance is at least \(e^2(N^2-1)/12\). The pairwise-difference formula for variance gives this by sorting: the \(j,i\) difference for \(j>i\) is at least \((j-i)e\), and summing gives the variance of \(N\) consecutive grid points. Apply this fact to each individual physical word before averaging over the unknown words.

* For any \(k\) rotation sites and \(1\le h\le\min(k,T)\), take every sum of \(h\) distinct sites with arbitrary signs. There are \(N=2^h\binom{k}{h}\) distinct labels, each of parity \(hg\bmod2\) at grade \(g\), hence of common grid step \(\Delta\). Their mean is zero and their variance is \((h/k)\sum_{i\in S}z_i^2\), by averaging signs and supports. Every queried point of the physical hull obeys
\[
       \sum_{i\in S} s_i\ \ge\ \frac{k\Delta^2}{12h}\left(\left[2^h\binom{k}{h}\right]^2-1\right).
\]
In particular \(T=2\), as in the previous difference decoder, gives order \(k^5\) from signed pairs.
* For positive integer \(K\) with \(kK\le T\), use all coefficient vectors in \([-K,K]^k\). Now \(N=(2K+1)^k\), zero mean and independent coefficient variance \(K(K+1)/3\). Their common grid step may be taken as \(e=1\), or \(e=2\) at an even grade. In general the coefficient-sum parity varies, so a factor of two is not claimed at an odd grade. The resulting bound is
\[
        \sum_{i\in S}s_i\ \ge\
        \frac{e^2\big((2K+1)^{2k}-1\big)}{4K(K+1)} .
\]
Both rules apply to all subsets of a given size by testing the \(k\) smallest queried entries. The sets of sites may include \(i=0\). Their restrictions to just the nonmaximal sites are equally valid.

The same cube rule works for a measured group of independent combinations of the sites. Take any \(k\) independent integer polynomials \(P_j\) of degree less than \(n\) with \(K\sum_j\|P_j\|_1\le T\), and put \(v_j=b(P_j(J)y)\). Independence keeps the cube outputs distinct and the coefficient bound puts them all in the decoding box. The same lower bound, always with \(e=1\), applies to \(\sum_j\mathbb E v_j^2\), a linear functional of the original second moment including its cross entries. The rule tests a supplied or computed bank in polynomial bit time; it does not require finding a best bank.

## Upper bounds near the selected maximum

Let \(S\) consist of \(k\ge1\) nonmaximal sites and \(2kK\le T\). At an individual representative choose the signs \(\epsilon_j=\operatorname{sign}(z_j)\), and put \(d_j=M-\epsilon_jz_j>0\), an integer multiple of \(\Delta\). The polynomials \(1-\epsilon_jX^j\) for \(j\in S\) are independent over the rationals because their positive exponents are different. The signed or unsigned coefficient cube of these polynomials therefore gives distinct \(b\)-labels. Its maximum coefficient \(\ell_1\)-norm is at most \(2kK\), as required. This argument uses the signs only inside the proof.

The \((K+1)^k\) subset sums \(\sum c_jd_j\) for \(0\le c_j\le K\) lie between zero and \(K\sum d_j\) on the \(\Delta\)-grid. Therefore \(K\sum d_j\ge\Delta((K+1)^k-1)\). The signed cube and the variance argument give \(\sum d_j^2\ge\Delta^2((2K+1)^{2k}-1)/(4K(K+1))\). Since \(M^2-z_j^2=(M+|z_j|)d_j\) dominates both \(M d_j\) and \(d_j^2\), this proves the two original lifted inequalities
\[
 \begin{split}
    k s_0-\sum_{j\in S}s_j&\ge \frac{\Delta((K+1)^k-1)}{K}\,m,\\
    k s_0-\sum_{j\in S}s_j&\ge \frac{\Delta^2((2K+1)^{2k}-1)}{4K(K+1)} .
 \end{split}
\]
Test all \(k\)-subsets by their \(k\) largest nonmaximal second moments. There is no sign enumeration or subset enumeration at the query. All right-hand sides have polynomial bit size even for \(T,K\) given in binary, and one can choose the largest allowed \(K\) for a single trial. All \(h,k\le n\) signed-support tests cost polynomially many arithmetic operations with polynomial bit lengths. One may test all admissible \(k\) with \(K=\lfloor T/(2k)\rfloor\) in the upper rule and \(\lfloor T/k\rfloor\) in the lower rule, omitting cases with \(K=0\).

The upper rule excludes strict interior points of the previous ordering-only relaxation. At any allowed \(M\), put the first \(k\) smaller alphabet values counted from the top, \(M-i\Delta\), \(1\le i\le k\), into a named subset. Fill the other slots by the ordering rule. This permitted tuple has \(ks_0-\sum_{j\in S}s_j\le\Delta k(k+1)M\). For \(k\ge5\), \(K=1\) and \(T\ge2k\), the first upper inequality has the strictly larger right-hand side \(\Delta(2^k-1)M\). Whenever the ordering polytope is nonempty with \(n\ge k+1\), mixing this tuple with a sufficiently small positive weight on any relative-interior point gives another strictly excluded tuple, now in its relative interior. This comparison is between relaxations of the same chosen reading, without an asserted enclosing-oracle trajectory.

For a positive cap \(U\), any of the lower bounds \(C\) for a named set provides an input-derived emptiness certificate when \(CG-U\sum_{i\in S}(bJ^i)^t(bJ^i)\) is positive definite. The same follows for a bank of combinations with its own reading rows. All eligible physical words would have sum of reading squares at least \(C\), contradicting that strict matrix inequality. More generally a failed moment inequality is already a rational quadratic separator on the original selected hull. Large \(T\) increases the size of the reading values as well as the count on the right. There is no unconditional price bound for the remaining queries or probability of encountering a failed cut.
