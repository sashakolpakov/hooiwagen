# One field element per track for the first occupied grade

Alexander Kolpakov

Let \(C\subseteq R^t\), \(R=\mathbb Z[X]/(X^n+1)\), have finite ambient index prime to three. Use ordinary squared coefficient norm and write \(G=R^t/C\). The coordinate syndrome at site \(j\) on track \(i\) is \(X^j g_i\), where \(g_i\) is the image of the first axis on that track. This includes the native dyadic graph and the transport above five.

The signed rotation of the syndrome and a Frobenius automorphism of a small field can act on the same tagged factors. This retains the first occupied grade in characteristic two with a constant-size base field at fixed \(t\). There is a polynomial-size description even of a leaf with exponentially many permitted coefficient values. The time for the final coefficient depends on how one evaluates that description.

## The tag and its detection probability

Write \(\mu\) for the positive minimum. The physical coordinate residues modulo three distinguish all words of energy strictly below \(3\mu\). Indeed, if \(u-v=3w\), saturation at three gives \(w\in C\); the two interior lattice points on the segment force at least one endpoint to have energy at least \(3\mu\). The sharp example and convex-pin version appear in the [CRT readout audit](CHARACTERISTIC_TWO_CRT_READOUT_AUDIT.md).

Choose a power of two \(b>4t+1\) and use \(K=\mathbb F_{b^{2n}}\). Sample one uniform nonzero \(\alpha_i\in K\) per track. At site \(j\) weight the integer choice \(a\) by
\[
 \alpha_i^{\,b^j\,\mathbf1_{a=1\bmod3}
                + b^{j+n}\,\mathbf1_{a=-1\bmod3}} .
\]
The formal monomial in the \(t\) seeds encodes every physical coordinate modulo three. Its base-\(b\) exponent digits are zero or one, and the two indicator positions recover each coefficient residue. The degree in a single seed is at most \((b^{2n}-1)/(b-1)\). In any query with cap \(B<3\mu\), every allowed nonzero word has a different monomial. Thus its sum of weights is zero on empty queries, and on occupied queries is nonzero with probability at least \(1-t/(b-1)>3/4\). This includes interval pins within that cap. The field has binary dimension \(2n\log_2 b\).

Double the cap from one until the first positive result. Along a correct search path the first occupied cap is below \(2\mu\). Bisect to the true integral grade, then bisect each physical coordinate with a fixed prefix to recover a shortest word. A written incumbent bounds the number of doublings. Fresh trials and a union bound on this correct path give any desired bounded error. Delete zero exactly when the pins allow it. Check the returned word and its energy in the input. A false negative can leave the collision-free range; its probability is already in the failure budget.

For an arbitrary supplied cap an additional variable \(T^{q(w)}\) separates the grades. Choosing \(T\in\mathbb F_b^\times\) keeps it fixed under the automorphism below. The coefficient polynomial of some first-grade tag is nonzero in \(T\), with degree at most \(B\). For \(b>8(B+t+1)\), specializing \(T\) and then the independent track seeds fails with probability at most \((B+t)/(b-1)\). For convex pins the least positive grade on the pinned set has distinct tags by strict convexity, even beyond the global near-minimum range. This version uses \(O(n\log(B+t+1))\) bits per field element.

## The signed rotation and an interval product

Use a separate additive energy syndrome to keep the cutoff. Take \(s=\lceil\log_2(B+1)\rceil\) and a dyadic \(E>ntB+2^s-1\); each of the \(nt\) site choices has \(|a|\le\lfloor\sqrt B\rfloor\). The \(s\) slack factors have respective choices zero or \(2^j\), \(0\le j<s\). Asking for energy syndrome \(B\bmod E\) gives exactly one slack choice for each word through \(B\). On the group algebra \(K[G\times\mathbb Z/E]\) use
\[
   \tau\!\left(\gamma [g,h]\right)=\gamma^b[Xg,h].
\]
This preserves multiplication. The leaf at site \(j\) is \(\tau^j F_i\) for the unrestricted site-zero leaf \(F_i\), including the syndrome \(ag_i\) and energy \(a^2\). After \(n\) steps the indicators exchange places in the field, the physical syndrome changes sign and the energy stays fixed. Replacing \(a\) by \(-a\) gives \(\tau^nF_i=F_i\).

For \(P_j=\prod_{a=0}^{j-1}\tau^a F_i\), one has \(P_{2j}=P_j\tau^j(P_j)\). A contiguous interval of any length or starting position has a description with \(O(\log(2n))\) products and indexed automorphisms, with shared subexpressions. For coordinate bisection all earlier values are fixed and their factors multiply to a monomial. At most one site has a partially restricted interval; other free sites form contiguous runs in track order. For the unpinned product, zero return at a fixed energy lies in \(\mathbb F_b\); its field trace from \(K\) is zero because \(2n\) is even.

## A binary description of a full quadratic leaf

Use gates for linear pushforwards of finite group algebras, monomial shifts, automorphisms, addition and multiplication. A gate on an explicit dense table can cost time proportional to the group order.

Use \(H=E\) in the near-minimum version, and \(H=E(b-1)\) when \(T\) is present. Let \(L=\operatorname{lcm}(\exp G,H)\). In the temporary group \(\mathbb Z/L\times\mathbb Z/H\), the affine operation
\[
     \mathcal T_c[t,h]=[t+c,h+2ct+c^2]
\]
is one group automorphism followed by one monomial shift, since \(H\mid L\). It sends \([a,a^2]\) to \([a+c,(a+c)^2]\). For \(S_j=\sum_{a=0}^{j-1}[a,a^2]\) use
\[
 S_{2j}=S_j+\mathcal T_j S_j,\qquad S_{2j+1}=S_{2j}+[2j,(2j)^2].
\]
One arbitrary interval thus takes \(O(\log(2+\text{length}))\) gates. For the tags split into three residues \(a=3u+r\). Build the interval for \(u\), apply the homomorphism \([v,h]\mapsto[3v,9h]\), then \(\mathcal T_r\), and multiply by the common tag for that residue. Finally push \([v,h]\) to \([vg_i,h\bmod E]\), also multiplying by \(T^h\) in the arbitrary-cap version. The character is well defined because \(b-1\mid H\). All indices, maps and seeds in the complete straight-line description have polynomial binary length. Expected polynomial-time finite-field construction suffices.

The remaining operation is evaluation of one specified coefficient of this circuit. In the dyadic case even the first minimum can change between two products agreeing below augmentation order \(Q/2\), including with coherent tags. An exact evaluator at two five-primary primes has a measured cost depending on a normalized Euclidean radius. [Low-order comparison and trace calculation](CHARACTERISTIC_TWO_CRT_READOUT_AUDIT.md) · [Five-primary evaluator](FIVE_ADIC_WEIGHTED_FIRST_GRADE.md) · [Earlier periodic product](TWO_BIT_SYNDROME_ORBITS.md)

A finite check used \(n=2,Q=8,b=16\), track seeds 7 and 11 in the binary polynomial basis with modulus \(x^{16}+x^{12}+x^3+x+1\), and the two slopes \(1,5\). At caps \(1,2,3,7,8\), with the first input coordinate free or restricted to positive values, all 20 computed coefficients agreed with direct integer enumeration. The unrestricted first grades were 2 and 8. The check exercised the quadratic shear, slack bits, signed wrap, field multiplication and zero deletion.
