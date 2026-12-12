# Recovering a conductor lift and the cost of averaging the residual tests

Alexander Kolpakov

At a native orthogonal even/odd cut of a unary coefficient ideal, one tagged homogeneous call in half the degree recovers every integral scalar lift passing the operator-norm test below. The coefficient height and support of the lift are unrestricted. There is also a family built from every unary coefficient ideal in one quarter of the degree on which even the best weighted combination of the two-residual tests misses the true minimum. The sharp limiting operator bound on this family is \(7\); certification needs at most \(34/5\). Both statements use the original coefficient metric on the pure residuals. [Original conductor graph and weighted sufficient test](../../CONDUCTOR_GRAPH.md) · [Native projected search and restricted lift families](SPARSE_SYNDROME_FIRST_MINIMUM.md)

## One acquisition at the half-minimum decoding radius

Write \(K=\mathbb Q(\zeta)\), \(n=[K:\mathbb Q]\) dyadic, \(F=\mathbb Q(Y)\) for \(Y=\zeta^2\), and \(O=\mathcal O_F\). For the unary coefficient ideal \(C\), a word \(u+\zeta v\) costs \(q(u)+q(v)\), where \(q\) is the squared coefficient norm in \(F\). Both projections are the fractional ideal \(P\) and both pure arms are \(A\subseteq P\). The common label requires \(v=\eta u\bmod A\), with \(\eta^2=Y^{-1}\) on \(P/A\). These data are computable by integer linear algebra. A full scalar lift \(U\) maps \(P\) into \(P\) and induces \(\eta\) on the quotient. Since \((P:P)=O\), it is integral. Put \(s=\max_\sigma|\sigma U|\) and let \(\mu\) denote squared minimum.

For any such lift the two residuals \(v-Uu,\ u-UYv\) belong to \(A\). Their joint squared operator norm is at most \((1+s)^2\). Vanishing of either residual puts the word or its rotation on the graph \((p,Up)\). An upper bound from a pure or graph word and the two-nonzero-residual lower bound give the sufficient test
\[
       (1+s)^2 \min\{\mu(A),(1+s^2)\mu(P)\}\le 2\mu(A).                 \tag{1}
\]
When it passes, the minimum is exactly the smaller of \(\mu(A)\) and the minimum on \(P\) for \(q(p)+q(Up)\). Both witnesses lift. The use of \((1+s^2)\mu(P)\) makes (1) checkable before optimizing the graph.

Obtain \(\mu(A)\) and a shortest \(p\in P\) from two unary half-degree homogeneous calls. Test \(U=0\) directly. For a nonzero integral \(U\), \(s\ge1\), so the pure term cannot make (1) pass. The identity
\[
        (1+s)^2(1+s^2)/s^2=(s+s^{-1})(s+s^{-1}+2)\ge8
\]
implies \(q(Up)\le s^2\mu(P)\le\mu(A)/4\). Compute one partner \(b_0\) of \(p\) by normal form. To obtain the shortest partner, use the following *specific* homogeneous rank-two problem over \(O\):
\[
   z\in O,\quad y-zb_0\in A,\qquad q(y)+\frac{\mu(A)}{3}\,q(z).
\]
On this display \(q(z)\) is the canonical coefficient norm on \(O\). If any passing \(U\) exists, \((Up,1)\) costs at most \(7\mu(A)/12\). A nonzero word with zero tag costs at least \(\mu(A)\), and any tag of coefficient grade at least two costs at least \(2\mu(A)/3\). Hence every minimizer has a root-of-unity tag. Divide it out to get a closest \(y_0\in b_0+A\). Both \(y_0\) and \(Up\) have norm at most \(\sqrt{\mu(A)}/2\). If different, their difference is a nonzero element of \(A\), forcing equality throughout the triangle inequality and \(y_0=-Up\).

Thus the only candidates are \(\pm y_0/p\). Verify integrality, the graph congruence on a full basis, and (1). If the tag is not a root or the normalized partner misses the radius, there is no passing nonzero lift. The spectral comparison uses exact algebraic-number comparisons of polynomial bit cost, equivalently extreme eigenvalues of rational matrices and isolated real square roots. After a pass, at most two unary half-degree graph calls finish the comparison. All full-lattice constructions have polynomial bit cost. This is a reduction to homogeneous children: the rank-two tagged call can have the same ordinary dimension as the original unary parent. The theorem removes the search over multipliers for (1); it does not supply a general cheap solver for that child. The tag is the usual closest-vector embedding with a height determined here by the parent cost inequality. [Tagged embedding and competing sectors](../lee-local-density/AFFINE_CVP_EMBEDDING_AUDIT.md)

## Keeping the two integer residuals together

For a supplied full scalar lift \(U\), multiplication by \(1-\zeta U\) takes a parent word to its two exact residuals \((u-YUv,v-Uu)\). Transport the physical Gram through the inverse so that every word retains its original cost. Set \(D=AP^{-1}\) and \(t=1-YU^2\). Here \(tP\subseteq A\) by the square identity on the quotient, and \(t\ne0\) because \(Y\) is a nonsquare in \(F\). The residual ideal has projection \(A\) onto either coordinate. The old pure words realize all of \(A\) in each projection. Its new pure arm is exactly \(tP\), since a zero second residual forces \(v=Uu\), and this is an allowed partner for every \(u\in P\). Rotation gives the other pure arm.

Thus one polynomial-bit change of coordinates preserves both integer residuals and the full cost, and gives the new glue ideal \(D'=(t)D^{-1}\). Its norm is the number of possible common labels, \([A:tP]\). More explicitly, if \(r=u-YUv\) and \(s=v-Uu\), then \(s+Ur=tv\). Thus \(-U\) is a valid lift in the new chart. Applying it multiplies by \(1+\zeta U\) and gives back \(tC\) with the original glue ideal \(D\). The inverse map for the first step is multiplication by \((1+\zeta U)/t\), so evaluating the original energy in the new coordinates generally includes cross terms. Every sequence of such steps multiplies the original ideal by a field scalar. In each resulting chart the number of labels is also the index of the extended pure arm in the parent, since projecting onto one component modulo the pure arm has exactly that extension as kernel. The prior minimum-index formula over *all* scalar charts therefore applies. On a proportion \(1-e^{-\Omega(n)}\) of canonical unitary classes the label count remains at least \(n^{n/8}e^{-O(n)}\) in every chart. This restricts methods that need a small final label count. An implicit minimization over the labels would require a separate cost analysis. [Minimum index over all coordinate changes, equation (4)](RELATIVE_DENOMINATOR_DESCENT.md#optimizing-the-choice-of-chart)

## A family with exact source and child minima

For \(n\ge8\) take any full fractional ideal \(I\) in \(F_0=\mathbb Q(\zeta^4)\), with squared coefficient minimum \(m_0\). Set \(C=(2-\zeta) I\mathcal O_K\). Writing elements before multiplication in even and odd blocks gives \(P=IO\), \(A=(4-Y)P\), and \(Yv\equiv-2u\bmod A\). Thus all integral scalar lifts are exactly
\[
                  U=-2/Y+(4-Y)V,\qquad V\in O .                       \tag{2}
\]
The projection has minimum \(m_0\). For the pure arm, write \(x\in P\) in two orthogonal \(I\)-blocks. Then \(q((4-Y)x)=9q(x)+4q((1-Y)x)\). A single nonzero block costs at least \(17m_0\), with equality attained, and two cost at least \(18m_0\). Hence \(\mu(A)=17m_0\).

Similarly \(q((2-\zeta)x)=q(x)+2q((1-\zeta)x)\) on four orthogonal \(I\)-blocks. In a nonempty proper support there are at least two nonzero block differences around the cyclic boundary, including its scalar wrap. Full support gives at least one nonzero difference since \(1-\zeta\) is invertible in the field. The minimum is \(5m_0\) and all winners have precisely one nonzero preimage block, a shortest vector of \(I\). Thus a shortest parent word recovers an arbitrary base minimum by exact division. With \(g(L)=\operatorname{covol}(L)^{2/\dim L}\) the scale is \(g(C)=(2^n+1)^{2/n}g(I)\). In particular high normalized minima are preserved up to an absolute factor.

## The best weighted residual operator tends to seven

Take any finite probability distribution on the full lifts (2), possibly chosen after inspecting the complete parent Gram. For each \(U\) the combined residual is multiplication by \(W_U=1-\zeta U\): its even and odd coefficients are \(u-YUv\) and \(v-Uu\). Let \(\rho\) be the squared operator bound for the averaged residual energy in the coefficient metric, namely the largest eigenvalue of \(\mathbb E W_U^* W_U\). Any successful pure-and-graphs certificate from these two residuals requires \(\rho\,\mu(C)\le2\mu(A)\), since every available upper witness costs at least \(\mu(C)\). Here this means \(\rho\le34/5\).

One explicit distribution gives \(\rho\le7\) at every degree. Give \(U_0=-2/Y\) weight \(5/7\) and \(U_1=2/Y-1\) weight \(2/7\); their difference is \((4-Y)/Y\). At a root \(z\) for the parent mark, put \(c=\operatorname{Re}z\). The two squared multiplier magnitudes are \(5+4c\) and \(10-2c-8c^2\). Their average is \(7-(16/7)(c-1/2)^2\).

For the matching asymptotic lower bound assume \(\rho\le7\). The normalized trace is \(1+\mathbb E q(U)\), since the coefficient supports of \(1\) and \(\zeta U\) have opposite parity. Thus \(\mathbb E q(U)\le6\). The least singular value of \(4-Y\) is at least three, so (2) and the triangle inequality in mean square give
\[
              \big(\mathbb E q(V)\big)^{1/2}\le(\sqrt6+2)/3 .
\]
Use the complex test vector \(x_j=\xi^{-j}\), \(0\le j<n\), for \(\xi=\exp(i\pi/3)\). The coefficient shift \(J\) has negative wrap. Thus \((J^{-1}-\xi^{-1})x\) is supported on one coordinate of magnitude at most two and \((J^2-\xi^2)x\) on two such coordinates. Consequently
\[
 W_U(J)x=(1+2/\xi)x-(4-\xi^2)J V(J^2)x+e_U,\qquad
               \|e_U\|_2\le4+4\sqrt{q(V)} .
\]
Here \(V(J^2)\) on a single coordinate vector has norm \(\sqrt{q(V)}\). More precisely, \(e_U\) is supported on at most \(1+2|\operatorname{supp}V|\) coordinates. Each of the two wrap errors moves to at most one position for every occupied coefficient of \(V\). The remaining error is on a single coordinate.

Every coordinate of the main term is an Eisenstein integer divisible by \(1+2/\xi\). After dividing by that factor, the first summand is a unit and the second is divisible by \((4-\xi^2)/(1+2/\xi)=1+\xi\), of norm three. Hence each main coordinate has magnitude at least \(|1+2/\xi|=\sqrt7\). Discard the coordinates touched by the wrap errors. Since \(V\) is integral, its support has size at most \(q(V)\), and \((\sqrt6+2)^2/9<9/4\). Thus
\[
       \rho n\ \ge\ \mathbb E\|W_U(J)x\|^2
                 \ \ge\ 7(n-1-2\mathbb E|\operatorname{supp}V|)
                 \ >\ 7n-77/2 .
\]
The real symmetric operator has the same norm on its complexification. This proves that the infimum over all weighted banks tends to \(7\), including banks with arbitrarily many terms and arbitrary integer heights. For dyadic \(n\ge256\), \(7-77/(2n)>34/5\), so every such certificate fails even at the true parent minimum. The obstruction is specific to adding squared residuals in the original child norm and lower-bounding each nonzero residual by \(\mu(A)\). The four-block calculation uses the correlations of the differences and recovers the exact parent minimum from one base minimum.

As finite checks, exhaustive enumeration with \(I=\mathbb Z[i]\) at \(n=8\) returned 16 source minima of grade five and eight pure minima of grade 17. At \(n=4,8,16,32\), exact integer matrix multiplication verified the two-lift identity \(5W_0^*W_0+2W_1^*W_1=49I-4(J+J^*-I)^2\).

## A joint search using the supports of the word and its difference

Here is an input-only procedure that succeeds on the preceding family. It also applies at arbitrary fixed ring rank in the coefficient metric. Fix an integer \(a\ge2\) and a dyadic block count \(2\le d\mid n\), and compute \(H=(a-\zeta)^{-1}C\). Write the \(d\) orthogonal coefficient blocks over \(\mathbb Q(\zeta^d)\). Let \(P_0\) be the first projection of \(H\), and \(P_1\) the first projection of \((1-\zeta)H\). Rotation identifies the other projections isometrically. Normal forms give both projections and the two full lower-field modules
\[
   H_0=H\cap\mathbb Q(\zeta^d)^r,\qquad
   H_1=((1-\zeta)H)\cap\mathbb Q(\zeta^d)^r .
\]
For \(H_0\) compute the minimum for \(q((a-\zeta)z)\); for \(H_1\) use \(q((a-\zeta)(1-\zeta)^{-1}z)\). These are positive rational lower-field invariant Grams. Let \(B\) be the smaller of these actual costs, retaining the witness. This covers any word for which \(x\in H\) or \((1-\zeta)x\) is supported on a single block, including rotations. Separately compute \(\mu(P_0),\mu(P_1)\) in the coefficient norm. Every other nonzero \(x\in H\) satisfies
\[
    q((a-\zeta)x)=(a-1)^2 q(x)+a q((1-\zeta)x)
       \ \ge\ 2\big[(a-1)^2\mu(P_0)+a\mu(P_1)\big].
\]
If \(B\) is at most this bound, the witness is shortest in \(C\). The test takes four homogeneous calls of ring rank \(r\) and degree \(n/d\) and polynomially many bit operations besides the calls. It uses the two supports of the same word; the competing cases are genuine sublattices in the original metric. It certifies an optimum or declines on an arbitrary input. In particular even \(C=\mathcal O_K\) can decline at \(a=2,d=2\): the preimage of each shortest axis under \(2-\zeta\) and its first difference both have nonzero even and odd parts.

For **every** half-field ideal \(J\), apply this with \(d=2\) to \(C=(a-\zeta)J\mathcal O_K\). Then \(P_0=P_1=J\). The one-block word from a shortest \(j\in J\) costs \((a^2+1)\mu(J)\), which is at most \(2[(a-1)^2+a]\mu(J)\). The test always succeeds. More explicitly, a one-block difference comes after rotation from \(x=j+\zeta j\), with \((1-\zeta)x=(1-Y)j\). The answer is
\[
    \min\big\{(a^2+1)\mu(J),\
       \min_{0\ne j\in J}\big[2(a-1)^2q(j)+a\,q((1-Y)j)\big]\big\}.
\]
The second term can win strictly. For \(n\ge8,\ a=2,\ J=(1+Y)O\), the ideal is the even-coefficient-sum lattice of minimum two. At \(j=1+Y\), both \(j\) and \((1-Y)j=1-Y^2\) have cost two. The second minimum is eight, while the first is ten. For the counterfamily with \(a=2\) and \(J=IO\) descending one more level, the joint search also succeeds without knowing \(I\) in advance. The work after the degree reduction still includes the lower-degree homogeneous searches.

For \(a\ge3\), the trinomial metric with diagonal coefficient \(a^2+1\) and adjacent coefficient \(-a\) already satisfies the earlier pure-block criterion \(a^2+1\ge3a\). The two-child formula above also handles \(a=2\), where the second child is necessary. [Minimum reconstruction for a trinomial metric](../../UNKNOWN_HEIGHT_TRINOMIAL_TOWER.md#from-the-recovered-factors-to-all-minimizers)

## Testing every rational multiplier at the same cut

Take \(\beta=8+\zeta+\zeta^2\). In the coefficient ideal \(\beta\mathcal O_K\) of dyadic degree \(n\ge4\), each root multiple of \(\beta\) has squared norm 66. Multiplication by \(\beta\) has least singular value at least \(8-1-1=6\). Every integral multiplier of coefficient grade at least two therefore gives a word of cost at least 72. This determines the entire first shell.

For a candidate multiplier \(a\in\mathbb Q\), put \(h=\beta/(a-\zeta)\). Its even and odd numerators after multiplication by the common denominator \(a^2-Y\) are
\[
   8a+(a+1)Y,\qquad a+8+Y.
\]
For \((1-\zeta)h\) the corresponding numerators are \(8a-7Y-Y^2\) and \(8-7a-aY\). All four are nonzero at every rational \(a\). In degree four the first difference numerator becomes \(8a+1-7Y\); in higher degrees \(1,Y,Y^2\) are linearly independent. Rotation preserves the property that both parities occur. Single-block support at any dyadic block count \(d\ge2\) implies single parity. Thus no choice of either \(a\) or \(d\) in this support test returns a shortest word.

This persists for an arbitrary unary ideal \(I\) in the quarter field when \(n\ge8\). Take \(C=\beta I\mathcal O_K\). A preimage occupying at least two of the four coefficient blocks costs at least \(72\mu(I)\) after multiplication. For a single block the three terms of \(\beta\) land on distinct output blocks. Its cost is exactly \(66q(j)\), where \(j\in I\) is its coefficient. The whole first shell therefore consists of rotations of \(\beta j\) with \(j\) shortest in \(I\). Multiplying either pair of half numerators by a nonzero \(j\) preserves nonvanishing because \(j\in F\). The determinant scale is \(g(C)=|N_{K/\mathbb Q}\beta|^{2/n}g(I)\). The arithmetic mean of \(|\sigma\beta|^2\) over the embeddings is its coefficient grade 66, so the geometric mean is at most 66. Consequently \(\mu(C)/g(C)\ge\mu(I)/g(I)\).

There is a direct test from the written coefficient ideal for this example. Compute \(I'=\beta^{-1}C\cap\mathbb Q(\zeta^4)\) and check \(\beta^{-1}C=I'\mathcal O_K\) by integer normal form. On equality, one quarter-degree shortest-vector call recovers a parent winner. The all-multiplier failure thus identifies the missing words for this particular rule, including on inputs of large normalized minimum. Detecting a suitable change of coordinates on arbitrary input remains open.
