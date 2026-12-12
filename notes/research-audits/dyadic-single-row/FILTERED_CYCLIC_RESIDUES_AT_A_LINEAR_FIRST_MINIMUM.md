# Filtered cyclic residues at a linear first minimum

There are pairs of pointed, integral unimodular cyclotomic ideals of dimension \(D\) whose first-shell reading counts are one and zero. All short dual lists arising from congruence normals in corresponding \(D/4\)-dimensional subspaces agree under transport through a squared radius \(\Omega(D)\). Applying one explicit polynomial in the given mark separates the two inputs by ordinary radius-one list decoding. On either member, two filters suffice to recover a shortest original word. The input includes a normal correlated with a first word. Constructing such a normal from the unpointed ideal remains a separate problem.

## Reading a cyclic residue line

Write \(q(x)=\langle x,x\rangle\). Given an integral unimodular lattice \(L\), a written \(u\in L\), and an integer \(m\ge1\), form \(L_m=\ker(\langle u,\cdot\rangle\bmod m)\). Duality gives \(L_m^\#=L+\mathbb Z u/m\), also for imprimitive normals. Indeed the displayed group pairs integrally with the kernel, and its index over \(L\) is the order of the character defining that kernel. For \(0<B\le m^2\) list all actual words
\[
              x\in L,\qquad q(x)\le B,\qquad
              x\bmod mL\in (\mathbb Z/m)u.                     \tag{1}
\]
For each \(0\le a<m\), query the closed unit ball on the original \(L\) centered at \(-a u/m\). For each returned \(y\), form \(x=my+a u\), check its norm, and remove duplicates in original coordinates. This lists (1), including every boundary tie on successful decoding. Equivalently it gives the requested part of the dual of the congruence kernel through squared radius \(B/m^2\). The short dual advice is computed once. Amplifying all calls together costs \(m\,\exp(O(\log^2 D))\operatorname{poly}(\beta,\log m,\log(1/\epsilon))\) in bounded-error expected quantum time, where \(\beta\) includes the written normal and cap. A single named residue uses one call. Polynomial numerical \(m\) is sufficient below. This is a direct application of the ordinary integral decoder. [Integral decoding and its preprocessing](SHORTEST_WORDS_FROM_A_MOD_FOUR_TANGENT_SHELL_COUNT.md) · [Theorem 26.1(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFour.lean#L159)

## A sharp comparison before filtering

Let \(F=\mathbb Q(X^4)\subset K=\mathbb Q(X)\), with \(X\) a primitive \(2D\)-th root, \(D\) a power of two and \(D\ge8\). Choose a canonical unitary ideal \(A\) of \(O_F\), of first positive squared grade \(E\), and choose a first word \(z\in A\) to construct the instances. In the canonical trace metric the extended ideal \(L=A O_K\) has four orthogonal packets \(X^i A\), \(0\le i<4\). This follows by the relative power basis and the zero relative trace of the off-diagonal powers. Its minimum is \(E\), and every word of grade \(E\) lies in one packet. Write \(J\) for multiplication by \(X\). The lower-field class theorem gives \(cD\le E\le D/4\) in arbitrarily large dimensions for an absolute \(c>0\). [Class minimum theorem](../../IDEAL_CLASS_MINIMUM.md)

For \(c=(1,0,-4,0)\) and \(c'=(-2,-3,2,0)\), use the two written normals \(v=c(J)z\), \(v'=c'(J)z\), where the tuple specifies power coefficients. Both are primitive, as \(z\) is primitive and each tuple has coprime entries. They both have norm squared \(17E\). They have identical Hermitian norm profiles since
\[
 c(X)=(1+2X)(1-2X),\qquad
 c'(X)=(1+2X)(X-2),\qquad s=\frac{X-2}{1-2X},\qquad s\bar s=1.
\]
Multiplication by \(s\) carries \(v\) to \(v'\) and is a unit at the dyadic place. At grade \(E\), reading \(4E\) against \(v\) occurs exactly once, at \(-X^2z\), by Cauchy on each packet. Against \(v'\) every first has absolute reading at most \(3E\).

Identify \(L_{\mathbb R}\) with four copies of \(A_{\mathbb R}\). Put \(W_c=\{(c_i y)_i:y\in A_{\mathbb R}\}\). Coprimality gives \(W_c\cap L=c A\) in packet coordinates. For every \(x=(x_i)\in L\), expansion of the squared projection gives
\[
      17\,\operatorname{dist}(x,W_c)^2
            =\sum_{i<j}q(c_i x_j-c_j x_i).                     \tag{2}
\]
An off-plane word has at least one nonzero minor. The smallest positive squared distance is exactly \(E/17\), attained at \(x=(0,0,z,0)\). For \(c'\) it is exactly \(2E/17\). If \(x_3\ne0\), the minors involving that coordinate alone contribute \(17q(x_3)\). If \(x_3=0\), the three remaining minors satisfy the alternating linear relation with coefficients \(c'_0,c'_1,c'_2\), all nonzero. One nonzero minor forces at least two. The choice \(x=(-z,-z,z,0)\) attains the bound.

Consequently, for **every real center** in \(W_c\) and every squared radius strictly below \(E/17\), multiplication by \(s\) identifies the complete original point lists in the two corresponding balls. Indeed both lists lie in the respective planes, where \(s(cy)=c'y\) identifies the actual lattices. At \(E/17\) an off-plane point occurs for the first model at center \(-4v/17\), while the second still has none. This is a sharp statement for unrestricted centers in the plane.

The same small-list comparison holds after taking any finite collection of cyclic dual probes from normals inside these planes. An orthogonal integral unimodular auxiliary lattice \(P\) may be used on both sides. For normals \((c y_j,p_j)\in L\perp P\) and positive moduli \(m_j\), the dual of the intersection of the kernels is
\[
            (L\perp P)+\sum_j\mathbb Z(c y_j,p_j)/m_j .
\]
This follows by dualizing the displayed over-lattice. In a ball of that radius centered in \(W_c\perp P_{\mathbb R}\), subtracting the displayed rational shifts does not change the distance of the original arm from \(W_c\). Its integral part must belong to \(c A\) by (2). The inverse argument applies on the other side, giving a bijection under \(s\perp 1\), including the lists for individual choices of shift coefficients. For the convention that doubles the pairing, the ordinary dual point set is scaled by \(1/2\), and the corresponding original-metric squared bound is \(E/68\). The comparison concerns these transported point lists. The marked source supplies additional operations on the normals.

## A filter that recovers original words

Choose \(m=4^\ell\ge\max(4,\sqrt E)\) minimally. For an input with \(E\) unknown one may instead use the public upper bound \(D\). Apply the operator
\[
       P_\ell(J)=\sum_{i=0}^{\ell-1}4^i J^{2i},\qquad
       P_\ell(J)(1-4J^2)=1-mJ^{2\ell}.                         \tag{3}
\]
It can be computed modulo \(mL\). On the first normal its output is \(z\bmod mL\). On its cyclic line, the only words of grade \(E\) are \(\pm z\). To see this, center the scalar \(a\) in \([-m/2,m/2]\). If \(x\equiv a z\bmod mL\) has grade \(E\), the word \((x-a z)/m\) has length at most \((1/m+1/2)\sqrt E<\sqrt E\), so it vanishes.

On the second normal that cyclic line contains no first. If a first \(x\) belonged to it, (3) would imply
\[
                 (1-2J)x\equiv a(J-2)z\pmod {mL}.              \tag{4}
\]
An even \(a\) makes \(x\in2L\), since \(1-2J\) is invertible modulo \(m\). For odd \(a\), write \(x=X^i y\) with \(y\) a lower first. Both \(y\) and \(z\) are primitive, hence both they and their doubles have nonzero residues modulo \(m\ge4\). The two nonzero packets on the left of (4) are \(i,i+1\bmod4\), including the unit \(X^4\) on wrapping. The right occupies packets \(0,1\). Thus \(i=0\). Their equations are \(y\equiv-2az\) and \(-2y\equiv az\), giving \(3az\equiv0\bmod mA\), impossible.

At known grade \(E\), just the positive residue \(P_\ell(J)v_{\rm in}\bmod mL\) distinguishes the two promised reading counts, with one unit-ball call. To find a shortest word on **either** pointed model, also test the single residue \(c'(J)^{-1}v_{\rm in}\bmod mL\). This inverse exists since \(c'(J)\equiv J\bmod2\) and can be computed by integer linear equations. One of the two filtered residues equals \(z\bmod mL\). Use the public upper bound \(D\) with \(m^2\ge D\), and return the shortest nonzero verified candidate from the two calls, each at failure budget \(\epsilon/2\) after preprocessing. The algorithm receives the Gram, mark and pointed normal. It needs neither a packet basis nor \(E\) nor the hidden \(z\). Exact field division also works on the two displayed unperturbed factorizations. The residue algorithm allows an arbitrary additive perturbation by \(mL\), with the same two calls.

There is also an exact reading algorithm on these perturbed instances. Choose the power \(m>8D\) before forming \(v_{\rm in}=v+m b\) or \(v'+m b\), with any \(b\in L\) of arbitrary written height. Recover \(E\) by the two calls. For an arbitrary integer target \(t\) whose centered residue modulo \(m\) has absolute value greater than \(2E\), the complete grade-\(E\) list with actual reading \(t\) is computable. Two firsts \(y,z\) of the lower lattice with \(y\ne\pm z\) satisfy \(\lvert\langle y,z\rangle\rvert\le E/2\), because \(q(y\pm z)\ge E\). Each packet coefficient has magnitude at most four, so every first outside the eight words \(\pm X^i z\), \(0\le i<4\), has unperturbed reading of magnitude at most \(2E\). All unperturbed readings have magnitude at most \(4E<m/2\), hence equal the centered residues of the perturbed ones. Retain all grade-\(E\) candidates from both lists, take their first four rotations and both signs, deduplicate, then test the actual integer reading against \(t\). One list contained \(z\). This recovers every requested word and its exact count, even when the perturbation changes that count. No search cost depends on the numerical size of \(t\) or \(b\). The comparison and the filter were developed with the trace and neighbor reviewers in the shortest-vector dialogue.
