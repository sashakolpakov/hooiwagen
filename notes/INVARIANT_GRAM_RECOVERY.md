# Recovering a nearby integral metric and solving a conductor residue graph

Let \(C\) have ring rank \(r\) over \(S=\mathbb Z[\eta]\), where \(\eta\) has order \(2m\) and \(m\) is a power of two. The input consists of the integer scalar matrix \(Y\) and a positive rational invariant Gram matrix \(H\), in any integer basis of dimension \(d=rm\). For positive forms, \(K(H,N)\) denotes the largest generalized eigenvalue divided by the smallest. This ratio allows any overall scale on \(H\).

**Metric recovery theorem.** Fix \(r\) and rational \(1\le K<1+2/\sqrt r\). In quantum time \(2^{O_{r,K}(\log^2(2m))}\operatorname{poly}(\beta)\), one can list all positive definite integral unimodular \(Y\)-invariant Gram matrices \(N\) on \(C\) with \(K(H,N)\le K\). Here \(\beta\) is input bit length. The basis for \(N\) and its scale relative to \(H\) can both be unknown. The list size is bounded by a constant depending only on \(r,K\). The assertion allows nonfree \(C\) and even unimodular forms.

## Decoding the Gram matrix

Use the invariant integral bilinear forms \(\mathcal E=\{B\in M_d(\mathbb Z):Y^{\mathsf T}BY=B\}\), with squared length
\[
      f_H(B)=m^{-1}\operatorname{Tr}_{\mathbb Q}(H^{-1}B^{\mathsf T}H^{-1}B).
\]
The scalar \(B\mapsto BY\) preserves this lattice and metric and has \(m\)-th power \(-I\). Passing to \(H^{-1}B\) identifies the rational space with the field-linear matrix algebra of dimension \(r^2\) over \(F=\mathbb Q(\eta)\). Use the full bilinear space for scalar closure and test symmetry on the output. Integer kernels give the lattice basis.

At any eligible \(N\), the pairing \(m^{-1}\operatorname{Tr}_{\mathbb Q}(N^{-1}B^{\mathsf T}N^{-1}D)\) is integral on \(\mathcal E\). Indeed \(N^{-1}B^{\mathsf T}\) and \(N^{-1}D\) are integral field-linear endomorphisms by unimodularity. Their product has field-matrix trace in \(S\), as seen in local free bases. The normalized field trace extracts the constant power-basis coefficient. Thus every nonzero sublattice has Gram determinant at least one in \(f_N\).

Suppose \(\alpha N\preceq H\preceq\beta_0 N\) with \(\beta_0/\alpha\le K\). Comparison on both slots gives \(\sqrt{f_H(B)}\ge\sqrt{f_N(B)}/\beta_0\). The minimum normalized covolume in the decoder lattice is therefore at least \(1/\beta_0\). For \(s_*=(1/\alpha+1/\beta_0)/2\), the eigenvalues of \(H^{-1/2}NH^{-1/2}\) give
\[
     \sqrt{f_H(s_*H-N)}\le
       \frac{\sqrt r}{2}\left(\frac1\alpha-\frac1{\beta_0}\right).
\]
The ratio of this distance to the proved decoder scale is at most \(\sqrt r(K-1)/2<1\).

Divide \(H\) by a rational lower approximation to \((\det H)^{1/d}\) within a factor \(129/128\), using \(\alpha,\beta_0\) for the new extreme eigenvalues. Since \(\det N=1\), the geometric mean of the generalized eigenvalues lies in \([1,129/128)\). Hence \(s_*\in[128/(129K),K]\). A multiplicative grid supplies some \(s\in[s_*,(1+\epsilon)s_*]\) for each point of that interval. The distance at this center divided by \(1/\beta_0\) is at most
\[
      \tfrac{\sqrt r}{2}\bigl(K-1+\epsilon(K+1)\bigr).
\]
Choose fixed rational \(\epsilon>0,\gamma>1\) so this is below \(1/\gamma\). At each center run the published list decoder on \(\mathcal E\) at \(sH\), which has rational coordinates in the space of invariant forms. One of the lists contains each claimed \(N\). Check symmetry, positive definiteness, integrality, determinant, invariance and the ratio bound. The last test is \(KH\otimes N-N\otimes H\succeq0\) by simultaneous congruence. The kernels, scale approximations and matrix operations have polynomial bit complexity. At fixed ring rank and \(\gamma\) each call has constant list size and the stated running time. Amplify the flagged failure probabilities across the calls. [Theorem B(a)](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L414)

The finite replay uses exact ellipsoid enumeration. A ring-rank-four test hides an even unimodular \(E_8\) Gram behind an integral shear, unequal weights of ratio \(7/5\), and a nonintegral overall scale. The list gives one candidate. Its 240 roots include every shortest vector for the perturbed metric. Direct search gives the same minimum. [Invariant-Gram replay](../code/experiments/invariant_gram_recovery.py)

## Finding compatible words

Consider an explicit lattice between \(2C\oplus2C\) and \(C\oplus C\), with energy \(q(x)+q(y)\), where \(q\) on \(C\) is \(Y\)-invariant. This includes the trace-pair problem for every conductor involution, with the known factor \(1/4\) on the resulting squared lengths. Original membership is tested on each pair. A single copy with no pairing constraint works by the same argument.

For a nonzero integral scalar \(D=\sum_{j=0}^{m-1}a_jY^j\), compute \(H=D^{-\mathsf T}GD^{-1}\), where \(G\) represents \(q\). The inverse exists over \(\mathbb Q\) by irreducibility. If \(D\) is unknown, try every coefficient word of squared norm at most \(s\) in \((2m+1)^{O(s)}\) trials by summing signed coefficient units. For each recovered \(N\), list integer pairs through a cap \(k\) in \(N(Dx)+N(Dy)\). Invert \(D\), test membership and minimize the original energy \(U\). A verified candidate is a shortest vector if
\[
              (k+1)G-U D^{\mathsf T}ND\succeq0 .
\]
Every omitted pair has integer reference energy at least \(k+1\). Strict positivity certifies completeness of a list of all minimizers as well. One can increase the cap if a trial does not certify the result.

If \(N\) is a square lattice, the published unit-vector algorithm supplies its integer orthonormal basis. In that basis \(Y\) is a signed permutation in cycles of length \(m\), with negative sign around each cycle. Indeed \(Y^m=-I\) forces every cycle length to divide \(m\) with odd quotient. For a unit \(e\), \(N(De)=\sum a_j^2\le s\). The admissible pure word \((2e,0)\) costs at most \(4\beta_0s\), whereas the original metric is at least \(\alpha N(D\,\cdot)\), using the sandwich before normalization. Thus \(k=\lceil4Ks\rceil\) suffices, independent of the residue map. A cubic ball through this cap takes \((4rm+1)^{O(k)}\) enumeration steps. [Norm-one acquisition from the input Gram](research_sources/formal-math/lattices/PaperDefs/P01/Cases.lean#L447)

The same method covers positive integral unimodular \(N\) whose indecomposable orthogonal summands have dimension at most \(b\). Recover them with the integral lattice decomposition algorithm. Each summand has determinant one because the determinants are positive integers with product one. Minkowski's cube bound gives a nonzero word \(e\) of squared length at most \(b\) in any summand. Since \(Y\) is isometric, \(N(De)\le\|\mathbf a\|_1^2N(e)\le s^2 b\). Thus \(k=\lceil4Ks^2b\rceil\) suffices. At most \(k\) nonzero summands occur in a pair of reference energy at most \(k\). In each summand, distinct lattice points have distance at least one, so packing bounds its ball count by \((1+2\sqrt{k})^b\). Exact LLL followed by enumeration lists that ball with \(2^{O(b^2)}(2+k)^{O(b)}\operatorname{poly}(\beta)\) work, by the integral lower bound on the first Gram–Schmidt length and the LLL inequalities. Trying the occupied summands and their entries gives quasipolynomial total cost for polylogarithmic \(s,b\) at fixed \(r,K\). Constant \(s,b\) retain \(2^{O_{r,K,s,b}(\log^2(2m))}\operatorname{poly}(\beta)\). [Orthogonal decomposition theorem](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean#L298)

## Dense perturbations of a delayed residue match

On \(C=S^2\), write \(\delta=1-\eta,\ u=(1+\eta)/(1-\eta)\in S^\times\). Consider
\[
       q_0(a,b)=\|\delta a\|^2+\|(1+\eta)b\|^2+
                  m^{-2}(\|a\|^2+\|b\|^2)
\]
and any invariant perturbation \((31/32)q_0\preceq q\preceq(33/32)q_0\). Both the input lattice basis and the graph of compatible residues may be scrambled. Use the single scalar \(D=1-Y\), available from the input. The hidden square Gram is \(N(a,b)=\|a\|^2+\|ub\|^2\). The inverses of \(1\pm\eta\) are half a sum of \(m\) signed roots, hence have operator norm at most \(m/2\). It follows that
\[
        \tfrac{31}{32}N(x)\ \le\ q(D^{-1}x)
                \ \le\ \tfrac{33}{32}\tfrac54\,N(x).
\]
The ratio \(165/124\) is inside the rank-two decoding range. Every residue graph can therefore be solved on this whole neighborhood with a constant cap, even with cross terms between all the original coordinates.

On the specific delayed graph of depth \(h\le m/2\), a constant interval and an alternating interval of length \(h\) supply a mixed word of original energy at most \((33/32)(4+2h/m^2)\). This is strictly less than \(5(31/32)\) for \(m\ge4\). Reference energy at most four therefore suffices. The algorithm discovers the words using integer reference vectors through four and the actual graph. The input omits the intervals and the change of basis. [Delayed family and its lift obstruction](CONDUCTOR_SQUARE_ROOT_LIFTS.md#how-late-the-first-compatible-pair-can-occur)

At \(m=8,h=4\), the replay mixes all 64 cross entries and changes the scalar basis. It finds minimum \(9769/2368\) and all 64 minimizers. Independent enumeration in rational dimension 32 agrees. The replay also checks a second route in the recovered coordinates. On an admissible single-track pair let \(B:C_1\to C_2\) be a semilinear isomorphism agreeing with the matching map on the permitted residues. Write \(K_0\) for their preimage on the first track. Suppose \(k^{-1}q_1\le q_2\circ B\le kq_1\), and set \(h_0=q_1+q_2\circ B\). The variables \(p=(a+B^{-1}b)/2,\ z=(a-B^{-1}b)/2\) are integral. If both are nonzero the price is at least \(4\mu_{h_0}(C_1)/(k+1)\) by the cross-term inequality. If one is zero the minimum is \(\mu_{h_0}(K_0)\), attained on the graph of \(B\) or \(-B\). Comparing the values certifies the exact single-track price when the latter is smaller or equal. The replay constructs the two kernels of depth three and checks separately that three occupied tracks or a pure word cannot improve the price. [Dense input and both exact searches](../code/experiments/conductor_partial_correspondence.py)

In a second degree-four graph the conjugating binary shear is a unit. Reference energy four contains no admissible nonzero pair. Incrementing the cap to six gives the squared minimum \(4351/704\) and 32 minimizers, again checked against the full parent. This search uses the recovered Gram and graph without a single-track correspondence.

## Limitation of global quadratic comparison

On the established rank-one split-prime family, exponentially many distinct lattice vectors have energy below \(1.99\mu\), where \(\mu\) is the squared minimum. For any injective integer measurement \(A:L\to\mathbb Z^d\) with \(q(v)\ge\lambda\|Av\|^2\), they map into the integer ball through \(1.99\mu/\lambda\). If \(d\) is polynomial in \(m\), the signed-unit sum bound forces \(\mu/\lambda=\Omega(m/\log m)\) on that family. With \(d=O(m)\) it forces \(\Omega(m)\). At energy \(k=o(m)\) every integer word is a sum of at most \(k\) signed coordinate units, giving at most \(\binom{2d+k}{k}=\exp(o(m))\) words. This rules out a uniformly polylogarithmic cap for such a global lower comparison. Searches that isolate one minimum require their own coverage proof. [Exponential count at the native minimum scale](RELEVANT_AGREEMENT_CLOSURE.md#exponentially-many-relevant-vectors-below-twice-the-native-minimum)
