# Preparing a slope from a trace histogram with competing slopes

Let \(A=O_F/\mathfrak q^e\) for a prime over three in the dyadic field \(F=\mathbb Q(\eta)\), with \(N=2m\) the order of \(\eta\), \(m\ge4\). Each record in an input-priced window supplies a pair \(x=(u,v)\in A^2\). Let \(m_x\) be its nonnegative integer multiplicity, \(M=\sum m_x>0\), and \(V=\sum m_x^2\). Use a primitive additive trace character \(\psi\) with values among the \(3^e\)-th roots of unity. At a named pair \((a,b)\), compute the histogram of the base-ring trace of \(au+bv\). Its character value is
\[
                 F(a,b)=\sum_x m_x\psi(au+bv).
\]
The preparation needs this scalar observation on a coherent query, including the input window's actual constraints. Its registers do not contain the joint table of local pairs or a supplied winning slope. The cost of the histogram is separate from its number of bins. [Local pairing and the single-slope state](PROJECTIVE_DUAL_WINDOW.md)

Call a slope *good* if its named child retains an affordable original word. For the proof take any set \(G\) of distinct occupied pairs with unit \(v\) whose slopes \(u/v\) are good, and use the entire multiplicity at each chosen pair. Write
\[
 H(a,b)=\sum_{x\in G}m_x\psi(au+bv),\qquad V_g=\sum_{x\in G}m_x^2,\qquad \gamma=V_g/V>0 .
\]
There may be arbitrarily many other slopes, with any multiplicities or higher moments. Which pairs are good need not be known to the circuit.

## Source and target-only error estimate

Choose a scale \(A_0\) from the powers of two starting at one and ending at the first power at least \(M\). The histogram total gives \(M\) without identifying any good label. Prepare a uniform pair \((a,b)\). From its scalar price load flag amplitude \(F_0(a,b)/A_0\), where \(F_0=F1_{|F|\le A_0}\), and uncompute. Inverse Fourier transform the two query registers. On a primitive flagged measurement try the corresponding slope and verify the physical child. All probabilities below include the flag success. Radial clipping to magnitude \(A_0\) has the same error bounds. In approximate arithmetic radial clipping is continuous, so a certified additive error \(\epsilon A_0\) in each scalar gives at most \(\epsilon\) extra flagged-amplitude norm loss. The exact replay uses the hard threshold.

Use expectations over uniform queries. Parseval gives \(\|F\|_2^2=V\), \(\|H\|_2^2=V_g\), and \(\langle H,F\rangle=V_g\). If \(|\langle H,F-F_0\rangle|\le V_g/2\), the probability of a good slope is at least \(V_g/(4A_0^2)\). Indeed the inverse transform of \(H/\sqrt{V_g}\) is a unit vector supported on the selected good pairs, in the normalization of the prepared registers.

If \(G\) consists of \(K\) pairs, then \(\|H\|_\infty\le\sqrt{K V_g}\), so the loss is at most \(\sqrt{K V_g}\,V/A_0\). At some dyadic scale this gives probability at least \(\gamma^2/(64K)\). Choose the first scale at least \(2\sqrt{K}V/\sqrt{V_g}\), or the last scale if there is no such scale. In the latter case the truncation error is zero. Uniform scale selection spends the additional factor \(1+\lceil\log_2 M\rceil\).

For a sharper estimate, bound only the tail of \(H\). If \(L>0\) satisfies \(\mathbb E |H|^2 1_{|H|>L}\le\gamma V_g/16\), then
\[
 |\langle H,F-F_0\rangle|
 \le L V/A_0+\sqrt{V\,\mathbb E|H|^2 1_{|H|>L}}.
\]
Take the first dyadic scale at least \(4LV/V_g\), or the last scale as before. Because the selected scale is at most \(8LV/V_g\), its probability of a good output is at least \(V_g^3/(256 L^2 V^2)\). This controls noise from unrelated records using only their contribution to the total second moment.

## One scalar orbit has a dimension-independent tail

Assume the keys of \(G\) lie on a good slope \(u=\lambda v\) and their denominators belong to any subset of \(\langle\eta\rangle v_*\) for a unit \(v_*\). The multiplicities can differ. Write \(d=N/8\) and \(A^{(2)}\) for the degree-two unramified subring of \(A\) at the same precision. It contains \(\xi=\eta^d\), a primitive eighth root. The powers \(1,\eta,\ldots,\eta^{d-1}\) are an \(A^{(2)}\)-basis of \(A\). Modulo three, \(\eta\) has degree \(m/2\) over \(\mathbb F_3\), \(\xi\) generates \(\mathbb F_9\), and \(\eta^d=\xi\). These powers are therefore a basis in the residue field. The basis determinant is a unit at all precisions.

The input \(T=(a\lambda+b)v_*\) is uniform in \(A\). By perfectness of the unramified relative trace pairing the \(d\) coordinates \(T_j=\operatorname{Tr}_{A/A^{(2)}}(T\eta^j)\) are independent and uniform in \(A^{(2)}\). Equivalently this follows by duality of the additive direct sum and a primitive character. In its trace coordinates \(H=\sum_{j<d} U_j(T_j)\), where each \(U_j\) is the sum of at most eight characters, from the distinct frequencies \(\xi^i\) in that block. Each nontrivial character has mean zero, including at higher precision. If \(B_j\) is the sum of the absolute weights in block \(j\), then \(|U_j|\le B_j\) and \(\sum B_j^2\le8V_g\). Applying Hoeffding separately to real and imaginary parts gives
\[
               \Pr(|H|>x)\le4\exp(-x^2/(32V_g)).
\]
Integration gives \(\mathbb E|H|^2 1_{|H|>L}\le4(L^2+32V_g)e^{-L^2/(32V_g)}\). The preceding tail criterion holds with \(L^2=64V_g\log(4096/\gamma)\), using \((z+1)e^{-z}\le2e^{-z/2}\). At the appropriate scale the good-child probability is at least
\[
            \frac{\gamma^2}{16384\log(4096/\gamma)} .
\]
There is no dependence on the degree, the precision or the number of nuisance slopes in this bound. It applies when the good part is drawn from a single scalar orbit in a much larger window. The proof uses neither an extra denominator phase nor knowledge of \(v_*\).

If the full source is contained in this one scalar orbit, its scalar histogram gives an even simpler preparation without a flag or scale. Load the unit phase of \(F\), taking any phase at zero. The independent centered complex blocks have second moments \(V_j\) and fourth moments at most \(8V_j^2\). Expanding the fourth moment of their sum, only one-block terms and two-pair terms survive, the latter bounded by \(6\sum_{i<j}V_iV_j\). Thus \(\mathbb E|F|^4\le8V^2\). The overlap with the normalized target coefficient vector is \(\mathbb E|F|/\sqrt V\ge1/\sqrt8\), so an actual unit pair on the correct slope is measured with probability at least \(1/8\) at all precisions. With nuisance records this sign-only variant still gives probability at least \((1/\sqrt8-2\sqrt{(1-\gamma)/\gamma})_+^2\), since the phase of \(F\) has real inner product with \(H\) at least \(|H|-2|F-H|\) pointwise. The scaled-flag construction covers smaller fractions.

## Many good slopes in an unknown common coordinate system

More generally, assume an additive direct product on the frequency group and its dual in which every chosen good pair has at most \(h\) nonzero blocks, with a fixed alphabet of at most eight nonzero frequencies per block. At precision one this includes any basis over \(\mathbb F_9\). At higher precision the allowed values in a block can, for example, be the eight Teichmüller multiples of a given unit. There is no restriction on the unchosen pairs. The preparation does not use this basis or its alphabets.

For \(p_0\ge2\) and any zero-mean local polynomial \(g\) in the eight character frequencies, \(\|g\|_\infty\le\sqrt8\|g\|_2\) by orthogonality. For a constant \(c\), the function \(\phi(t)=\|c+t g\|_{p_0}^2\) has \(\phi'(0)=0\) and \(\phi''(t)\le2(p_0-1)\|g\|_{p_0}^2\). To see the latter, differentiate \((\mathbb E|c+t g|^{p_0})^{2/p_0}\), discard the nonpositive squared-first-derivative term, and apply Hölder to \(\mathbb E |c+t g|^{p_0-2}|g|^2\). The zero-norm case follows by continuity or direct evaluation when \(c=0\). Hence \(c+g\mapsto c+\rho g\) contracts \(L^2\) to \(L^{p_0}\) for \(\rho=[8(p_0-1)]^{-1/2}\). The product operators contract in the same norms by successive applications of Minkowski's mixed-norm inequality. Undoing their scaling on frequencies of block degree at most \(h\) yields
\[
                 \|H\|_{2k}\le[8(2k-1)]^{h/2}\sqrt{V_g}.
\]
Put \(D_k=[8(2k-1)]^h\) and choose \(k\ge2\) so that \(2^{-2k+2}D_k\le\gamma/16\). Such a \(k\) is \(O((h+1+\log(1/\gamma))^2)\). With \(L=2\sqrt{D_k V_g}\) the target-only tail criterion holds, giving probability at least \(\gamma^2/(1024D_k)\) at one scale. Thus a polylogarithmic sparsity bound and an inverse-quasipolynomial fraction suffice even with arbitrarily many good slopes. Their common sparsity in some basis is a sufficient covering condition.

## Certifying the fraction and the price

Only a physical coverage argument can lower-bound the good fraction. Here are explicit inputs to such a certificate.

- The zero-frequency histogram gives \(M\) exactly. One can always use \(V\le M^2\). If each local pair has multiplicity at most \(U\), then \(V\le U M\). An exact transfer on two independent copies with equality of the projected pair counts \(V\) directly, with the cost of that added equality charged.
- At a full local reduction of an auxiliary lattice \(L_0\), suppose all window words belong to \(L_0\), have norm at most \(\sqrt B\), and have unique records. If \(3^e\mu(L_0)>4B\), the pair map in a full rank-two chart is injective on the window. Its kernel is a similarity of \(L_0\) of squared scale \(3^e\), so two such words in one class would contradict their distance bound. Then \(V=M\). This argument applies to a native necessary rounded-row window inside the physical integer cube using \(\mu(\mathbb Z^n)=1\). It requires a full local pair and the appropriate injective ambient module coordinates.
- If the window contains every rotation of one true word and its chosen denominator is a unit, those \(N\) rotations have distinct local denominators. Thus \(V_g\ge N\) before any good slope is known. If every one of these keys is guaranteed at least \(w\) records, then \(V_g\ge Nw^2\). A measured or certified upper bound on \(V\) now gives a public lower bound on \(\gamma\). Standard pivot trials account for an unknown unit denominator. The bound concerns an occupied threshold. An empty threshold is never certified solely from unsuccessful probabilistic trials.

If the source local-pair table is itself affordable, its weights give a stronger certificate without labeling the good slopes. For every *completely occupied* scalar orbit of a unit pair compute its sum of squared multiplicities, and take the minimum. The coverage promise puts at least one true orbit among these. This prices the certificate from the source table or another verified bound on the same minimum. Materializing the local table is a separate cost, and the general previous bounds do not require it. Given a certified \(V\le V^+\) and \(V_g\ge W^->0\), a single public dyadic scale suffices in the orbit theorem: round \(32V^+\sqrt{\log(4096V^+/W^-)}/\sqrt{W^-}\) upwards or take the final scale if smaller. The resulting lower bound uses \(W^-/V^+\) in place of \(\gamma\) with no width lottery.

All primitive measurements are verified through their named original child. The procedure may output a failed flag or an unaffordable slope. The cost of evaluating the local histogram with the *source-window* checks, the trial scales and grades, and the original child price all enter the workload. A high-precision histogram needs \(3^e\) bins or another way to evaluate its characteristic value to sufficient accuracy. None of the moment bounds supplies that gate for free. A sound rounded source covers the true orbit, but its measured population \(M\) can still be exponentially large.

## Native replay and a precision check

The input is \(n=8,p=881,\omega=767\). Take \(u=a,v=a+b\) for the even and odd half-block evaluations at a chosen prime over three. For each grade through eight, use the rounded row at scale two and modulus 63. It accepts whenever its centered reading has absolute value at most half the grade. Every native word passes, since rounding incurs at most \(\|x\|_1/2\) error and \(\|x\|_1\le q(x)\). The unmarked price carries the grade, the rounded residue and one trace trit for each named frequency. Compute and transform every source histogram before auditing the original prime. The exponentials lie in \(\mathbb Z[\zeta_3]\), so the hard-threshold test and all reported measurement probabilities use exact integer arithmetic. [Runnable state audit](../code/experiments/multiple_slope_histogram_state.py)


Across all grades, the unmarked trace transfer made 832,546 digit transitions and inspected 97,798 final entries. At grade seven the source contained 636 records with 80 distinct local pairs, all nine finite slopes, and \(V=5512\). Before asking the original lattice which slopes work, the replay inverted its 81 written characteristic values per grade to obtain the source-only multiplicity table. All nine finite scalar orbits were completely occupied at grade seven. The least of their squared masses divided by \(V\) was \(89/1378\), certifying this fraction for any covered good orbit. This explicit \(|A|^2\) inversion is charged only for the diagnostic bound on this small field.

Independently pricing every finite original slope and both half-blocks at all tested grades took 10,656 compatible-residue probes. The full native count, including a separate check of nonunit reductions, was zero at grades one through six. The 16 minima at seven all had a unit denominator in this chart. Slopes zero and one each retained eight physical words. Their source squared-mass fractions were respectively \(89/1378\) and \(19/106\). With a uniform dyadic scale the unmarked state gave total good-slope mass \(1731247/131383296\), about 1.318 percent. Taking the grade uniformly among one through eight gives a first-grade contribution of about 0.1647 percent. For comparison, a uniform finite slope in this nine-element field succeeds with probability \(2/9\) at the correct grade. The example measures the histogram source in the presence of genuine unwanted slopes. Direct finite enumeration is cheaper here.

The optional comparison adds one mark \(\psi(\beta v^2)\) on the denominator alone. At a field digit a random \(\beta\) kills every nonpaired fourth tuple within a single slope because equality of two sums and two sums of squares determines the pair in odd characteristic. This extra price explicitly carries nine possible denominator readings. It took 235,651 transitions and 4,914,351 final-entry visits to evaluate all marked probes. Its exact good mass averaged over the nine marks and the scales was \(55693765/3547348992\), about 1.570 percent. This comparison is separate from the unmarked guarantee.

The precision check used \(N=16\) and the 6,561-element unramified degree-four ring at precision two. It evaluated the two relative trace coordinates on every input, using a fixed unit multiplier. All \(81\times81\) ordered pairs occurred exactly once. At precisions one and two the complete order-16 orbit character had fourth moments 1,296 and 720, respectively. Each agrees with the two independently computed block fourth moments plus six times the product of their second moments. These tests verify independence of the actual coordinates and cancellation of the mixed terms. [Executable checks](../code/experiments/multiple_slope_histogram_state.py)
