# Coherent equation acquisition and finite original-word readout

Alexander Kolpakov — Advent 2026

Working Chapter 32, 10 December 2026. The preceding chapter supplies a bounded quantum algorithm for a canonical lattice filtration, with a deterministic certificate. We now explain how that algorithm can be used coherently to acquire equations, and how a complete finite root or section reader can remain coherent as well. The eventual outputs are exact words in the original lattice.

The construction combines compatible vanishing prefixes obtained from different metrics. It does not require a preselected successful metric or a prepared shortest word. Two mathematical hypotheses remain explicit: the total acquired equation span must pass a fully priced finite-reader gate, and sufficiently many metric labels must enlarge every unfinished span. Neither hypothesis is established here for every original input. A classical random-label wrapper around the same quantum filtration primitive is already quasipolynomial when the inverse progress mass is quasipolynomial. Coherence improves its query dependence by a square root; it does not by itself give a complexity-class separation or an unconditional exact-SVP algorithm.

## 1. Actual source data and a common protected set

It is useful to distinguish three finite encodings. A *metric label* is a short string from which an auxiliary positive form can be computed. An *equation encoding* is an exact basis of a field subspace in a written coefficient lattice. A *word encoding* is an exact coordinate vector in the original input basis. A quantum register may hold a superposition of any of these classical encodings. Nothing in the construction requires an unknown field element to be read from its amplitudes.

Copying an encoding by XOR is a reversible operation on computational-basis strings. On a superposition it creates entanglement with the computed data; it does not clone an unknown amplitude state. Coefficient and root registers can therefore remain entangled without measuring either. Their precision requirements come from exact number-field encodings, coefficient and root heights, and controlled gate approximation. No uncertainty principle between coefficients and roots is invoked.

Let \(K=Q(\zeta _{2n}), n\) dyadic, \(R=O_{K}\). Let \(M\) be a written full actual \(R\)-coefficient lattice of native rank \(P\ge 1\), with a faithful coefficient map into \(K^{P}\). The actual ideal denominators, value-module relations and source membership are retained. Put \(D=nP\). The intended original-word problem supplies a nonempty protected set \(T\) of tags containing the tag of at least one original minimum. For example, \(T\) may be all tags of original words through a proved incumbent cap \(B\) on one acquired source branch.

A succinct family has \(q\)-bit labels \(j\) in \(\{0,1\}^{q}\). From the original input and \(j\), a fixed algorithm computes a rational positive invariant metric \(H_{j}\) on \(M\), a positive rational cutoff \(b_{j}\), and the evaluation data needed for the complete-prefix vanishing theorem. All encodings have at most \(\beta _{F}\) bits and are acquired in time \(\tau _{F}\), uniformly in \(j\). Invalid or padding labels are assigned the zero prefix. The numerical number \(Q=2^{q}\) of labels need not be enumerated.

For each valid label, let \(Z_{j}\) be the entire canonical prefix whose squared quotient scales are strictly below \(b_{j}\), and let

\begin{align*}
 & W_{j}=K Z_{j} \subset  K^{P}. \tag{1}
\end{align*}

The required safety premise is

\begin{align*}
 & f(t)=0 \text{ for } \text{ every } j, \text{ every } f \in  W_{j}, \text{ and } \text{ every } t \in  T. \tag{2}
\end{align*}

This premise is supplied by actual coefficient integrality and the product evaluation contraction, not by looking at a winner after the call. For instance, on the affine module \(M_{J}\) of the cited four-tag reader, a source-computed evaluation bound \(\kappa _{j}\) permits any rational \(b_{j}\) below \(g(J)/(4 \kappa _{j} B^{2})\). Every resulting prefix then vanishes on the same branch cap, whether it is useful or zero. The metric bank may be formed before any original word is found.

The word *entire* in the definition of \(Z_{j}\) matters. A complete-prefix vanishing theorem controls evaluation on successive canonical semistable quotients. If evaluation were nonzero on the first such quotient, quotient contraction would give an image scale no greater than that quotient's scale, contradicting the lower bound supplied by the actual integral target ideal. After one vanishing term is removed, evaluation descends to the next quotient; its dual norm cannot increase under orthogonal quotient. This argument captures the whole prefix. A list of individually short coefficient vectors is not substituted for that theorem.

It is essential that (2) concerns the same protected set. Equations that separately retain possibly different minima cannot be unioned. On the first shell {1,-1} of \(Z\), the equations \(X-1\) and \(X+1\) each retain a minimum, while their common zero set is empty. The construction below never uses this incompatible interpretation.

Define the total \(K\)-span

\begin{align*}
 & W_{\mathrm{sum}}=\sum _{j} W_{j},       h=\dim _{K} W_{\mathrm{sum}}\le P. \tag{3}
\end{align*}

By (2), every equation of \(W_{\mathrm{sum}}\) still vanishes on every \(t\) in \(T\). Suppose an exact, fully priced reader accepts \(W_{\mathrm{sum}}\) and lists enough original candidates to include an original minimum. The four-tag reader accepts, for example, when star closure contains two independent Hermitian equations. The box theorem supplies finite tags at its measured codimension gate; applying it here additionally requires the separately proved and fully charged original-word reader in this hypothesis. The reader is also sound on any acquired subspace of \(W_{\mathrm{sum}}\) on which its own finite gate passes. Its cost is denoted \(T_{read}\). A successful reader returns the least original cost among its complete candidates, not an arbitrarily selected root.

These are promises about a composition, not about one successful branch chosen retrospectively. In particular the original membership and metric remain part of the reader. A zero of a tensor polynomial is not yet a lattice word; a field line is not yet a solution of the original optimization problem. The finite reader must perform those remaining operations within its stated budget.

## 2. A clean coherent canonical-prefix oracle

The completed canonical-filtration algorithm is a bounded quantum computation: on every written input it returns a correct filtration with a deterministic verifiable certificate, or recognized failure with probability at most one half. For fixed \(P\), let

\begin{align*}
 & T_{\Gamma}=2^{O_{P}(\log ^{2}(2n))} \operatorname{poly}(\beta _{F}) \tag{4}
\end{align*}

bound its time, workspace and output size. The constant exponent on the original height is fixed. The family-computation cost \(\tau _{F}\) is additional.

If \(P\) is allowed to grow, retain the primary dependence \(2^{O(P^{4} \log ^{2}(2n)+P^{8})} \operatorname{poly}(\beta _{F})\), rather than reading \(O_{P}\) as uniform in \(P\). All strict-quasipolynomial assertions below concern fixed \(P\), or a separately verified rank budget.

Canonical filtration as a submodule chain is unique. Turn an accepted chain into a unique encoding by canonical HNF in the fixed actual basis, exact determinant comparisons against \(b_{j}\), and reduced row-echelon form over \(K\) for (1). Thus the desired prefix string \(w(j)\) is a function of \(j\) even though its producer and its proof certificate are randomized. The zero prefix has one fixed encoding.

A certificate need not itself be canonical. Different successful executions may have different proof strings and different histories, provided they encode the same mathematical chain. We keep those auxiliary records in scratch registers and erase them only after extracting the unique prefix string. This is why mathematical uniqueness and canonical normal forms are both used.

Here is the coherent implementation, rather than an assumption of deterministic canonical computation.

1. Fix the worst-case circuit clock and pad inputs, outputs and work registers to the uniform family bounds. Purify intermediate measurements by retaining their outcome registers and use reversible classical control. In particular the finite certificate verifier is a reversible computation on its actual strings.
2. Run \(t\) fresh bounded attempts on each label. Select the first accepted result coherently, retaining all attempt records. If none succeeds, set a failure flag. For each fixed \(j\) this event has probability at most \(2^{-t}\); the history-conditioned contract is sufficient.
3. Compute the unique canonical prefix string from an accepted result. Copy that string by reversible XOR to a clean answer register, and reverse the whole computation, including the measurements' retained outcomes, candidate proofs and selection logic.

In the ideal all-success case this is precisely

\begin{align*}
 & \lvert j\rangle \lvert y\rangle \lvert 0\rangle  \to  \lvert j\rangle \lvert y\mathbin{\mathrm{XOR}}w(j)\rangle \lvert 0\rangle. \tag{5}
\end{align*}

With failure probability at most \(e\) on every fixed label, the implemented isometry on clean workspace differs from (5) by \(O(\sqrt{e})\) in operator norm. Decompose the produced state into the correct-output sector and its complement: copying agrees exactly on the former, and the two possible actions on the latter differ in norm by at most two. Reversing the producer cancels all label-dependent preparation phases. Since the label blocks are orthogonal, the maximum bound over \(j\) also holds on an arbitrary superposition entangled with an external register.

Here is the estimate in operator notation. Let \(U_{j}\) be the purified bounded producer, \(V\) the controlled XOR of its computed output, and \(X_{w(j)}\) the ideal XOR on the answer register. Let \(P_{\mathrm{good}}\) be the projector onto its verified successful records. On the range of \(P_{\mathrm{good}}\),

\begin{align*}
 & V = X_{w(j)} \otimes  \mathrm{identity\ on\ scratch}.
\end{align*}

The bad part of \(U_{j}\lvert 0\rangle\) has norm at most \(\sqrt{e}\). For any answer-register state \(\psi\), therefore,

\begin{align*}
 & \Vert (V-X_{w(j)}) U_{j}(\lvert 0\rangle  \otimes  \psi )\Vert \le 2 \sqrt{e}.
\end{align*}

Apply \(U_{j}^{-1}\) to obtain (5) with that error. This proof does not measure or postselect the successful record. On success the answer is independent of the record, so the record can be reversed. On failure its small amplitude is charged to the approximation error. The same estimate holds when \(\psi\) is entangled with another register.

Choose \(t=O(\log (1/\rho ))\) to obtain error at most \(\rho\). Finite-gate synthesis and reversible simulation have polynomial overhead in the bounded circuit size and \(\log (1/\rho )\). Accordingly a clean call costs

\begin{align*}
 & T_{\mathrm{coh}}(\rho )\le \operatorname{poly}(T_{\Gamma}+\tau _{F}+q+\beta _{F}+\log (1/\rho )), \tag{6}
\end{align*}

with an absolute polynomial exponent. At fixed \(P\) this remains strict quantum quasipolynomial when the family data have the corresponding original-bit bound. A fresh full preprocessing may be performed inside each coherent call; no table of \(Q\) cached preprocessing outputs is assumed. Variable-time successful branches are not used as unit-cost oracles.

This constructs coherent access with arbitrarily small error. It does not claim an exactly successful finite deterministic circuit for canonical filtration, nor does the verifier alone imply one.

Purifying a computation may increase its storage above the live-workspace bound of the original implementation: discarded measurement outcomes, random bits and classical updates must now be retained. A clocked computation of \(T\) steps has only polynomially many such bits and gates. Reversible simulation of memory access can be implemented with polynomial overhead by scanning a bounded memory register; no quantum random-access-memory primitive is assumed. Finite gate synthesis is performed to an error budget divided among the bounded number of gates. These costs are included in (6), so the fixed polynomial exponent on original height remains fixed.

## 3. The exact rank-gain experiment

Maintain a classical exact \(K\)-subspace \(S\) obtained as a span of verified \(W_{j}\), initially \(S=0\). Prepare the explicit uniform label state

\begin{align*}
 & \lvert u_Q\rangle= 2^{-q/2} \sum _{j} \lvert j\rangle. \tag{7}
\end{align*}

Using (5), compute the exact predicate

\begin{align*}
 & \mathrm{good}_S(j)=[W_j\text{ is not contained in }S]. \tag{8}
\end{align*}

Containment is ordinary field linear algebra on the canonical strings. Their length is polynomial in \(T_{\Gamma}+\beta _{F}\); a span of at most \(P\) such outputs also has a polynomial-length row-echelon encoding, by rational determinant bounds over the written field. This original-height cost is included below. Compute this bit, apply a phase flip, and uncompute. Together with reflection about (7), this implements amplitude amplification for the rank-gain event. Its exact ideal initial probability is

\begin{align*}
 & \epsilon (S)=Q^{-1} \#\{j:W_{j} \text{ is not contained in }S\}. \tag{9}
\end{align*}

When a proposed good label is measured, compute its prefix afresh by bounded certified filtration calls, check the certificate and the actual cutoff, and recompute (8) exactly. If the measured label does not enlarge \(S\), discard it and continue within the search budget. For a total budget of \(K_{prop}\) measured proposals, repeat each fresh computation at most \(\lceil \log _{2}(4K_{prop}/\delta )\rceil\) times; the probability that any such computation remains unanswered is at most \(\delta /4\). Only a verified enlarging \(W_{j}\) is adjoined to \(S\). A bad approximate-oracle event therefore cannot insert an uncertified equation. A verified success increases native rank by at least one; there are at most \(P\) such successes.

Initially and after each update, apply the exact finite-reader gate to \(S\), with star closure or other sound equation closure if that reader calls for it. These closures still preserve (2). If the gate passes, run the complete original-word reader. Otherwise continue the rank-gain search. A search-budget exhaustion or a fresh certified-prefix computation that remains unanswered after its repeated budget returns recognized failure, not a claim that no original minimum exists.

Take supplied rational bounds \(0<\delta <1/2\) and \(\epsilon _{0}\) in (0,1], and include their written bit lengths in \(\beta _{F}\). The first is the target failure probability; the second specifies the quantitative promise

\begin{align*}
 & \epsilon (S)\ge \epsilon _{0} \\
 & \text{ whenever } S \text{ is } a \mathrm{proper} \operatorname{span} \text{ of } \text{ previously } \text{ acquired } W_{j} \\
 & \text{ and } S \text{ is properly contained in }W_{\mathrm{sum}}. \tag{10}
\end{align*}

The lower bound is used to allocate a finite search budget. It is not produced merely by the determinant or integrality of \(M\).

For completeness, an unknown success probability does not require an unpriced amplitude-estimation step. Let \(L\) be the least power of two at least \(2/\sqrt{\epsilon _{0}}\), found by exact rational comparisons. An attempt uses probability one half a direct label sample, and otherwise a uniformly random number of Grover iterations from 0 through \(L-1\), using exactly \(\log _{2} L\) random bits. For \(p\) in \([\epsilon _{0},3/4]\), the average success probability is

\begin{align*}
 & 1/2-\sin (4L \theta )/(4L \sin (2\theta )), \\
 & \sin ^{2} \theta =p,
\end{align*}

which is at least \(1/4\) because \(\sin (2\theta )\ge \sqrt{p}\ge \sqrt{\epsilon _{0}}\). For \(p\ge 3/4\) the direct-sample half already succeeds with probability at least \(3/8\). Thus every unfinished rank-gain search has constant success probability per attempt. \(O(\log (P/\delta ))\) attempts make its failure probability at most \(\delta /P\). The zero-event case costs the same bounded budget.

Take \(K_{prop}=O(P \log (P/\delta ))\) as the total measured-proposal budget, with an enlarged absolute constant. Use coherent-oracle error \(\rho\) smaller than \(\delta\) divided by a fixed multiple of the total number of oracle calls. A telescoping operator-norm bound then limits the total statistical perturbation. One may allocate fresh workspace to each call; the ideal hybrid always has zero workspace at that call, which is precisely the domain of the error bound proved above. Only \(\log (1/\rho )=O(\log (P/(\delta  \epsilon _{0})))\) extra bits and repetitions are required. Fresh exact verification of every measured label supplies soundness independently of that perturbation.

Under (10) and the finite-reader promise on \(W_{\mathrm{sum}}\), the procedure succeeds with probability at least \(1-\delta\), after changing absolute constants to share the error budget. Its cost is bounded by

\begin{align*}
 & (P/\sqrt{\epsilon _{0}}) \operatorname{polylog}(P/(\delta  \epsilon _{0})) \\
 & [T_{\mathrm{coh}}(\rho )+\operatorname{poly}(D,\beta _{F},q,T_{\Gamma})] \\
 & +(P+1) T_{read}. \tag{11}
\end{align*}

Every successful output is a true original minimum under the common protected-set and complete-reader hypotheses. Indeed all inserted equations are certified to vanish on \(T\), and the reader includes a minimum before taking the least original cost. Coherent approximation errors can cause failure or wasted labels, but cannot invalidate that implication. No numerical scan over original grades occurs.

## 4. What average-projector phase information would have to prove

There is a concrete spectral sufficient condition for (10). Use the fixed normalized Fourier coefficient metric on \(K^{P}\), so that its power-basis real space has dimension \(D=nP\). Let \(\Pi _{j}\) be the ordinary orthogonal projector onto the real span of \(W_{j}\), and put

\begin{align*}
 & A=Q^{-1} \sum _{j} \Pi _{j}. \tag{12}
\end{align*}

The projectors are exact rational matrices computed from the field basis; they commute with the scalar mark. Positivity gives

\begin{align*}
 & \mathrm{range}(A)=(W_{\mathrm{sum}})_{R}, \\
 & \ker (A)=\bigcap_j \ker (\Pi _{j}). \tag{13}
\end{align*}

Take a supplied positive rational lower bound \(\lambda _{0}\), with its written bit length included in \(\beta _{F}\), and suppose

\begin{align*}
 & \lambda_{\min}^{+}(A)\ge \lambda _{0}>0. \tag{14}
\end{align*}

For a proper \(S \subset  W_{\mathrm{sum}}\), choose a unit real vector \(u\) in \((W_{\mathrm{sum}})_{R}\) perpendicular to \(S\). Then

\begin{align*}
 & \lambda _{0}\le \langle u,A u\rangle \\
 & =Q^{-1} \sum _{j} \Vert \Pi _{j} u\Vert ^{2} \\
 & \le Q^{-1} \#\{j:W_{j} \text{ is not contained in }S\} \\
 & =\epsilon (S). \tag{15}
\end{align*}

Thus the supplied rational choice \(\epsilon _{0}=\lambda _{0}\) is sufficient in (11). The inequality (14) is a promise, not an exact eigenvalue comparison assumed available to the algorithm. No factor \(n\) or \(P\) is lost in this exact containment version.

One can realize a genuine coefficient-overlap experiment as well. Starting from (7) and a maximally entangled \(D\)-dimensional pair, coherently project one coefficient register first by \(\Pi _{j}\) and then by \(I-\Pi _{S}\). The acceptance probability is

\begin{align*}
 & p_{S}=\operatorname{Tr}((I-\Pi _{S})A)/D \\
 & \ge \lambda _{0}(h-\dim _{K} S)/P. \tag{16}
\end{align*}

Measuring the label on acceptance again gives a new prefix. Projector reflections can be implemented to any prescribed accuracy from their rational matrices with polynomial-bit orthogonalization and rotations. This gives direct circuit access to the relevant overlap; no tomography or rational reconstruction of an amplitude-encoded eigenvector is required.

However, (8) is better for this task: it recognizes any nonzero new direction exactly, including an extremely small angle. The overlap experiment can be slower when two common prefixes are almost parallel. Average-projector eigenphase estimation therefore does not automatically improve the exact rank-gain search. Its useful quantity is the explicit bound (14), or the weaker directly sufficient progress mass (10), not merely the fact that A has small matrix rank.

A has a succinct circuit description through the prefix oracle, but computing that circuit does not give a lower bound on its smallest positive eigenvalue. The exact coefficient heights permit very small positive angles. Also, for a finite bank containing one exceptional new prefix, (9) can be as small as \(1/Q\). No uniform quasipolynomial lower bound follows from uniqueness or verifiability of individual canonical outputs. This is a limitation of the stated inference, not an impossibility theorem for a source-dependent arithmetic analysis of the family.

## 5. A complete finite reader can also be coherent

We now make the readout interface precise. Fix the original input, the coefficient dictionary and their encodings. On a canonical equation space \(S\), a *complete finite reader* performs the following bounded computation.

1. It tests its finite gate, such as a dimension or codimension condition. If the gate fails, it returns the distinguished symbol `unresolved` within the same stated budget.
2. If the gate passes, it computes the complete finite set of relevant field roots, projective points or source sections. The word *complete* refers to the reader's proved finite output contract, not to an arbitrary finite subset returned by a search.
3. It performs every required original-source intersection and solves the priced residual problem in its actual restricted metric. It verifies original lattice membership, nonzeroness and any requested original cap or equations.
4. It removes duplicate original coordinate vectors, sorts their exact encodings in a fixed order, and pads the resulting list to a declared maximum length. An empty list has a fixed encoding.

Let \(R(S)\) denote this canonical list and let \(J_{\mathrm{max}}\) and \(\ell _{\mathrm{max}}\) bound its length and the bit length of one word. Both bounds are part of the paid interface. The total bound \(T_{read}\) includes the size \(J_{\mathrm{max}} \ell _{\mathrm{max}}\), false gates, empty fibers, all root factors and all residual sections. When the reader is used on the common protected set of Section 1, its accepted list contains at least one original minimum. Its canonical least output is obtained by comparing the exact rational original energies and breaking ties lexicographically.

The reader's number-field degree, coefficient-height, root-height and section-height estimates remain part of \(T_{read}\). Exact arithmetic is not unit-cost arithmetic on arbitrarily long strings. For the cited finite readers, these estimates are already expressed in the numerical degree and the original written bit length. Reversible evaluation preserves those estimates, with the polynomial overhead described above.

This definition allows different reader architectures. A zero-dimensional algebra can supply all \(K\)-rational roots of its eliminants. A finite family of \(K\)-lines can instead supply, for each line, all shortest vectors of the actual source intersection through the cap. The latter does not enumerate all vectors on that line through an arbitrarily large radius. It enumerates a finite set sufficient for the original-minimum contract. In either case the underlying function \(R\) is fixed before it is made coherent.

**Lemma 1 (coherent complete readout).** Suppose the complete finite reader is deterministic, or is bounded correct-or-recognized-failure with failure probability at most one half and a unique complete output \(R(S)\). Then its canonical list, or its canonical least word, can be computed coherently to operator error \(\rho\) on clean work registers at cost polynomial in \(T_{read}\) and \(\log (1/\rho )\). The output-size cost is charged, but no additional reciprocal probability for selecting one root appears.

**Proof.** In the deterministic case, replace each classical bit operation by a reversible one and retain its intermediate data. Run the reader, sort and pad the output, XOR the canonical list into an answer register, then reverse the reader and its scratch. This implements

\begin{align*}
 & \lvert S\rangle \lvert y\rangle \lvert 0\rangle  \to  \lvert S\rangle \lvert y\mathbin{\mathrm{XOR}}R(S)\rangle \lvert 0\rangle. \tag{17}
\end{align*}

The minimum function is computed similarly, by exact comparisons on the complete list before copying its selected word. The loop over \(J_{\mathrm{max}}\) entries is a charged computation. It is not a measurement of a uniform superposition over roots, so it has no \(1/J_{\mathrm{max}}\) chance of hitting the desired root.

For a bounded recognized-failure reader, repeat it with fresh records, select the first completed correct output, normalize it to \(R(S)\), copy, and reverse. Section 2 gives the same \(2 \sqrt{e}\) error bound after the repetitions. When a reader itself contains several such substeps, give each one a share of the bounded failure budget. Exact deterministic operations between them have uniform clocks on the declared input range. The complete computation still has a unique successful output and polynomial overhead. This proves (17). □

There is a real completeness requirement here. A routine that randomly returns one valid root is not yet a canonical complete reader. Nor does a list whose entries individually verify prove that every required root is present. The lemma uses an actual complete-root algorithm, a verified factorization or finite-algebra calculation, or another already proved complete output contract. In the concrete readers below, field-root factoring, normal forms and the residual lattice algorithms supply this contract. Randomized discovery of a valid partial list alone would not justify the uncomputation argument.

The four-tag reader gives a useful example. The equation space and its star closure are exact field subspaces; their canonical bases can be obtained by normal forms. Two independent Hermitian equations reduce, by the proved real quadratic elimination, to at most two field ratios. Every ratio is then checked for compatibility with the prescribed automorphism and intersected with the original lattice. For \(\sigma (\zeta )=\zeta ^{5}\) these sections have ordinary dimension two, and their exact shortest words in the original metric are fully priced. All finite ratios and section ties can be listed and sorted. The code includes tangencies, empty quadratics, repeated roots and incompatible sections. Once the finite gate passes, there is no separate unpriced probability of selecting the ratio containing the protected first word.

The same principle can be applied after the finite box theorem: its complete coefficient space and codimension bound yield a finite quotient and a complete list of \(K\)-rational tag tuples at the charged degree and coefficient height. That theorem does not supply their original lattice preimages. For use here, a separately proved complete original-word or section reader must be supplied for every candidate tag, with all false and empty fibers included in \(T_{read}\). A positive-dimensional locus is not treated as a finite list. Its branch returns `unresolved` unless another priced completion is available.

## 6. Coefficient acquisition and root readout in one circuit

The preceding constructions compose as ordinary reversible functions. For example, one metric label can be processed as

\begin{align*}
 & \lvert j\rangle \lvert 0\rangle \lvert 0\rangle  \to  \lvert j\rangle \lvert w(j)\rangle \lvert 0\rangle  \\
 & \to  \lvert j\rangle \lvert w(j)\rangle \lvert R(W_{j})\rangle  . \tag{18}
\end{align*}

The reader may return `unresolved` on an individually insufficient prefix. Its complete bounded computation is still well defined on that branch. Copying the final canonical output and reversing all intermediate computations can erase both the coefficient and reader scratch. Thus coefficient acquisition and original-word readout do not have to be separated by a measurement.

Aggregation has the same property. For a label history \(a=(j_{1},\ldots ,j_{t}), t\le P\), compute each canonical prefix and the exact canonical span

\begin{align*}
 & S(a)=W_{j_{1}}+\ldots +W_{j_{t}}.
\end{align*}

Field elimination gives its encoding in polynomial time in the accumulated written size. Sound closure and the finite reader then act on this span. For an arbitrary supplied superposition of histories, the composed clean computation is

\begin{align*}
 & \sum _{a} \alpha _{a} \lvert a\rangle \lvert 0\rangle  \\
 & \to  \sum _{a} \alpha _{a} \lvert a\rangle \lvert R(S(a))\rangle , \tag{19}
\end{align*}

up to the allocated approximation error. All equations in \(S(a)\) retain the common protected set, since every constituent prefix does. Each history costs at most \(t\) prefix calls plus the charged exact span and finite-reader work. There is no independent product of probabilities for the different roots inside a completed branch.

Equation (19) does not change the amplitudes \(\alpha _{a}\) of the history labels by itself. It supplies coherent access to their exact finite answers. The concrete acquisition algorithm of Section 3 adds a separate operation that does change how labels are found: its rank-gain phase predicate and reflection amplify labels outside the currently acquired span. The progress probability \(\epsilon (S)\) is precisely the quantity used for that operation. A complete reader removes an extra root-choice probability inside a good branch; it does not prove that a useful branch has appreciable initial mass.

One may implement the complete algorithm with intermediate measurements. After each amplified label search, measure the label, obtain its prefix afresh with a certificate, and update a classical exact \(S\). Both the prefix query used during that search and any branch-local root or section processing may remain coherent. These choices have the same quasipolynomial work bound. Full coherence is available for the bounded functions; it is not a requirement that every part of the algorithm avoid measurement.

Approximation errors are handled at the interface where they arise. A bounded number of clean coherent calls, each within \(\rho\) in the proved operator norm, differs from the ideal composition by at most their number times \(\rho\) on the ideal clean inputs. Complete original-word verification is a reversible exact computation on each candidate. If an exact sound output is desired after measurement, rerun the bounded finite reader under its correct-output or certified-completeness contract on the already verified classical \(S\), just as Section 3 reruns the prefix producer on a measured label. Checking only the membership of a measured word would not certify that a corrupted list retained the minimum; the full reader contract, or its verified complete output, is what supplies that conclusion. Its retries fit the same logarithmic failure allocation.

**Theorem 2 (conditional coherent equation acquisition and readout).** Let the actual module, succinct metric family, common protected set and canonical finite reader satisfy Section 1, with the bounded deterministic or unique correct-output contract of Lemma 1. Suppose the progress bound (10) is supplied and \(R(W_{\mathrm{sum}})\) passes its finite gate and includes an original minimum. Then a bounded algorithm returns an exact original minimum with probability at least \(1-\delta\), within the cost (11), after replacing \(T_{read}\) by its bounded coherent implementation or its bounded correct-output or certified-completeness implementation, as appropriate. The coefficient acquisition and complete finite readout admit the coherent implementations (18)–(19), with a prescribed total approximation error. At most \(P\) verified rank increases and \(P+1\) reader gates are required. The total bound has a fixed polynomial exponent in original input height when the declared family, coefficient rank and reader budgets do and \(\epsilon _{0}^{-1/2}\) is also bounded by a permitted quasipolynomial in \(n\) times a polynomial in original input height.

**Proof.** The rank-gain argument of Section 3 obtains the total span after at most \(P\) successful updates, unless an earlier finite gate passes. Every update is certified on the same protected set. If the algorithm reaches \(W_{\mathrm{sum}}\), the reader hypothesis makes its gate pass; if it passes earlier, the same protected-set and complete-reader contract applies. In either case its complete list contains an original minimum and no verified nonzero word of smaller original cost can exist. Exact comparison therefore returns a minimum. The amplified search, unanswered-prefix budgets and coherent-approximation error have already been allocated in (11). Lemma 1 adds only polynomial circuit overhead and logarithmic error allocation for the finite reader, not a new favorable-branch probability. Recomputing the final canonical reader under its bounded correct-output or certified-completeness contract supplies exact soundness on the promised input. □

This theorem addresses simultaneous equation acquisition and root recovery constructively. It does not replace the two supplied structural hypotheses by a statement about all lattices. In particular a verifier for one prefix cannot prove that the sum of all possible prefixes has a finite original fiber, and a reversible finite reader cannot supply the progress bound for the metric-label search.

## 7. Classical comparison and the precise remaining supplier problem

Classically sample \(j\) uniformly, compute and verify its prefix, and add it if (8) holds. Under (10), at most \(O(P/\epsilon _{0})\) expected certified prefix calls acquire the full span. A bounded version uses \(O((P/\epsilon _{0}) \log (P/\delta ))\) calls and the same complete reader. Consequently, if \(\epsilon _{0}^{-1}\) is quasipolynomial, this classical random-label wrapper around the quantum filtration calls is also quasipolynomial. The coherent construction improves the dependence on this progress parameter from inverse mass to inverse square root in oracle queries. It does not establish a new all-input complexity regime by itself.

The successful union may be more useful than any individual prefix: different metrics can supply different equations valid on the same cap, and their union may pass a finite-reader gate even if no individual prefix does. This is the concrete positive composition. It does not require that the measured metric label already have a finite original section.

For an unrestricted original input the unresolved task is now exact and specific: construct a succinct input-derived family of safe metrics on one actual whole-source coefficient lattice for which \((i) W_{\mathrm{sum}}\) passes a fully priced original-word reader and \((ii)\) every unfinished acquired span has progress mass at least \(2^{-O(\log ^{2} n)}\), or has a correspondingly usable bound (14). Neither the coherent compiler nor phase estimation proves these two conditions. They also do not identify compatible protected sets across different affine branches.

For \(n\ge 8\), on the unconditioned root-closed \(\sigma 5\) four-tag cap, the earlier scalar-rotation calculation already places every safe prefix in the same diagonal \(K\)-line. Its total span cannot pass the two-independent-circle gate. Coherent mixing does not change that algebraic fact. An affine branch with proved first coverage, a different bank, or an additional sound closure must be supplied before applying the finite reader there.

This note does not appeal to broad Gaussian first-shell mass or a tiny Gaussian normalizer. Its starting state is the explicitly normalized uniform metric-label register, and its only success quantities are the measured exact rank-gain probability (9) and the average-prefix spectrum (14).

## 8. Sources and status

The bounded certified filtration and its original-height clock are developed in [Exact canonical filtrations by elementary modifications](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), with the preceding actual Approx and field-tower chapters. The [primary source](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336: Definition 9.5 and Lemma 9.6 give the history-conditioned sampler; Theorem A gives uniqueness and verification; Definition 9.8 and Corollary 9.9 give the bounded recognized-failure circuit. The retained-outcome, canonical-copy and uncomputation argument above is additional to that source.

The complete-prefix vanishing mechanism and a finite box reader are proved in [Complete canonical prefixes and finite polynomial readout](https://github.com/sashakolpakov/hooiwagen/blob/23779b6b3788f06086f0c3310414fcfb2aed0d8f/research-audits/global-unconditional-audit-2026-12-06/COMPLETE_CANONICAL_PREFIXES_AND_FINITE_POLYNOMIAL_READOUT.md). The [actual four-tag and finite Hermitian-circle reader](https://github.com/sashakolpakov/hooiwagen/blob/ca5a5e02159633985e905000701d05793b19002e/research-audits/global-unconditional-audit-2026-12-06/ACTUAL_FOUR_TAG_SECTIONS_AND_FINITE_HERMITIAN_CIRCLE_READOUT.md) is pinned at commit ca5a5e02159633985e905000701d05793b19002e. The prefix-and-box source supplies the common-protected-set vanishing theorem and complete finite tag tuples; its Sections 7–8 expressly leave their original-word reader separately supplied. The four-tag source additionally provides its original Gaussian section completion. The abstract complete-original-output hypothesis in Section 1 is retained whenever only the box result is used.

This is a conditional acquisition-and-readout processor with a fully specified initial state and progress parameter. Exact coefficient acquisition and complete finite root/section readout can both be coherent within their charged bounds. No all-input lower bound for the progress parameter, no universally passing metric family, and no new unconditional minimum-selection theorem is claimed.
