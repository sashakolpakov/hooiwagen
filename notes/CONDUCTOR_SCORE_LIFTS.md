# Changing the integer lifts without searching their full carry range

Fix a native row \(h_i=\operatorname{center}_p(\omega^i)\), positive energy cap \(B\), and a written integer matrix \(A\) with \(k\) rows. For a word \(x\), let \(u=Ax\) be the vector of secondary scores. For every \(t\in\mathbb Z^k\) the row
\[
                         h'=h+p A^{\mathsf T}t
\]
defines the original modular equation. A large lift can change the equations observed by the two children. The size of \(t\) need not be a search cost. [Shared-score selector](JOINT_SCORE_PENCIL.md) · [Native comparison](../code/experiments/raised_native_carries.py)

**Paying for an unknown carry.** Every original solution of a fixed grade has centered score \(pc\), with \(|c|\le B/2\), and raised score \(p(c+t\cdot u)\). Enumerate the small centered carries and the attainable secondary scores, or use the bounds \(|u_j|\le \sqrt{B}\,\|A_{j,:}\|_2\). Thus at most \((B+1)\prod_j(1+2\lfloor\sqrt B\,\|A_{j,:}\|_2\rfloor)\) raw target trials suffice. The target bit lengths depend on the written bit length of \(t\). For counts, deduplicate equal raw targets before adding the answers. Alternatively, retain the exact secondary scores as grades, which makes distinct grade assignments disjoint.

**One centered calculation for a whole family.** At every conductor node keep the joint grade \((e,u)\) where \(e\) is energy and \(u\) includes just that node's physical contribution to \(Ax\). Compile centered-score representatives and extrema separately on every attained grade. Combine child grades by exact addition. A centered root query tests \(pc\) and retains every permitted pair of child secondary grades.

On a fixed left grade \(u_L\), every raised left score is its centered value plus the same integer \(p\,t\cdot u_L\). On the right the corresponding constant is \(p\,t\cdot u_R\). Reflection about \(pc+p\,t\cdot(u_L+u_R)\) makes the left scores and the reflected right scores undergo the **same translation**. That translation preserves the full feature space by an invertible change of coordinates. It translates the raw variable and permutes classes within each sensor. Restoring a previously omitted baseline amounts to an invertible affine change on that sensor's indicators.

Consequently, after translation, each sliced marginal feature span is contained in the corresponding unsliced raised span. Every exact raw polynomial constraint for the raised join remains a constraint on this centered slice. A generically inconsistent pencil stays inconsistent after adding the slice constraints. In the consistent case the generic affine solution space can only shrink. Its projected dimension on a set of entire sensors can only decrease. To compare different class alphabets, reinsert the unused indicators fixed at zero and use all classes of each read sensor before comparing dimensions. The centered slice's possible-score interval also has no greater width than the translated unsliced interval. These facts preserve the sufficient rank and CRT-width bounds of the selector for this slice. They apply simultaneously to every \(t\), with no search over the coefficients. They do not assert that distinct pivot choices produce identical lists of spurious roots.

Let \(G\) bound the number of attained secondary grades per node and energy. Candidate generation uses at most \((B+1)G^2\) pairs per parent energy and fixed parent secondary grade. With at most \(K\) named keys per split and tree height \(H\), \([2(B+1)G^2(1+K)]^{O(H+1)}\) bounds the recursive calls per root target. Precompilation and each join also pay their ordinary feature costs. This gives a quasipolynomial total for a balanced tree under quasipolynomial bounds on \(G,B,K\) and the join costs. A sufficient bound on \(G\) is the displayed product for the relevant rows restricted to the subtree. The finite menus and \(A\) must themselves be available within budget.

## Native comparison at fixed degree

Use \(n=8,p=113,\omega=35\), degree one and periods 7 and 13 throughout. The single secondary score is \(x_1+x_2\), indexing sites from zero. The raised run uses \(t=2^{150}\). The centered run allows one CRT lift per assignment. The raised and the secondary-graded centered runs allow zero. All three allow zero free read bits.

| Treatment of the carry | Joins tried at energy 5 | Unresolved joins | Verified distinct shortest words |
|---|---:|---:|---:|
| Centered row | 16 | 6 | 16 |
| Raised row with the small correction sum | 92 | 15 | 24 |
| Centered row with separate child correction grades | 104 | 0 | 32 |

On the \((2,3)\) split with centered parent score \(-113\), the unsliced centered pencil has five free bits. All five possible total corrections of the raised row can instead be priced with zero free bits. Only the correction \(-1\) survives, at left key \(17-113\cdot 2^{150}\). Keeping the two child corrections in the centered calculation names just the centered key 17 across eight queries. It recovers \((-1,0,-1,-1,0,-1,0,1)\). Across the full search this last treatment certifies energies 1 through 4 empty and finds all 32 words at energy 5. The replay checks named child scores with exact two-coordinate joins and independently verifies the full eight-coordinate count. The larger number of joins buys coverage on this input. Choosing a secondary score matrix of affordable size with this property on every input remains open.
