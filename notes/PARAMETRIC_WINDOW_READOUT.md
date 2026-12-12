# Preparing physical words with unknown window parameters

A tower window can identify a shortest word at a residue that the input does not specify. The theorem below searches the residue and the physical word together. It allows several residue or energy parameters, a large set of other admissible words, and a change of matrix rank at the winning parameters. Its hypothesis is a bounded-degree collection of equations obtained from the input and a witness in their span at one minimum. Establishing that hypothesis on every fixed-rank tower input remains open.

## Input and output

Use a canonical binary encoding of the original bounded lattice words. On an integral positive definite Gram input, an incumbent of energy \(B\) gives \(|v_i|^2\le B(G^{-1})_{ii}\). The coordinates, any verifier wires, and the original energy have polynomial bit length. Decode each candidate and check it against the original Gram matrix and module. This encoding also works when the module has no supplied free basis over the cyclotomic order. [Full-input encoding](FULL_INPUT_ROOT_READOUT.md)

Let \(x\in\{0,1\}^m\) be the physical key. Work over \(K=\mathbb Q\) or a prime field. Choose finite spaces of functions on the Boolean cube in written bases, with \(V\) and all \(X_iV\) contained in the output space. Boolean monomials reduced by \(X_i^2=X_i\) suffice. Let \(R(E)\) be a matrix whose columns specify functions in that output space. Its entries are polynomials in \(k\) controls. A covered physical pair \((e,x)\) satisfies two conditions.

1. Every column of \(R(e)\) vanishes at \(x\).
2. Some \(I\in V\) satisfies \(I(x)\ne0\) and \((X_i-x_i)I\in\operatorname{col}R(e)\) for every \(i\).

The algorithm receives \(R,V\) and the original verifier. It acquires the key without receiving \(I\), \(e\), or \(x\). The same columns may vanish on many other words at the same \(e\). For example, if a branch has an indicator in \(V\), multiplying bit laws for that branch by its indicator can give condition 2. The products must belong to the written span. A unique solution on a branch gives no degree bound for deriving these products.

The algorithm lists every covered key. Its bit cost is \((2+TH)^{O((k+1)^2)}\) times polynomial overhead for the written data and coefficient heights. Here \(T\) bounds the number of coefficient tests in one fixed-control execution, and \(H\ge1\) bounds their expanded degrees in the controls. For the matrix algorithm below, \(T\) is polynomial in the matrix dimensions, \(m\), and the degrees in its two formal readout variables. One can take \(H=\max(1,r_{\max}\deg_E R)\), with \(r_{\max}\) the smaller matrix dimension and \(V\) fixed. Computing the equations from the tower is a separate, charged operation.

If a covered word is a global minimum, minimizing the original energy on the verified list gives the exact minimum under that promise. Uniform preparation on the verified list gives each listed minimum probability at least the reciprocal of the list length. If coverage extends to the entire minimum shell, filter by its least energy, deduplicate, and sort to obtain rank and unrank for a uniform superposition of distinct shortest words. The list is constructed before choosing a winning branch. A claim of emptiness requires coverage for the whole queried set.

## How separate windows can supply the witness

At fixed controls let \(C_a\) be the sets of records admitted by individually priced windows, each containing \(x\). Work over \(\mathbb F_2\). Learn the space of degree-at-most-\(d+1\) equations vanishing on each \(C_a\) by retaining bases of attained evaluations. Pool these equations. The following sufficient condition permits a different window for each desired bit.

Let \(J\) index the bits to be read. For each \(i\in J\), suppose some window \(a_i\) controls the competitors with the wrong bit. More precisely, suppose a binary linear map \(\pi\) gives a set

\[
 S=\bigcup_{i\in J}\{\,\pi(y):y\in C_{a_i},\ y_i\ne x_i\,\}
\]

that omits \(\pi(x)\) and has fewer than \(2^d\) elements. Then a witness of degree at most \(d\) exists. Choose \(d\) random binary linear functionals on the projection space. Each member of \(S\) collides with \(\pi(x)\) on all readings with probability \(2^{-d}\). Some choice has no collision. Let \(I\) be the product of the affine indicators that all these readings agree with \(\pi(x)\). It equals one at \(x\). For every \(i\), the polynomial \((X_i-x_i)I\) vanishes identically on the individual window \(C_{a_i}\), so its equation belongs to the pooled span. The readout uses the full degree-\(d\) space. It needs none of \(a_i,\pi,I,S\) as advice.

Each window may have arbitrarily many records carrying the correct bit and arbitrarily many records over one conflicting projection. The same conclusion holds when the conflicting projections lie in a union of \(d\) affine hyperplanes each avoiding \(\pi(x)\), by multiplying their binary vanishing forms. The dictionary has at most \(\sum_{j=0}^{d+1}\binom mj\) Boolean monomials. With \(d=\operatorname{polylog} n\), polynomially many physical bits, a quasipolynomial-size menu, and affordable individual transfers, this gives a quasipolynomial source. This sufficient condition applies to fixed controls. If the binary window equations depend on unknown controls, their common written control degrees must still be charged. A large odd native modulus can remain in the original verifier. Using it inside a binary window requires a priced implementation.

## A matrix whose rank detects the word

Write \(h_Z(X)=\sum_{i=0}^{m-1}X_i Z^i\). Form the rectangular matrix

\[
 A(E;Z,Y)=\big[\,R(E)\mid (h_Z-Y)V\,\big].
\]

Fix the controls at \(e\). Compute the generic rank over \(K(e)(Z,Y)\). At a covered \(x\), rank falls upon setting \(Y=h_Z(x)\). For a generic kernel vector, denote its \(V\)-component by \(J\). Evaluation at \(x\) gives \((h_Z(x)-Y)J(x)=0\), hence \(J(x)=0\). After specialization the witness \(I\) is the \(V\)-component of a kernel vector, since \(\sum_i Z^i(X_i-x_i)I\) belongs to the span of the other columns. It has \(I(x)\ne0\). If rank persisted, an invertible minor at this \(Y\) would give a regular basis of the generic kernel specializing onto the entire new kernel. Every specialized \(V\)-component of this basis would vanish at \(x\). This proves strict rank loss.

Choose any nonzero minor \(D(Z,Y)\) of generic maximal rank. Rank zero has no covered point by the same argument. Every covered word satisfies \(D(Z,h_Z(x))=0\) identically. At a prefix \(v(Z)\) of length \(j\), substitute \(Y=v(Z)+Z^j U\), divide by the lowest power of \(Z\), and specialize at \(Z=0\). Try the roots 0 and 1 of this nonzero polynomial in \(U\). If a chosen bit has multiplicity \(a\), the next initial polynomial has degree at most \(a\). Indeed, after shifting by that root and substituting \(ZU\), its \(U^a\) term appears at order \(a\) and every term of \(U\)-degree greater than \(a\) has higher order. The number of bit tests per level is consequently \(O(1+\deg_Y D)\). Check the final polynomial identity and the physical verifier on each output. Small characteristic and repeated roots are allowed.
## Searching all specializations

Choose pivots and traverse the prefix tree in a deterministic order. At fixed \(e\), compute maximal rank by extending an invertible minor by one row and one column at a time. A nonzero Schur complement supplies an extension whenever the current rank is too small. Test the coefficients in \(Z,Y\) of each proposed *original matrix minor*. Multilinearity gives the stated degree bound in the controls. The prefix substitutions and initial-coefficient tests use only linear combinations of coefficients of that minor with constants in \(K\). Determinants and coefficient lists of the stated degrees can be computed by polynomial arithmetic. Each branch outcome depends only on whether a polynomial in \(e\) is zero. Physical verification uses the recovered binary word.

For a deterministic program of this kind, even when later tests depend on all previous answers, the number of realizable answer strings after \(j\) tests over the algebraic closure is at most

\[
 \sum_{a=0}^k {j\choose a} H^a.
\]

Pad early termination by constant tests. Track irreducible locally closed pieces of parameter space and sum the degrees of their closures in each codimension. A test vanishing identically on a piece has one outcome there. Otherwise the nonzero open part keeps the same degree, and the components of its zero part increase codimension and have total degree at most \(H\) times the parent degree. The recurrence in depth and codimension gives the binomial bound. Counting a branch more than once across components only increases the estimate. [Heintz’s affine Bézout bound](https://doi.org/10.1016/0304-3975(83)90002-6)

In the algorithm, explore answer strings by checking feasibility of their accumulated equalities and inequations. With one extra variable \(w\), impose \(w\prod_{f\ne0} f-1=0\) along with the equalities. The degrees are at most \(1+TH\). Infeasibility has a polynomial identity certificate of degree \((2+TH)^{O(k+1)}\) by the effective Nullstellensatz. Squaring equations of degree two if needed leaves the zero set intact and allows the standard all-characteristic bound with degrees different from two. Use linear algebra on the coefficients of a certificate at this degree. The number of monomials is \((2+TH)^{O((k+1)^2)}\). The number of feasible prefixes and their immediate children fits in the same bound. Over \(\mathbb Q\), coefficient lengths in the fixed linear solves are bounded by determinants. Over a prime field, field operations have polynomial bit cost in the modulus length. Extra algebraic-closure branches may propose physical keys, each checked on the original input. The procedure lists words without needing a rational point on each surviving control locus. [Kollár, *Sharp Effective Nullstellensatz*](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Kollar/kollarnullstellen.pdf)

In particular, if a chosen minor vanishes identically on a locus, the search executes the fixed-control pivot rule anew there. That locus can contain every winning control. In one parameter the nonzero polynomial tests encountered along the generic execution have finitely many roots. One may collect these exceptional controls and rerun the entire fixed-control calculation on each. The generic execution also contributes its own output keys.

## Initial state from short lists of projected readings

There is a second use when the local equations can only expose a few bits. Choose an affordable prime \(q\), encode the physical bits as elements of \(\mathbb F_q\), and sample a direction \(u\in\mathbb F_q^m\). Have the window calculation target only the encoded value of \(u\cdot x\bmod q\). A separate register for this reading can be included in a digit transfer or in the bounded-word verifier, with its cost charged. The field used for the matrix equations can differ from the tag field if the register is represented by bits. Compute the list \(L(u)\) of proposed readings, emptying it on a prescribed time or size cutoff. Include every candidate from successful parameter branches within the cutoff. Individual lists may contain false proposals, and different directions can use different windows.

Prepare a uniform state on \(u,s\), compute the sign \(F(u,s)=1-2[\,s\in L(u)\,]\), uncompute the list, and Fourier transform both registers. For a fixed original minimum \(x\), put \(\eta_x=\Pr_u[u\cdot x\in L(u)]\) and \(\rho=\mathbb E_u |L(u)|/q\). The probability of reading \((-ax,a)\) with \(a\ne0\), and hence decoding \(x\), is at least

\[
                    \frac{4(\eta_x-\rho)^2}{q-1}.
\]

Indeed \(H(c)=\mathbb E_u F(u,c+u\cdot x)\) has \(H(0)=1-2\eta_x\), mean \(1-2\rho\), and nonconstant Fourier coefficients \(\widehat F(-ax,a)\). Fourier inversion and Cauchy–Schwarz give the inequality. The final original verifier checks the word. The proof uses neither counts of attainable words nor an empty-grade assertion on a missing list entry. A bounded deterministic list computation can be run reversibly and uncomputed. Its cost is paid on arbitrary queried directions. [Fourier conventions and classical prefix search](REJECTED_TAG_PREPARATION.md)

For example, suppose the list cap is \(s_0\), and on a fraction \(\eta\) of directions the known window algorithm finishes within the cap and has an observable witness for the tag of the same minimum. Then \(\eta_x\ge\eta\) and \(\rho\le s_0/q\). If \(\eta>s_0/q\), the bound with gap \(\eta-s_0/q\) is positive. Quasipolynomial \(q\), list cost, and reciprocal gap give quasipolynomial acquisition. The useful directions, their individual control values, and the minimizing word can all be unknown. The remaining arithmetic question is whether the tower produces this prediction advantage, or a comparably priced cut, on every input. This projected-list state has a proof under the stated advantage assumption and has not been benchmarked on a full growing tower family.

**The contributing rotation can change with the direction.** Fix any one original minimizing orbit \(\mathcal O\), of \(N\le2n\) distinct encoded words. The nonzero Fourier lines for its words are disjoint. Hence its total preparation probability is at least

\[
 \frac{4}{q-1}\sum_{x\in\mathcal O}(\eta_x-\rho)^2
 \ \ge\ \frac{4}{N(q-1)}
 \left(\mathbb E_u\#\{x\in\mathcal O:u\cdot x\in L(u)\}-N\rho\right)^2.
\]

If a fraction \(\eta\) of directions expose the tag of *any* member of this orbit, and \(q\ge 2Ns_0/\eta\), the orbit receives probability at least \(\eta^2/[N(q-1)]\). A different residue, window, and representative may succeed at every direction. This bound applies to canonical encodings in an arbitrary original metric with the stated signed isometry. It pays only the polynomial orbit size. Gate synthesis and approximate Fourier transforms can be carried out to additive probability error smaller than half the intended bound.

## Transporting the mask and normalizing the list

For a direction \(u\), freeze the input-selected chart \(Y_u\), including its shifts, before changing the reading. For every signed rotation \(g\) price the possible tags \(u\cdot gy\) for \(y\in Y_u\) and take their union \(A(u)\). A superset suffices. Whenever the frozen chart meets a fixed minimizing orbit \(\mathcal O\), the union includes the tags of every member of \(\mathcal O\). There are at most \(2n\) transfers.

On a full \((G,J)\) input, choose a prime \(q\) above twice the largest integral-basis coordinate bound from the original Gram matrix. Its bit length is polynomial in the input length. Now \(u\cdot gy=(g^{\mathsf T}u)\cdot y\bmod q\), and a recovered affordable word decodes by centering. With a nonlinear encoding, charge the corresponding composed readings. Efficient preparation requires list access or rank/unrank. A supplier offering only one membership bit per symbol may cost \(q\) calls per list.

Let \(k_u=|A(u)|\le W<q\), with a cutoff returning an empty list on overflow. Assume a fraction \(\eta\) of directions retain the whole orbit's tags. Prepare a uniform \(u\), and write amplitudes on its symbol register

\[
 a_u(s)=\sqrt{\frac{q}{k_u(q-k_u)}}\big(\mathbf1_{s\in A(u)}-k_u/q\big).
\]

This state has norm one and zero mean at each nonempty list. A controlled rotation chooses the uniform list with amplitude \(\sqrt{1-k_u/q}\) or its uniform complement with amplitude \(-\sqrt{k_u/q}\). A sorted list gives prefix counts and reversible rank/unrank for both. Erase the choice bit by membership and uncompute the list. Empty lists use an orthogonal abort flag. The cost beyond the transfers is polynomial in the written list, coordinate dimension, \(\log q\), and accuracy bits. The complement requires no \(q\)-entry table.

Fourier transform \(u,s\) and decode \((-tx,t)\) for \(t\ne0\). On the non-abort component define \(r_x(c)=\mathbb E_u a_u(c+u\cdot x)\), with amplitude zero on abort. By Parseval and the zero mean, the unconditional probability on this line in the non-abort component is \(\sum_c|r_x(c)|^2\). Each \(x\in\mathcal O\) has

\[
 r_x(0)\ \ge\ \frac{\eta q-W}{\sqrt{qW(q-W)}}.
\]

The positive amplitude decreases with list length and the magnitude of the negative amplitude increases with it. Since \(\sum_c r_x(c)=0\), the line probability is at least \(q|r_x(0)|^2/(q-1)\). The \(N=|\mathcal O|\) lines are disjoint. Hence the unconditional ground probability is at least

\[
   N\,\frac{(\eta q-W)_+^2}{W(q-W)(q-1)}
      \ \ge\ \frac{N\eta^2}{4W}\quad\text{if }q\ge 2W/\eta.
\]

If each transported list has width at most \(s_0\) and the orbit has size \(2n\), then \(W\le Ns_0\), giving at least \(\eta^2/(4s_0)\). This bound is independent of the numerical modulus and the orbit size. Coverage and width must hold at the prime actually used. No inverse shell probability enters normalization.

## Paying for the whole tower

The bit positions used in \(h_Z\) can encode just the next *interface*. An interface is the data which, once fixed, lets the existing tower recurrence solve its children and combine their answers. Replace condition 2 by the same condition on these bits alone. Evaluation at the entire physical word gives the identical rank-drop proof, even when there are many completions with the same interface. Thus each node can acquire the possible next boundary values without first reading a whole word.

More precisely, take a tower decision or minimization recurrence of depth \(L\) in which each named interface creates at most \(b\) independent child queries. Assume its reconstruction uses polynomial work given an interface and the child answers. Suppose the window computation and readout are bounded by \(C\) on **every attempted node**, and emit at most \(M\) interface candidates per node. If one optimal decomposition has covered interfaces at every internal node on that decomposition and exact affordable leaves, minimizing over successful reconstructions returns a global optimum. Every reconstruction must be checked against the original constraints. Off the winning decomposition a node can return an empty list or stop at the prescribed cost cap. The computation visits at most \(\sum_{j=0}^{L}(bM)^j\) nodes, since each interface creates \(b\) subcalls. With additive independent children, an optimal pair is obtained from their separate minima. If there are further compatibility tests coupling the children, include the necessary labels in the interface or charge their joint solve. For \(L=O(\log n)\), bounded \(b\), and quasipolynomial \(C,M\) and leaf costs, the entire search is quasipolynomial. This version needs useful equations along one consistently minimizing decomposition. Per-level coverage of unrelated words is insufficient.

## Obtaining equations and using failed candidates

At a conductor split the controls may include the common left residue and its prescribed affine transform on the right. Each side can supply polynomial identities on its own attained records. With a feature dictionary closed under each digit transition, storing a linear basis of attained evaluation rows at each priced state gives such identities by taking the kernel. The two children may use different laws. Their union is sound on a common physical word. The cost includes the states, features, and coefficients used on both children. A comparison, lookup table, or rounded-residue operation that depends on a control needs its own cost bound before it can enter this search.

For coefficient-norm split-prime inputs, an independent construction lists physical words covered by a supplied residue test on a Gaussian norm polynomial. Such an input-computed list can be projected onto a tag directly. The agreement needed to acquire that list still enters the coverage condition. [Gaussian residue selector, public revision e9d53ab](https://github.com/sashakolpakov/hooiwagen/blob/e9d53ab17cbbae81bada3b8091596932c25298be/GAUSSIAN_RESIDUE_SELECTOR.md)

At a fixed control a failed candidate sometimes gives a strict cut. Suppose the physical verifier rules out the proposed binary key \(y\). Compute the subspace of \(I\in V\) for which \((X_i-y_i)I\) belongs to the current sound span for every \(i\). Each such \(I\) vanishes at every genuine word on that branch, because every genuine word differs from \(y\) in a bit. If \(I\) adds an independent equation, insert it and repeat. The number of strict insertions is at most the dimension of the written output space. If insertions are carried out with unknown controls, the resulting degrees in those controls must still be charged.

A stronger fixed-control cut has an input-computable test before any candidate is known. Write \(W\) for the sound equation space, \(H\) for the ambient space modulo \(W\), and \(M\subset H\) for the image of \(V\). Choose a linear section from \(M\) into \(V\). For each desired bit define \(A_i:M\to H\) by multiplying that representative by \(X_i\) and reducing modulo \(W\). Starting with \(M_0=M\), compute

\[
 M_{j+1}=\{v\in M_j:A_iv\in M_j\ \text{for all desired }i\}.
\]

This stabilizes after at most \(\dim M\) strict decreases. Call the result \(U\). On a genuine word \(x\), evaluation is a well-defined functional on \(H\), and evaluation on \(U\) obeys \(\ell_x A_i=x_i\ell_x\). List all binary bit strings having a nonzero common left eigenfunctional on \(U\), by intersecting the left eigenspaces successively. The two child spaces for a bit intersect trivially, so at most \(\dim U\) prefixes remain at any level. Every genuine word whose evaluation is nonzero on \(U\) has its reading listed. This uses ordinary linear algebra even if the matrices fail to commute on other vectors.

For a full physical reading, save every verified word from the list. Every remaining genuine word annihilates \(U\). Adjoin a lifted basis of \(U\) to \(W\), gaining exactly \(\dim U\) independent equations even if the list contained only false proposals. For a partial reading, this cut is valid after the listed interfaces have been completely handled by their original child queries. Across repeats in a fixed ambient space the sum of these rank gains is at most the ambient dimension. If the constant function lies in the final \(W\), the residual search is empty. A zero \(U\) is an explicit case in which this cut yields no progress. The open coverage question includes whether different affordable windows can always supply another nonzero \(U\) or expose a minimum directly before this happens.

Small degree in the physical bits alone gives insufficient control over that cost. Over \(\mathbb F_2(\tau)\) the feasible parameters \(E=\sum_{i=0}^{m-1}\tau^i x_i\) distinguish all \(2^m\) keys. At a feasible fixed control, repeatedly square the linear equation and use \(X_i^2=X_i\). Each squaring can be derived with physical degree two. The resulting \(m\) equations have a Vandermonde matrix on the distinct elements \(\tau^{2^j}\), so they determine every bit. Their coefficients use powers of \(E\) up to \(2^{m-1}\). Listing the physical output of this family takes \(2^m\) entries. This is why the cost theorem charges the expanded control degrees in the common presentation.

## Native checks

The Fourier construction was audited on the fixed grade seven of \(n=4,\ p=41,\ \omega=3\). Orient the coefficient of largest absolute value to be first and positive. Four rounded native windows have relaxed populations \(4,6,2,4\). Choose the smallest by those counts, and for direction \(u\in\mathbb F_{37}^4\) rotate its two words by the exponent given by the canonical \(u_0\bmod8\). The tag list is computed before any original minimum is identified. The rule exposes a member of the eight-word minimizing orbit at every direction. A given member is present in the rotated chart on only \(4/37\) or \(5/37\) of directions. The list density is \(2710/50653\), the orbit bound above is at least \(1/288\), and the exact unconditional Fourier probability of a minimum is \(33838520/2565726409\), about \(1.319\%\). This is the probability before discarding zero-frequency or invalid measurements. The run fixed the grade in advance and used exact classical arithmetic to audit the state. Directly checking the two relaxed words costs less on this fixture. [Rotating-window state and exact probability](../code/experiments/rotating_window_state.py)

On the same selected window, taking the union of the eight transported lists and preparing the centered list state gives a minimum with probability \(0.4126288855\) to ten decimal places. The analytic lower bound from the maximum list size is \(7/24\). The construction charges eight list transfers per direction, or 296 symbol tests if the implementation queries each of the 37 field values. The classical audit counts 52,060 projective directions and bounds the square-root amplitudes by rational intervals. Uniform sampling of the two explicitly available physical records already succeeds with probability \(1/2\) here. [Transported lists and certified probability intervals](../code/experiments/rotating_window_state.py)

The four-dimensional example uses \(p=41,\ \omega=3\), and left and right coefficient energies 2 and 5. The even positions supply \(E=x_0+9x_2\). The odd positions supply \(E=-3(x_1+9x_3)\) modulo 41. The two child lists have four and eight records. Separately interpolate bit readings within each parity class of the canonical representative of \(E\). The parity \(g\), the sign bits of \(x_0,x_1\), and the indicator \([|x_1|=2]\) determine the word on this arm. For \(c=0,1\), multiply each child bit law by \(w_c=[g=c]\) and use \(V=\operatorname{span}\{g,1-g\}\). The opposite branch retains eight formal bit assignments. The two independent catalogs determine the equations and decoder before matching.

The symbolic calculation finds four exceptional residues, \(8,10,31,33\). Every one supplies an original word of energy seven. The test deliberately inserts a redundant scaled column whose coefficient vanishes at the smallest label in each left parity class. Choosing a fresh minor on those fibers recovers the words at 8 and 31. The computation used 34 child coordinate-pair tests, 20 symbolic bit tests, 56 specialized bit tests and four physical verifications. A direct 32-pair join was cheaper here and independently agreed on all four words. This arm exercises parameter discovery and recovery at singular fibers. [Symbolic replay](../code/experiments/parametric_window_readout.py)

A separate end-to-end test uses one counter at a time for independently rounded native rows, pools their Boolean quadratic equations, then multiplies and eliminates through degree three. When every surviving basis monomial has degree at most two, coordinate multiplication gives joint binary eigenspace tests for the physical bits. Every true evaluation belongs to the eigenspaces labeled by its bits. The two eigenspaces for one bit intersect trivially inside the parent, which bounds the number of live prefixes by the written dimension. An incomplete multiplication table falls back to its explicitly counted affine space. Exact energies are queried from one upwards, with every possible positive leading maximum digit after signed rotation. The window modulus \(4n-1\) was selected after comparing moduli on the fixtures. [Full-grade replay](../code/experiments/native_polynomial_window_closure.py)

| Input \((n,p,\omega)\) | First occupied energy | One-window calls | Candidates from linear equations | Candidates tested after cubic elimination | Distinct shortest words |
| --- | ---: | ---: | ---: | ---: | ---: |
| \((4,41,3)\) | 7 | 32 | 4 | 4 | 8 |
| \((8,113,35)\) | 5 | 56 | 6,145 | 15 | 32 |
| \((8,337,191)\) | 6 | 72 | 24,582 | 34 | 16 |

Candidate counts sum across searched grades and leading-digit choices before completing signed rotations. Exhaustive original-word enumeration audits the outputs. All three runs obtained a complete cubic multiplication table. The measured improvements concern these inputs. The open step is to produce suitable input windows covering one minimizing decomposition, or a sequence of strict cuts with the same total cost when a window fails.
