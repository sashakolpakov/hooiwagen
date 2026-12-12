# Coherent displacement at a tower join

Two independently prepared children can contribute to the amplitude of a genuine joined word even when their original syndromes disagree. The circuit decodes the mismatch to an allowed displacement, corrects one child, and erases the displacement using a distribution computed from the corrected child. On the degree-16 native example below, this gives **778 times the original joint ground probability**. On every sufficiently large prime in the specified dense native interval, a subfield supplies a reversible displacement dictionary giving a relative gain of \(2^{\Omega(n/\log n)}\) in the standard coefficient metric. Neither statement supplies an inverse-quasipolynomial lower bound on absolute ground mass throughout that interval.

## A clean join

Let the physical coordinates be \((x,y)\) with a required equality \(s_L(x)+s_R(y)=0\) in a finite abelian group. The right syndrome is additive on the ambient coordinate lattice. The two priced child circuits produce positive real amplitudes \(\sqrt{P_L(x)}\), \(\sqrt{P_R(y_0)}\) with cleared work registers. Extend the probabilities by zero outside their source supports. Fix a finite dictionary \(\mathcal C\) of displacements on which \(c\mapsto s_R(c)\) is injective. The preparation needs an algorithm that inverts this map on its image and recognizes misses.

Compute \(d=s_L(x)+s_R(y_0)\). On a successful decode, compute \(c\), subtract it from \(y_0\) to obtain \(y\), and clear \(d\) using \(s_R(c)\). Keep misses behind a separate flag. The change \((x,y_0)\mapsto(x,y,c)\) is injective on the successful inputs. For a fixed output \((x,y)\) satisfying the join, its unnormalized correction register is

\[
\sqrt{P_L(x)}\sum_{c\in\mathcal C}\sqrt{P_R(y+c)}\,|c\rangle.
\]

Set \(W(y)=\sum_c P_R(y+c)\). If \(W(y)>0\), apply the inverse of the controlled unitary which prepares this register with amplitudes \(\sqrt{P_R(y+c)/W(y)}\) from zero. Any unitary extension suffices when \(W(y)=0\). The clean success branch is

\[
 \sum_{s_L(x)+s_R(y)=0}\sqrt{P_L(x)W(y)}\,|x,y\rangle\,|0\rangle .
\tag{1}
\]

For a corrected word that must satisfy further child membership, glue, or grade conditions, mark them on the actual output registers. A successful syndrome correction implies only the stated equality. If the map from two children to a physical word has multiple parses, retain the parse register and account for it, or separately price erasing it. Equation (1) gives a pure physical output directly for a coordinate decomposition with unique parse.

In particular, for any such computably marked set \(\mathcal A\), its probability **before conditioning on the correction flag** is \(\sum_{\mathcal A}P_L(x)W(y)\). Conditioning divides this by the total success-branch weight. Classical sampling followed by the identical correction has the same output statistics. The circuit also supplies a pure joined state for further coherent operations. Computing \(W\) or synthesizing the conditional unitary can be expensive on an arbitrary dictionary. The native constructions below give these operations explicitly.

## Tensor displacement bound

Take the right source \(P_R(y_0)=e^{-aQ(y_0)}/Z_R\) on a finite domain, with \(a>0\), positive definite \(Q\), and associated symmetric form \(\langle\ ,\ \rangle_Q\). Suppose independent symmetric lists \(\mathcal C_1,\ldots,\mathcal C_k\) have injective total syndrome on their tuples and take \(c=\sum_j c_j\). For every word under consideration require \(y\) and all \(y+\sum_j c_j\) to be in the right source domain. Under this padding,

\[
 \frac{W(y)}{P_R(y)}
 =\sum_{c_1,\ldots,c_k}
 e^{-a[Q(\sum_j c_j)+2\langle y,\sum_jc_j\rangle_Q]}
 \ \ge\ \prod_{j=1}^k\sum_{c_j\in\mathcal C_j}e^{-aQ(c_j)}.
\tag{2}
\]

Average the sum over independent sign flips of each \(c_j\). For each tuple the cross terms and the terms linear in \(y\) have mean zero in the exponent, including when \(c_j=0\). Jensen's inequality leaves \(\exp(-a\sum_j Q(c_j))\). This proves (2) even for interacting displacements. Boundary outputs have the exact mass (1) with the absent shifts deleted. For a box, enlarging its face in coordinate \(i\) by \(\sum_j\max_{c_j}|(c_j)_i|\) suffices to cover every shift from a prescribed interior box. The baseline in (2) uses the **same normalized, padded source**.

For diagonal \(Q\), disjoint coordinate slots, and rectangular source domains, \(P_R(y+c)\) factors over slots. A ternary displacement at slot \(i\) needs only the three weights for its possible old digits \(y_i-1,y_i,y_i+1\), clipped to the specified support. Their normalized square roots give one controlled ternary preparation. Reversing these operations erases the full correction on every success branch. With interactions, one may price the conditional unitary by computing all required conditional suffix partition sums and preparing by successive rotations. Its work and numerical precision must be included.

There is also a cheaper conditional-preparation hypothesis for a lower bound. Suppose the symmetric lists admit independent preparations with amplitudes \(e^{-a Q(c_j)/2}/\sqrt{S_j}\), \(S_j=\sum_{c_j}e^{-aQ(c_j)}\). Apply their fixed inverses and mark their all-zero outcome. On a padded word the squared amplitude still gains at least \(\prod_j S_j\). Indeed, relative to \(\sqrt{P_LP_R}\), the amplitude is the sum of
\[
 (\prod_j S_j)^{-1/2}
 \exp\!\left(-\tfrac a2[Q(\sum c_j)+2\langle y,\sum c_j\rangle_Q+\sum Q(c_j)]\right).
\]
The same sign average bounds this below by \(\sqrt{\prod_jS_j}\). This version can pay an extra heralding probability. It uses no target-dependent partition function.

## Composing a genuine sequence of constraints without intermediate heralds

Let \(L_0\supset L_1\supset\cdots\supset L_k\) be known nonempty affine lattice cosets, with direction lattices \(K_i=L_i-L_i\). At step \(i\), let the finite symmetric set \(\mathcal C_i\subset K_{i-1}\) map injectively to \(K_{i-1}/K_i\). Assume a priced reversible decoder for its image. A representative of \(L_i\), or an equivalent affine syndrome map, must be available to compute the mismatch of a current point in \(L_{i-1}\). If the decoder returns \(c_i\), subtract \(c_i\) and retain it in its own register. A miss keeps its failure flag through the remainder of the circuit.

Start once with a priced finite positive-amplitude Gaussian of law \(P_0(z)=e^{-aQ(z)}/Z_0\) on a domain in \(L_0\). Consider a set of physical words \(f\in L_k\) for which \(f+\sum_i\mathcal C_i\) lies in the initial domain. For each such \(f\), **every tuple of corrections is realized uniquely**. Its raw word is \(z_0=f+\sum_i c_i\). Before step \(i\) it equals \(f+c_i+\sum_{j>i}c_j\), whose class relative to \(L_i\) is \(c_i\bmod K_i\), since \(\mathcal C_j\subset K_i\) for \(j>i\). Induction therefore decodes exactly the prescribed tuple. Conversely, an initial word giving \(f\) and those corrections necessarily equals \(z_0\). This also proves that distinct tuples for the same word have distinct raw inputs.

Compute all these corrections in one circuit, preserving their amplitudes without measuring or renormalizing a stage. At the end apply the inverses of the independent preparations with amplitudes \(e^{-aQ(c_i)/2}/\sqrt{S_i}\), where \(S_i=\sum_{c_i}e^{-aQ(c_i)}\). Mark a clean zero in all correction registers together with all successful checks and any desired original physical condition. On each padded \(f\), the clean joint probability is at least
\[
                           P_0(f)\prod_i S_i .
\tag{5}
\]
Indeed its amplitude divided by \(\sqrt{P_0(f)}\) is exactly the fixed-inverse sum above with \(y=f\). Independent sign flips cancel all cross terms in the mean exponent, including interactions across different levels and interactions with \(f\). Jensen gives (5). The bound also holds under a common affine-centered Gaussian \(Q(z-t)\), by replacing \(f\) with \(f-t\) in the mixed term. Each full trial pays for one forward sweep of the decoders and one final set of inverses. When amplifying an original physical predicate, the reflection pays for that entire circuit and its inverse. No intermediate success probability is inverted. Approximation errors on initialized auxiliary registers add across the finitely many steps before applying the amplification error budget.

Disjoint child checks can be processed first by extending their corrections by zero into the ambient lattice. Every later parent correction must preserve the previously imposed child constraints. A nonrectangular raw truncation must contain the **full sum** of displacements around every claimed target. The isolated native index-\(p\) condition has no proper intermediate subgroup, because its quotient has prime order. One obtains a single genuine step there. Extra affine restrictions on the native input require their own argument that a marked minimum survives. The one-step subfield dictionary in the next section applies directly to the prime quotient.

The executable also checks a two-step instance over \(\mathbb Z^2\) with \(Q(u,v)=u^2+uv+v^2\). The first syndrome requires \(u=0\bmod 3\). On its kernel the next requires \(u/3+v=0\bmod5\). Use horizontal and then vertical ternary displacements and raw mass proportional to \(4^{-Q}\) on \([-4,4]^2\). The basis word \((3,-1)\) supplies cap seven, and \(Q\ge3u^2/4,\ Q\ge3v^2/4\) gives the required padding. The replay checks all 81 inputs and 45 compatible histories. Both physical ground words receive all nine histories. The final fixed inverses give a ground-probability ratio of \(780475969/9437184=82.7022095786\), exceeding the certified \((3/2)^2=9/4\). This control exercises the mixed metric and a genuinely successive pair of checks. [Runnable arithmetic audit](../code/experiments/tensor_displacement_preparation.py)

## A guaranteed dictionary for the dense native interval

Let \(n\) be a power of two, let \(p\) be a prime with \(2^{n/4}\le p<2^{1+n/4}\), and let \(\omega\bmod p\) have order \(2n\). The native ideal consists of coefficient words \(f\) with \(f(\omega)=0\bmod p\). Use the ordinary coefficient norm. For sufficiently large \(n\), two different binary words have the same native syndrome since \(2^n>p\). Their nonzero difference shows that \(B=n\) is a valid cap available to the preparation. Use \([-\lfloor\sqrt{B}\rfloor,\lfloor\sqrt{B}\rfloor]\) at each site, padding by one on all correction sites. Every true minimum then has all the necessary shifts in the child domains. The simple source sets \(a=\log 2\), and prepares each bounded digit by its one-dimensional weights \(2^{-j^2}\).

Let \(m\) be the largest power of two at most \(n/(4\log_2n)\), and \(b=n/m\). Assign the even slots to the right child. Its \(m\) slots \(0,b,\ldots,(m-1)b\) support independent corrections from \(\{-1,0,1\}\). They form a degree-\(m\) subfield word in \(Y=X^b\). The native kernel on this word is the index-\(p\) ideal \(P_m\) of \(\mathbb Z[Y]/(Y^m+1)\) at the residue \(\omega^b\). Multiplication by \(Y\) is an isometry with irreducible rational action. Its first canonical filtration subspace is invariant, hence full, so the least normalized determinant is \(p^{1/m}\). Also \(\lambda_1(P_m)\ge p^{1/m}\) directly by Hadamard on the \(m\) independent rotations of any nonzero word. [Filtration and list decoder](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

The choice of \(m\) gives \(p^{1/m}\ge n>3\sqrt m\). For an arbitrary mismatch \(d\), apply Theorem B(a) at parameter three to the target \(d e_0\) measured in a basis of \(P_m\). For each returned \(v\in P_m\), check whether \(d e_0-v\) is ternary and has syndrome \(d\). Every eligible displacement is within the guaranteed ball, and two such words would differ by a nonzero vector of \(P_m\) of length at most \(2\sqrt m\). Verification therefore defines a single-valued inverse, including an empty answer. It requires one fixed-rank quasipolynomial decoder per lookup, independent of the \(3^m\) dictionary size. Standard arithmetic constructs the ideal basis and the target from \((n,p,\omega,d)\). [Primary theorem and cost model](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L23)

Each ternary digit contributes \(1+2/2=2\) in (2). Every native minimum therefore has at least \(2^m=2^{\Omega(n/\log n)}\) times its probability under ordinary equality projection on the same children. A deterministic polynomial-time alternative takes the largest dyadic \(m\le\sqrt n/2\). A \(3/4\)-LLL basis of \(P_m\) has all Gram–Schmidt lengths at least \(2^{-(m-1)/2}\lambda_1(P_m)>2\sqrt m\) for sufficiently large \(n\). Babai nearest plane on the same target recovers every eligible word; test its digits and syndrome after reconstruction. That gives \(2^{\Omega(\sqrt n)}\) relative gain. In both cases the many displacements are invertible on only a subset of the syndrome group. The absolute target mass can still be small.

## Circuit precision and composition

Use a fixed running-time reversible implementation of the list decoder, retaining the classical mismatch as a control. Purify randomness and intermediate measurements, repeat, and keep any verified ternary answer. If a valid answer exists, amplification gives probability of omitting it at most \(\epsilon\). On a true miss every proposed answer fails verification. Compute the selected deterministic answer into a new register and run the amplified circuit backwards. On initialized auxiliary registers the resulting oracle has norm error \(O(\sqrt\epsilon)\) against the exact reversible answer. This bound holds on superpositions because the controlled mismatch labels are orthogonal. All gate-precision and conditional-rotation errors must also be budgeted. Standard repetition costs \(O(\log(1/\epsilon))\) decoder calls. In the dense construction all per-digit tables have polynomial size, their weight bit lengths are \(O(n)\), and the nonempty ground probability of the input product is at least \(2^{-O(n)}\) since \(B=n\) and each one-dimensional normalizer is bounded by an absolute constant. Errors exponentially small in \(n\) thus suffice for constant-relative lower bounds; the extra precision has polynomial bit cost.

For a reversible original threshold predicate \(0<G(x,y)\le T\), include that predicate and the success flag in the mark. If the compound ideal preparation \(A\) gives marked probability \(a_T>0\), the usual amplitude amplification uses expected \(O(1/\sqrt{a_T})\) calls to \(A,A^\dagger\) for a bounded-error search. Each call pays both child preparations, the mismatch decoder and the conditional erasures. The input-state reflection uses \(A(2|0\rangle\langle0|-I)A^\dagger\). With a finite call bound \(Q\), choose the per-call implementation error \(o(1/Q)\) for a constant total error. A worst-case negative decision needs a visibility lower bound for every nonempty threshold under test. If a normalized flagged child is passed to another join, preparing it and implementing its inverse incur its flag-amplification cost. The gain (2) is a local comparison, and does not automatically multiply through a tower of renormalized children. [Amplitude amplification](https://arxiv.org/abs/quant-ph/0005055) · [Coherent reweighting in the oracle model](https://arxiv.org/abs/1103.2774)

## Uniform preparation through an exact physical energy cap

Let \(\mathcal B_B=\{z\in\mathbb Z^n:\sum_i z_i^2\le B\}\) and suppose the supported box \(\mathcal C=\{-1,0,1\}^S\), with zero elsewhere, has injectively decodable syndrome. Prepare one joint uniform state on the distinct words of the Minkowski sum \(\mathcal E_B=\mathcal B_B+\mathcal C\). The support has the separable description

\[
t\in\mathcal E_B\quad\Longleftrightarrow\quad
\sum_i (\max(0,|t_i|-\mathbf1_{i\in S}))^2\le B .
\tag{3}
\]

For (3), minimize \(\|t-c\|^2\) by choosing a nearest allowed digit in every slot. For each remaining budget \(0\le b\le B\), precompute the number of possible suffixes, starting with one empty completion. The update sums the next suffix count at \(b-\max(0,|t_i|-\mathbf1_{i\in S})^2\) over all feasible digits. This takes \(O(n(B+1)(1+\sqrt B))\) integer additions, using \(O(n\log(B+2))\)-bit counts. The same table gives both lexicographic rank and unrank. Prepare a uniform rank, unrank into the physical register and erase the rank by computing it from the word. The numeric dependence on \(B\) is polynomial on the native cap \(B\le n\). Arbitrarily high binary-encoded physical budgets would need a separately priced counter.

On a decoded input \(t\), keep \(z=t-c\). Mark original membership and the desired physical condition, for example \(0<\|z\|^2\le B\) or \(\|z\|^2=e\) for an explicitly chosen \(1\le e\le B\). Every marked word has exactly \(3^{|S|}\) preimages \(z+c\). Their syndrome is \(s(c)\), the decoder recovers \(c\), and all lie in the prepared support by its definition. Their amplitudes are identical. Invert the fixed tensor of uniform ternary states on this branch. The amplitude of every marked word is then \(\sqrt{3^{|S|}/|\mathcal E_B|}\). All physical words in the marked set are equiprobable, and the conditional output is pure. For a physical marked set of size \(M\), the joint probability is \(M3^{|S|}/|\mathcal E_B|\). The flag must include the physical budget, since greater-energy outputs can have fewer available displacements. This works for all grades from the same cap preparation, with no ground energy supplied.

The improvement over native checking on a uniform ordinary ball is determined exactly by an input-computable aperture size. Map each aperture word to the integer residual left after subtracting its nearest box point. A residual digit zero on \(S\) has three preimages, and a nonzero digit has one. Thus

\[
\frac{|\mathcal E_B|}{3^{|S|}}=
\sum_{v\in\mathcal B_B}3^{-|\operatorname{supp}(v)\cap S|},
\qquad
\frac{3^{|S|}|\mathcal B_B|}{|\mathcal E_B|}
=\frac1{\mathbb E_{\mathrm{unif}(\mathcal B_B)}
       3^{-|\operatorname{supp}(v)\cap S|}} .
\tag{4}
\]

Enlarging an admissible coordinate set can only improve the physical probability. By permutation symmetry all sets of the same size have the same aperture, so among equally priced certified dictionaries one wants the largest slot count. With an integer half-width \(r_i\) at site \(i\), replace each factor \(3^{-1}\) at an occupied site by \((2r_i+1)^{-1}\), use \(r_i\) in (3), and check the decoder on the enlarged box.

For \(B=n\), (4) also guarantees an exponential relative gain in the number of corrected slots uniformly in \(p\). The ordinary ball has at least \(3^n\) integer words. For support size \(k\), \(\|v\|_1\le n\) gives at most \(2^k\binom nk^2\) words by choosing the support, signs and positive magnitudes. Therefore the probability of \(k<n/10\) is \(e^{-\Omega(n)}\), since \(2H_2(1/10)+1/10<\log_2 3\), where \(H_2\) is binary entropy. Conditional on \(k\), the support is a uniform \(k\)-subset. Its average factor in (4) is the normalized elementary symmetric function of order \(|S|\) of \(k\) entries \(1/3\) and \(n-k\) entries 1. Maclaurin's inequality bounds this by \((1-2k/(3n))^{|S|}\). Hence the expectation in (4) is at most \(e^{-\Omega(n)}+(14/15)^{|S|}\). The dense-prime subfield dictionary above gives an \(\exp(\Omega(n/\log n))\) relative improvement also for this uniform-ball preparation. The denominator in the absolute probability includes at least \((5/3)^n\) in (4) at \(B=n\), even for \(S\) equal to all sites, by just summing over ternary words. Absolute coverage still depends on the number of marked native words.

## Exact native replay

Run **python3 experiments/tensor_displacement_preparation.py**. The original input is \(n=16,p=65537,\omega=2\). The native word \(X-\omega\) gives the input cap five. The left digits \(x\) occupy the even sites in \([-2,2]^8\) and the right digits \(y_0\) occupy the odd sites in \([-3,3]^8\). Their probabilities are proportional to \(2^{-\|x\|^2}\) and \(2^{-\|y_0\|^2}\), with \(Z_L=(17/8)^8,\ Z_R=(545/256)^8\). A right correction \(c\in\{-1,0,1\}^8\) has syndrome \(2\sum_i4^ic_i\). Divide the mismatch by two modulo \(p\), center, and read eight balanced base-four digits. Residue 2 in any step or a final nonzero quotient signals failure. The ordinary sum has absolute value at most 21,845, so centering is exact on the full dictionary. This source does eight base-four steps followed by eight controlled ternary erasures. It has no winning word, syndrome table, or shell oracle as input. [Runnable arithmetic audit](../code/experiments/tensor_displacement_preparation.py)

Independent original-lattice enumeration visits 174,881 words through the cap, including zero. It finds 32 minima of energy five. Sixteen have a single right digit of absolute value one, and sixteen have a single right digit of absolute value two. At a zero right digit the gain is 2. At a right digit \(j\), its factor is \(1+(2^{2j}+2^{-2j})/2\). Multiplying the eight factors gives gains 400 and 1156 on the two respective types. Summing against their equal naive probabilities gives the following figures.

| Quantity | Probability |
|---|---:|
| Original equality projection and physical ground | \(1/(Z_LZ_R)=0.0000057000180270952\) |
| Clean corrected state, success flag and physical ground | \(778/(Z_LZ_R)=0.00443461402508\) |
| Success flag at any physical energy | \(0.10238989379668\) |
| Physical ground conditional on that flag | \(0.043311052103308\) |

The exact-integer audit checks all 65,537 decoder inputs against the explicit 6,561-element image, then independently sums all 209,952 inverse contributions on the physical ground words. An additional audit-only modular histogram uses 1,288,492 nonzero updates to sum the total flag weight. The script checks rational probabilities and conditional normalizers classically. It does not simulate a quantum device. The gain compares two preparations from identical normalized children on this input, which also has an elementary direct minimum. [Independent physical explanation](TWO_VIEW_LOCAL_WINDOWS.md)

On the same input, the uniform-ball calculation has \(|\mathcal B_5|=174{,}881\) and \(|\mathcal E_5|=147{,}910{,}401\) with eight odd correction sites. The input table uses 102 suffix-budget counts. Independent enumeration of the ordinary ball verifies (4), and 258 reproducible ranks from the full aperture round-trip exactly. Each of the 32 minima has all 6,561 distinct preimages in the aperture. Native checking on the ordinary uniform ball has probability \(32/174881=0.000182981570325\). The clean corrected preparation has probability \(32\cdot6561/147910401=7776/5478163=0.00141945393009\), a factor of \(42496083/5478163=7.75736008585\). The 778-fold figure above uses the Gaussian source and its own Gaussian baseline.
