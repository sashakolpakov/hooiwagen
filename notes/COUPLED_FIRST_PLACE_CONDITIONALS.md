# Coupling conditioned first-place states through one exterior

Use the product coefficient prior, inside uniform-trit flags, hash width \(b\), rank failure \(d_H\) and defect \(D_H\) of [first-place flag conditioning](FIRST_PLACE_FLAG_CONDITIONING.md). Let \(U\) denote the exterior tuple, \(P_U\) its prior, and \(P_c^U\) its law conditioned on a named syndrome \(c\). Assume \(d_H<1\).

## Exterior probabilities at rare events

At every supported \(u\),

\[
 3^{-b}(1-d_H)\le P(C=c\mid U=u)\le 3^{-b}(1+D_H).
\]

The full-rank settings contribute the lower bound. Conditional on any mask of rank \(r\), the syndrome likelihood is at most \(3^{-r}\), even after fixing the outside and inactive trits. The flags are independent of \(U\). The same two bounds apply to \(P(C=c)\). Thus with \(\alpha=(1-d_H)/(1+D_H)\),

\[
 \alpha P_U(u)\le P_c^U(u)\le P_U(u)/\alpha.
\]

For any nonnegative reward depending on the exterior, its baseline expectation is at least \(\alpha\) times its conditional expectation. If a physically checked decoder on the true conditioned input has unconditional success \(\epsilon\) in completing its input exterior, the probability that an ordinary baseline exterior admits that completion is at least \(\alpha\epsilon\). In the coherent version it suffices that the successful input effect is supported on the good-exterior subspace. This bound still applies when \(\epsilon\) is smaller than the trace error. Any later postselection must enter \(\epsilon\). The affine child for an eligible exterior still has to be priced.

Every true conditional has an explicit full-rank component, of weight \(\alpha_c=P(\mathrm{full}\mid c)\ge\alpha\), with the same outside distribution \(P_U\). Hence even a finite list of arbitrarily many conditioned laws admits a classical coupling that shares the exterior with probability at least \(\min_c\alpha_c\). In the existence proof a single uniform number chooses the full branch at each target by comparing with \(\alpha_c\). On these branches share one exterior and one full mask. The algorithm can sample the full component directly with rank success \(1-d_H\). Preparing the deficient components or computing their exact weights has its own cost.

## Two ground outcomes

With a shared exterior, full mask and optionally shared inactive trits, solve the two affine trit systems with independent free digits and conditional scalar lifts. Each output has exactly its original full-rank conditional law. For two targets the only general lower bound from their two success probabilities \(p_1,p_2\) alone is \((p_1+p_2-1)_+\). A joint law of the two *classical* outcomes suffices for decoders acting separately on each exterior fiber. Two copies of a coherently sampled common exterior generally dephase each other's off-diagonal terms. The single-output flag fidelity does not assert simultaneous fidelity of two pure conditional states. Indeed, the product of the two ideal pure states has weight \(\sum_u P_c^U(u)P_{c'}^U(u)\) on the equal-exterior subspace, an upper bound on its squared overlap with any state supported there.

For \(M>1\) input-selected targets choose two different indices uniformly. Let \(s_c(W)\) be conditional success at target \(c\) given all shared randomness \(W\), including the exterior, and use independent remaining randomness. If \(\epsilon=M^{-1}\sum_c\mathbb E s_c\), their joint success is at least

\[
             \left(\frac{M\epsilon^2-\epsilon}{M-1}\right)_+ .
\]

Sum \(s_c s_{c'}\) over distinct ordered pairs. Its numerator is \((\sum s_c)^2-\sum s_c^2\). Use Jensen on the first term and \(s_c^2\le s_c\) on the second. This bound concerns random distinct targets and requires the stated achieved marginal success.

There is a physical reason to distinguish a fixed exterior from its rotation orbit. Write a mixed native word as \(a+Xb\) with \(Y=X^2\). Under the full signed root orbit the odd halves are \(Y^j b\) and \(Y^j a\), \(0\le j<n\). Each list is injective because \(Y\) has order \(n\) and the lower ring embeds in a field. For odd energy the two lists are disjoint by their unequal squared norms. Thus when the entire first shell is one mixed orbit of odd energy, no two words in distinct syndrome cells can both win at the same exterior. The verified \(n=128,p=6394600193\) shell has exactly this property. [Native whole-shell certificate](UNIMODULAR_NEIGHBOR_FOLD.md)

## An equivariant hash and a single priced orbit of exteriors

Let \(K_0=\mathbb F_{3^e}\) be a subfield of the first residue field, and choose a subgroup chosen from the input \(\Gamma\) of even signed rotations with residue scalars in \(K_0^*\). Take a uniformly random \(K_0\)-linear hash \(H\) into a target space of dimension \(s\) over \(K_0\), meaning a random matrix with \(s\) rows without conditioning on full rank. Its ternary output width is \(b=es\). For every nonzero ternary functional \(u\) on the output, \(uH\) is uniform on *all* ternary functionals on the input. Indeed \(u\) is the field trace of a nonzero \(K_0\)-linear functional, whose product with the random matrix is a uniform \(K_0\)-row. Trace gives a bijection from these rows to ternary functionals. Thus for ternary-independent reservoir columns the original exact defect average satisfies the original identity.

\[
     \mathbb E D_H=(3^b-1)\prod_{j\in J}(1-2\lambda_j/3).
\]

Now \(H(gx)=gH(x)\) for every \(g\in\Gamma\). Symmetrize the prior by drawing uniform \(g\) and outputting \(gx\). For a named nonzero \(c\), choose uniform \(g\), run the original full-rank sampler at \(g^{-1}c\), and rotate its word by \(g\). The likelihood for any full setting is \(3^{-b}\) at every target. Consequently this is exactly the full-rank conditional of the symmetrized prior. Its ideal conditioned marginal and its full-rank approximation are both equivariant. A draw at \(c\) therefore gives a coupled draw in every cell \(gc\) by deterministic rotations. All these words have the same energy. Their exterior children differ by known isometries, so one exact affine solve serves the whole orbit. In particular the probability that *all* these words win equals the single-cell win probability. This coupling changes the exterior by specified even rotations.

There are at most \(n\) even rotations. If physical prior probabilities can be evaluated and scalar rotations synthesized to the requested precision, the symmetrized single-state posterior is also erasable. On the ideal prior at a given word \(x\), the posterior weight of the latent \(g\) is proportional to \(P(g^{-1}x)\). For each \(g\), reverse its local flag posterior first. Undo the remaining \(g\)-posterior using this list of at most \(|\Gamma|\) weights. The conditioned-good joint overlap proof applies before and after these operations. For an orbit of labels one may additionally prepare a uniform coherent rotation of a single physical conditional. Distinct \(gc\) determine the acting scalar when \(c\ne0\) and the scalar action is faithful. Its index is erased by computing the output syndrome. Gate cost includes the finite rotation list. The absolute first-shell mass of the base conditional still has to be proved.

## Checks

Run `python3 experiments/flag_coupled_orbit.py`. At \((n,p,\omega)=(4,17,2)\), take \(f=2-X\), inside generator 17 and exterior generator \(17+f\). The inside coefficient is uniform on \(\{-1,0,1\}\) and the exterior coefficient is uniform on \(\{-1,1\}\). Constant-coordinate projection in the first \(\mathbb F_9\) gives full flag rank with probability one. The exhibited word has energy five. Every nonzero word below five consists of distinct signed units, whose evaluation at 2 is nonzero of absolute value at most 15, or a single doubled unit. The two nonzero target cells each have conditional ground mass \(1/2\). They require opposite exterior coefficients, so joint ground mass at the same exterior is zero.

At \((8,17,3)\) the replay takes the first two independent even basis reductions, chooses a signed exterior row from the four computed rows, and uses all eight even rotations. The hash is the sum of the two first-place \(\mathbb F_9\) coordinates, fixed before shell inspection. There are 72 base words, 576 rotated records and 1,024 weighted flag paths. At each of the eight nonzero targets the good conditional has ground mass \(8/64=1/8\), versus \(4/29\) in the true conditional. The rank herald succeeds with probability \(9/16\), giving probability \(9/128\) of eight jointly winning rotated words before that herald. A separate enumeration of \(3^8\) physical vectors certifies the full first shell of 32 words at energy three. The ensemble defect check uses all 81 field-linear matrices and four flag masks. The eight outputs on a success are rotations of one word. [Exact replay](../code/experiments/flag_coupled_orbit.py)
