# A native pivot state from coherent endpoint pairs

Let the physical syndrome be
\(E(x)=\sum_{i=0}^{n-1}x_i\omega^i\pmod p\), with \(\omega\) of order
\(2n\) and \(n\) dyadic. Use a known nonzero native word to set a squared
energy cap \(B<p^2\). The trial population consists of the ordinary words
\(x=(a,y)\) with \(\|x\|^2\le B\) and \(y\ne0\). The actual output is
\(F(y)=(\operatorname{center}_p(-E(0,y)),y)\).

For each trial, use a collection of endpoint pairs \((v+x,v)\) with
known label \(r_v=E(v)\). The permitted endpoints may depend on \(x\).
For a uniform gauge \(g\in\mathbb F_p\), give a pair the phase
\(\chi(g r_v E(x))\), where \(\chi(t)=\exp(2\pi i t/p)\). This is a
relative quadratic phase on the two endpoints since
\(2r_vE(x)=E(v+x)^2-E(v)^2-E(x)^2\). For each trial, let \(c_r(x)\)
count its permitted endpoints at residue \(r\), and put \(C(x)=\sum c_r(x)\).
The squared magnitude of their amplitude sum is exactly \(C(x)^2\) on
native trials. For every other trial its expectation is
\(\sum_r c_r(x)^2\), by orthogonality in \(g\). Thus splitting a single
false trial into many distinct prime labels reduces its expected weight
relative to a native trial with the same number of decompositions.

## A certified overlap from the input

Choose one correcting sign at each coordinate. Set \(s_i(x)=1\) when
\(x_i\le0\) and \(-1\) otherwise. Moving from \(x\) to
\(x+s_i(x)e_i\) increases its squared energy by at most one. Define
\[
 \phi_g(x)=\frac1n\sum_i\chi(g s_i(x)\omega^i E(x)).
\]
The \(n\) labels are nonzero and pairwise distinct because the \(2n\)
signed roots have different residues. Every \(\phi_g\) equals one on
every native trial. At each individual nonnative trial,
\(\mathbb E_g\phi_g=0\) and \(\mathbb E_g|\phi_g|^2=1/n\).
Averaging \(L\) independent gauges gives mean squared amplitude
\(1/(nL)\) at each such trial.

For any input list of gauges and rational real weights with
\(\sum_g b_g=1\), let \(A(x)=\sum_g b_g\phi_g(x)\) and
\(Z=\sum_x|A(x)|^2\). Prepare the single-word pure state
\[
 \sum_{y\ne0}
   \sqrt{\frac{\sum_{a:\,\|(a,y)\|^2\le B}|A(a,y)|^2}{Z}}
   \;|F(y)\rangle .
\]
All omitted trial pivots are marginalized in the prefix computations.
The residual physical tail uniquely identifies the output word. In
particular this state requires no retained landmark, trial pivot or
successful postselection.

**Its ground probability is at least \(2n/Z\).** A shortest word and its
\(2n\) signed rotations all lie in the input ball. They are distinct
since multiplication by the roots of unity acts freely on a nonzero
field element. Their tails are nonzero since a native monomial in this
ball would need a nonzero coefficient divisible by \(p\). Their tails
are distinct since the centered native pivot uniquely determines a word
when its other coordinates are given, provided
\(2\sqrt{B}<p\). More generally it is enough that each shortest word has
a centered pivot, which follows by minimality even under the displayed
weaker hypothesis \(B<p^2\): replacement by a smaller congruent pivot
would give a shorter nonzero native word. Each of the \(2n\) trial
amplitudes equals one. A bound on the computed \(Z\) therefore gives a
lower bound on actual ground overlap before the minimum is known.

## Computing the state and choosing its weights

Build the real Gram matrix of the features on the full population. To
price an entry of the Gram matrix for any fixed tail prefix, expand the
two root sums, then choose the two signs. Their digit tests are local.
The remaining prime phase is an additive character of the trial word
with written frequency \(g s_i\omega^i-h s_j\omega^j\).
Ordinary one-coordinate energy transfers compute the entry. Subtract
the at most \(2\lfloor\sqrt B\rfloor+1\) trial words whose physical
tail vanishes, if the prefix permits them. No array indexed by prime
residues is required. The transfer ran on the two joined endpoints
because their difference and their two eligibility checks were all
expressible with these local data.

Use the root Gram to choose coefficients so as to reduce \(Z\) subject
to their sum being one. A floating point regularized solve followed by
dyadic rounding is sufficient when the resulting rational vector and
its norm are verified. The overlap certificate uses that verified
norm. Each prefix has nonnegative mass equal to the same quadratic
form of its own Gram matrix. Taking square roots of conditional mass
ratios prepares its tail digits in sequence, after which reversible
modular arithmetic fills the native pivot.

For an \(\epsilon\)-approximate preparation it suffices to compute each
queried child mass with absolute error
\(O(\epsilon^2 Z/(2\lfloor\sqrt B\rfloor+1)^{n+1})\), clip to
nonnegative values and locally normalize. Indeed, if exact child
masses have total \(m>0\), the conditional distribution incurs total
variation at most the sum of child absolute errors divided by \(m\);
an all-zero estimate may use any distribution. Each prefix has
probability \(m/Z\). Summing over all prefix levels bounds the total
variation, and taking square roots of probabilities bounds the
Euclidean state error by its square root times \(\sqrt2\).
The needed number of bits is polynomial in the input and
\(\log(1/\epsilon)\). For the native polynomial energy caps, a single
prefix computation uses polynomially many operations in \(n,B,L\)
and these bit lengths. The replay checks the classical transfer
arithmetic and physical probabilities.

## Empty-shell cuts and the remaining search

For an exact energy shell, its own Gram gives a bound \(Z_e\) using
its own fitted weights. Any occupied shell contributes at least one
full signed orbit of \(2n\) unit trial weights. Thus \(Z_e<2n\)
certifies an empty shell. The same digit transfers compute all
shell Gram matrices in a single pass by retaining their per-energy
outputs.

For each fixed tail prefix, its mass dominates the number of native
trial completions in that shell. Keep only prefixes whose certified
mass upper bound is at least one. At precision \(\delta<1\), each
retained prefix has true mass at least \(1-\delta\), and the total
mass at every depth is \(Z_e\). The search tests at most
\(O(n(1+\sqrt B)(1+Z_e/(1-\delta)))\) prefixes, where a terminal
tail is checked by testing its allowed pivots in the native congruence class. There are at most two since \(B<p^2\).
Thus a measured quasipolynomial normalization bounds both search and
preparation on the input. These conclusions require no false-residue
count.

## More than one correcting coordinate

Use all \(k\)-subsets of coordinates, each moved by its correcting sign.
For fixed \(x\), when \(2k<\mu\) all \(\binom nk\) subset residues
are distinct and nonzero. A collision would give a nonzero native
difference with entries in \(\{-1,0,1\}\) and squared norm at most
\(2k\). Thus the individual false-trial mean squared amplitude for the
normalized subset sum, averaged over \(L\) independent gauges, is
\(1/(L\binom nk)\). The two subset expansions give at most \(2k\)
digit-sign gates per transfer and total cost \(n^{O(k)}\operatorname{poly}(B,L)\).
A pair of half towers can build the subset list by distributing the
\(k\) positions between their children. Small minima through \(2k\)
can instead be tested directly within \(n^{O(k)}\) work. This argument
controls the gain per false trial. A quasipolynomial bound on the
remaining total normalization for all dense inputs remains open.

## Replays

Run `python3 experiments/coherent_self_join.py --train --input n p omega`.
Adding `--source-only` omits independent enumeration. The cap is the
energy of an input Gram-LLL word. The written gauges are zero and
successive powers of two through the bit length of \(p\). The final
audit enumerates the native ball independently and sums the physical
ground weights after filling the actual pivot.

| Input \((n,p,\omega)\) | Cap | Audited minimum | Root pair transfers | Certified ground mass before audit | Audited mass | Unweighted pivot mass |
|---|---:|---:|---:|---:|---:|---:|
| \((8,337,191)\) | 6 | 6 | 13,200 | 0.17825836 | 0.18224562 | 0.00466472 |
| \((8,3217,279)\) | 12 | 11 | 21,840 | 0.01531143 | 0.01557764 | 0.00055427 |
| \((16,1153,194)\) | 4 | 4 | 77,376 | 0.14516598 | 0.14555806 | 0.00140598 |

The optional `--shells` run excludes energies 1 through 4 directly on both degree-eight inputs and energies 1 through 3 on the degree-sixteen input. The final trained audit independently recomputes the normalization by summing physical words. The `--check-prefix` option also verifies the trained first-digit partition.

The default single-gauge replay uses both signs at zero, prices the
unnormalized endpoint sum, and checks a full first-digit partition.
Its finite checks do not require a minimum or a winning chart as an
input.
