# Calibrating a Hadamard readout on ordinary child records

At a tower join the left child emits a physical record \(u\) with label \(a(u)\). The right child emits \(v\) with label \(s(v)\) and injective binary encoding \(w(v)\in\mathbb F_2^b\). A wanted pair has equal labels and passes the original energy and membership tests. Include multiplicities in the child laws \(\mu,\nu\), using canonical physical encodings for the readout. The number of labels can be exponential.

## What to measure on a foreign word

Take a written bank of \(J\) procedures. At a label \(s\) and a binary mask \(t\), procedure \(j\) computes a real amplitude \(g_j(s,t)\in[-1,1]\). Charge the cost of evaluating this function at an arbitrary supplied label. Prepare a uniform mask, load the amplitude into a flag, uncompute the evaluation, and apply the binary Hadamard transform to the mask register. For a supplied left label \(s\), the unconditioned probability of the successful flag and a particular string \(w\) is

\[
 p_j(s,w)=\left|2^{-b}\sum_t g_j(s,t)(-1)^{t\cdot w}\right|^2.
\]

This follows by taking the coefficient of \(w\) in the transformed successful-flag component. A sign predictor with agreement \(1/2+\eta\) with a word's parities gives it probability \(4\eta^2\). There is no conditioning on a successful flag in this formula. A mixture with probabilities \(\lambda_j\) gives the sum of the corresponding probabilities. Check each physical output against the left record. This use of a weak inner-product predictor is the quantum Goldreich–Levin readout. [Adcock and Cleve](https://arxiv.org/abs/quant-ph/0108095)

For each *ordinary right record*, both its label and its bits are known. Its self-score

\[
 b_\lambda(v)=\sum_j\lambda_j p_j(s(v),w(v))
\]

can therefore be estimated from uniform random masks and forward evaluations alone, even if sampling the right child conditional on this label is expensive. For instance two independently drawn masks give an unbiased bounded estimate of each squared correlation by multiplying their signed responses. A response obtained by randomized computation may be replaced by its mean when independent randomness is used for the estimates. A coherent implementation of that mean requires preparing and unpreparing the randomness and charging the zero-work flag.

## A guarantee fitted before there is a matched key

Fix a target fraction \(0<\rho\le1\). Define the bottom-tail mean

\[
 T_\rho(\lambda)=
 \max_{0\le z\le1}\left(z-\rho^{-1}\mathbb E_\nu[(z-b_\lambda(v))_+]\right).
 \tag{1}
\]

Let \(\Gamma\) be *any* probability law on wanted pairs, with \(\mu\ge\beta_L\Gamma_L\) and \(\nu\ge\rho\Gamma_R\). There need be no appreciable mass on an individual parent. One left draw followed by the mixed Hadamard readout and the physical test succeeds with probability at least

\[
                       \beta_L T_\rho(\lambda).                  \tag{2}
\]

For fixed \(u\), all distinct valid partner strings are disjoint measurement outcomes. Their summed probability bounds the mean probability for a partner drawn from \(\Gamma(\cdot\mid u)\). Integrate over \(u\) using left domination. Equality of labels on the wanted pairs gives the lower bound \(\beta_L\mathbb E_{\Gamma_R}b_\lambda\). For every \(z\), right domination gives \(\mathbb E_{\Gamma_R}b_\lambda\ge z-\mathbb E_\nu(z-b_\lambda)_+/\rho\). Formula (1) is sharp if the only information about the right marginal is the domination: fill the lowest-scoring \(\rho\) fraction of \(\nu\), splitting a threshold atom if necessary. Thus (2) uses a quantity which can actually be trained and validated without a native example.

For accuracy \(\epsilon\) and failure probability \(\delta\), let \(a\) be a rational of order \(\rho\epsilon/16\). Take

\[
 N=O\bigl(a^{-2}[(J+1)\log(2+J/a)+\log(2/\delta)]\bigr)
\]

ordinary receiver samples. At each sample estimate all \(J\) self-scores to error \(a\) using \(O(a^{-2}\log(2NJ/\delta))\) independent mask pairs per score. Clip estimates to \([0,1]\). Fit (1) on these samples by a linear program in \(z,\lambda\) and one nonnegative slack per record, imposing slack at least \(z-b_\lambda(v)\). To see the guarantee, approximate the simplex in \(\ell_1\) and \([0,1]\) in absolute value by nets of mesh \(a\) with combined size \((2+O(J/a))^{J+1}\). Each hinge cost is bounded by one and is Lipschitz in these two distances. Hoeffding's inequality, a union bound on the net and the score error bound give uniform objective error at most \(\epsilon/2\) with suitable absolute constants. The fitted mixture then achieves \(\max_\lambda T_\rho(\lambda)-\epsilon\). The nets occur only in the proof. Training and the linear program take polynomial time in \(J,b,1/(\rho\epsilon),\log(1/\delta)\) and the priced operations and precision bits. A positive certified lower bound, with its statistical confidence, can be substituted in (2). Coherent implementation errors subtract their actual trace-distance bound from the per-trial guarantee.

## Constructing the response from inexpensive windows

Here is a sufficient window theorem for the amplitude itself. At a supplied label \(s\) and mask \(t\), a written family of relaxed receiver sets contains the true receivers at \(s\) in **every** set. The sets can depend on the mask. Each set has a paid feasibility test with a binary linear hash of the receiver bits and one extra parity. For a receiver \(v\) at \(s\), suppose that on a fraction at least \(\delta\) of all masks, some tested set contains at most \(K\) distinct strings with parity opposite to \(t\cdot w(v)\). The useful set may depend on \(s,t,v\). There is no bound on the number of strings of the other parity or on the union of competitors over different masks.

Select a binary matrix \(A\) of \(d\) independent uniform rows with \(2^d\ge\max(1,2K)\), and an independent uniform bucket \(c\in\mathbb F_2^d\). Hold both fixed through one Hadamard transform. For each mask compute which parities remain possible in every relaxation after imposing \(Aw=c\). Intersect the resulting two-symbol lists. Use the sign of the unique surviving parity as the amplitude, and zero if the intersection has size zero or two. Uncompute all feasibility registers before the transform.

The probability of outputting this particular \(w(v)\), including the bucket choice and the successful flag, is at least

\[
                        \frac{\delta^2}{4\,2^d}.                \tag{4}
\]

To prove it, evaluate the contribution of bucket \(c=Aw(v)\) for each \(A\). Soundness makes every nonzero response in this bucket agree with \(v\), even on masks for which the size assumption fails. For each qualifying mask fix one witnessing relaxation before drawing \(A\). Each of its wrong strings shares the hash of \(w(v)\) with probability \(2^{-d}\). Their union has probability at most \(K2^{-d}\le1/2\). Thus the expected fraction of masks forced in the correct bucket is at least \(\delta/2\). The Fourier amplitude at \(w(v)\) equals that fraction exactly. Average its square over \(A\), apply Jensen, and multiply by \(2^{-d}\). This also gives forward validation with arbitrary window sizes: measure the fraction forced in the known correct bucket on ordinary receiver draws and random masks and hashes. The same matrix must be used on the two masks when estimating the mean squared fraction. If \(K=0\), take \(d=0\) and the stronger probability \(\delta^2\).

The procedure is input-selected. It tests every written relaxation for each mask without learning which one witnesses the premise. If a fraction \(q\) of left proposals have even one wanted partner satisfying the premise, a trial succeeds with probability at least \(q\delta^2/(4\,2^d)\). The wanted partner may differ at every left address. Taking the smallest allowable \(d\) charges \(O(1+K)\) for the guessed bucket in the trial bound.

For a coefficient tower with digit-local binary encoding, augmentation of one additive grade transfer by the hash and parity multiplies its state width by at most \(2^{d+1}\). At a binary join charge the pair-transition cost on the enlarged widths. One concrete relaxation uses the centered integer receiver score \(S(v)\) modulo a chosen small modulus \(m\). Allow residues \(s_0+jp\bmod m\) for the full carry range from the coefficient bound, where \(s_0\) represents \(s\). Each such test is sound and needs only an \(m\)-valued counter besides the written grade constraints. Different small moduli can be tested separately. Exact guards, pin costs and all original constraints not present in these relaxations are charged or verified at output. The true fiber size by itself gives no bound on the wrong strings in any one affordable relaxation.

## The displacement that the calibration sees

There is a direct formula when both physical records live in the same additive coordinates and the proposed parent is the difference \(y-u\). Evaluate the same prime label on each side. Write \(b_\lambda(y)=0\) outside the encoded receiver records, and reject other outputs. For every native displacement \(f\), if only membership and its energy remain to be checked, the probability of outputting that specific displacement is exactly

\[
                 \sum_y \mu(y-f)b_\lambda(y).                    \tag{3}
\]

Indeed the two labels at \(y-f\) and \(y\) agree. Any further pair restrictions insert their indicator inside the sum. Consequently even a foreign \(y\) for which the forward mask response is useful contributes to the probability of a minimum whenever its translate lies in the left source. This statement has no randomness assumption on native residues. If a common sublaw of mass \(\alpha\) lies below both \(\mu(y-f)\) and \(\nu(y)\), (3) is at least \(\alpha T_\alpha(\lambda)\). Several displacements can instead be treated collectively by (2).

For an explicit scope check, take both laws uniform on the same integer cube \([-A,A]^n\) in the coefficient model. The overlap for \(f\) is \(\prod_i(1-|f_i|/(2A+1))_+\), where each factor is individually truncated at zero. If \(\|f\|^2\le B\) and \(A\ge B\), the overlap is at least \(1-B/(2A+1)>1/2\), since \(\|f\|_1\le B\). This auxiliary source may exceed the half-budget. Its price in resolution is rigorous: at each label Parseval gives \(\sum_{y:s(y)=s}b_\lambda(y)\le1\), so its forward mean is at most \(p/(2A+1)^n\) for one prime label. This holds for every bank and mixture. A comparison with perfect Hadamard orthogonality alone cannot turn the large geometric overlap of this cube into a large tail score.

The ordinary coefficient tower guarantees balanced allocations. To apply (2) uniformly one still needs input-selected child laws and mask responses with adequate *simultaneous* matching mass and calibrated tail score, or another preserving cut when that test is small. Calibration on the right applies to arbitrary finite encodings and original verifier metrics. The cube calculation uses the coefficient metric. [Collective tag bounds](COLLECTIVE_TAGGED_ALLOCATION_SEARCH.md) · [Binary tensor equations for physical partners](COLLECTIVE_RECEIVER_FIBERS.md)
