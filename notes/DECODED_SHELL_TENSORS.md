# Preparing a native state from coefficient energies

An input lattice row can decode a Fourier state aimed at a whole coefficient shell. On the degree-eight input with prime 3217, the row has energy 12. The preparation gives a positive probability bound for every possible first shell through 12 before inspecting any candidate word. The independently measured minimum is 11. Representing a shell by coefficient counts allows coherent interference between different signs and permutations.

## The decoded Fourier map

Let the degree \(n\) be dyadic, let \(p\) be an odd prime, and let \(h_i=\omega^i\bmod p\) with \(\omega^n=-1\). Use \(C=\{f:h\cdot f=0\}\subset\mathbb F_p^n\), with centered physical digits. Assume \(2\sqrt B<p\) so every word through the coefficient-energy cap \(B\) has a unique centered representative. Take any integral nonzero native row \(a\) from the input and form the matrix \(A\) with rows its signed rotations. Then \(Ah=0\bmod p\) and \(A\) is invertible over the rationals by irreducibility of \(X^n+1\). Put \(L=\lfloor(p-1)/(2\|a\|_1)\rfloor\), \(I=[-L,L]\), and \(D=I^n\).

For every \(v=s+th\bmod p\) with \(s\in D\), center the entries of \(Av\bmod p\) to obtain \(As\) exactly. One rational solve gives \(s\) and then \(t=v_0-s_0\bmod p\). All translates of \(D\) by the dual line are disjoint. For any normalized state \(g\) on \(D\), prepare \(t\) uniformly, add \(th\), erase \(s,t\) using the decoder and Fourier transform the received register. Character orthogonality gives the physical amplitude

\[
  \sqrt p\,\langle\chi_f,g\rangle\,\mathbf1_{f\in C},
  \qquad \chi_f(s)=p^{-n/2}\exp(2\pi i\,s\cdot f/p).
\]

This produces a normalized native state. The decoder uses any qualifying lattice row, including a nonminimum row. This step is an instance of decoded quantum interferometry. The choice of tensor on the decoder window determines the overlap with short words. [Jordan et al.](https://doi.org/10.1038/s41586-025-09527-5) · [Earlier conditional Fourier construction](CONDITIONAL_FOURIER_PILOT.md)

## A tensor for an unknown signing and ordering

A type \(T\) specifies the counts of each absolute digit. Write \(w_T=|T|^{-1}\sum_{f\in T}\mathbf1_D\chi_f\) and \(\delta=(|I|/p)^n\). Each \(w_T\) is invariant under all signed coordinate permutations, even though \(C\) need only be invariant under signed cyclic rotation. Consequently, for any invariant state \(g\) supported on \(D\) and any \(f\in T\), one has \(\langle\chi_f,g\rangle=\langle w_T,g\rangle\). For a single type, \(g=w_T/\|w_T\|\) attains the largest possible amplitude magnitude among these invariant states.

The scaled Gram matrix \(K_{TU}=\langle w_T,w_U\rangle/\delta\) costs no loop over \(p\) or over the signed permutations. For a fixed representative \(x\) of \(T\), it is the mean of \(\prod_i k(x_i-y_i)\) over \(y\in U\), where

\[
 k(j)=\frac{\sin(\pi |I| j/p)}{|I|\sin(\pi j/p)},\qquad k(0)=1 .
\]

Use the limiting value at multiples of \(p\). Draw the next magnitude according to its count among the remaining slots, average over its two signs and recurse on the counts. This also handles digit zero. With a maximum of \(d\) distinct nonzero magnitudes per type, each pair takes \(n^{O(d+1)}\operatorname{poly}(\log p,\text{precision})\) work. The number of tested types is charged. Covering the entire ball this way has a quasipolynomial bound when the digit alphabet has polylogarithmic size and the number of types is quasipolynomial.

For a written type family and nonnegative coefficients \(b_T\) summing to one, take \(g\propto\sum_T b_T w_T\). On any occupied type \(U\) in the family, each native word has unconditional probability

\[
        p\delta\,\frac{|(Kb)_U|^2}{b^\mathsf T K b}.
\]

Every nonzero native word through the cap has \(2n\) distinct signed rotations of that type. Thus \(2np\delta\min_U |(Kb)_U|^2/(b^\mathsf T K b)\) bounds the probability of an occupied first shell covered by the family. This is an absolute input test on the state before identifying the shell. One option for choosing the coefficients is to seek the closest point to zero in the convex hull of the \(w_T\). At an optimum \(w_*\), every real \(\langle w_T,w_*\rangle\ge\|w_*\|^2\). The replay takes a finite number of steps, rounds coefficients to dyadic rationals and verifies the displayed bound directly with interval arithmetic.

## Constructing the state at large modulus

For each physical coordinate, a local dual amplitude is a cosine of its frequency times the dual digit. A coherent sum over positions of a given frequency is the multiset permutation tensor familiar from Dicke states. Here the local waves restricted to \(I\) are nonorthogonal. Direct contraction of their Gram matrix accounts for the interference. [Raveh and Nepomechie](https://arxiv.org/abs/2408.04729)

To synthesize \(g\), compute the squared norm over each binary prefix of its dual digits. A prefix restricts each dual coordinate to a singleton or interval. For a pair of frequencies the restricted local Gram entry is a finite geometric sum, computable with polynomially many bits of work in \(\log p\) and the requested precision. Propagate the two remaining magnitude-count vectors and sum over sign choices. Consecutive prefix norm ratios give controlled amplitude rotations. Apply the sign of the real terminal amplitude, which the same single-copy recurrence computes. This directly prepares the state with all work registers cleared. There is no acceptance factor for restricting an ambient shell state to \(I^n\). Equivalently, a uniform whole-energy shell template can be contracted with just a remaining energy counter per copy. Separating types retains the ability to certify the individual overlaps.

The binary tree depth is \(O(n\log p)\). Pair contraction uses at most \((n+1)^{2(d+1)}\) count pairs per layer per pair of tested types. The positive coefficients give squared norm at least \(p^{-n}\) from \(s=0\) alone before normalization. Evaluating the masses to absolute error exponentially smaller than the desired error divided by the number of prefixes suffices. For example, truncate below that accuracy, using an accumulated discarded probability bound from the number of prefixes, and bound error in the surviving ratios with the resulting lower bound on their denominators. This costs polynomial extra bits in \(n\log p\), coefficient bit size and the requested log accuracy. The replay checks the probabilities by tensor contraction and independently tests a complete two-coordinate Fourier transform. It does not simulate the larger circuits.

## Two checks and a larger window

| Native input \((n,p,\omega)\) | Input cap | Types | Type-tensor orbit floor | Actual first-shell mass, flat box | Actual first-shell mass, type tensor |
|---|---:|---:|---:|---:|---:|
| \((8,3217,279)\) | 12 | 26 | 0.0016591567 | 0.0017520907 | 0.0017672840 |
| \((16,65537,2)\) | 5 | 7 | 0.0063276126 | 0.0056951020 | 0.0063276128 |

The first row's independent search visited 101,041 physical tuples and found 16 minima of energy 11. The second visited 174,881 tuples and found 32 minima of energy five. On the second input the basis already contains a minimum. All search outcomes were used only in the audit. [Replay](../code/experiments/decoded_shell_tensors.py)

A larger product window followed by a reversible wrap test gives stronger input floors on these two fixtures. The failure branch emits the native incumbent. Pricing the failed dual offsets by exact univariate tail counts gives first-orbit floors of 0.0161095590 and 0.0071592708, respectively, on the successful branch alone. The choice among 65 widths uses only the incumbent, modulus and coefficient energy. [Guarded window proof and replay](GUARDED_DUAL_BOX.md)

The same guard applies to the coherent type mixture. If a fraction at most \(\beta\) of the raw box offsets fails, deleting their contributions can decrease the unnormalized scaled amplitude by at most \(\beta\), since each type is a mean of unit phases and \(\sum b_T=1\). A valid per-word success floor is consequently \(p\delta\,(|(Kb)_U|-\beta)_+^2/(b^\mathsf T Kb)\). This coarse penalty pays for every failed offset at its maximum possible amplitude. The one-row weighted recurrences give sharper information when the tensor has a small dictionary.

The type calculation and absolute floors above use the native coefficient metric. For a graph of physical templates produced by the tower, a different phase-sampling argument prices a whole family under a bound on its character rank or a certified bound on physical dispersion. An exact character-rank bound also admits direct deterministic recovery from the original graph. A lower bound on the best absolute visibility across all inputs of the fixed-rank tower remains open. [Graph preparation](DUAL_TEMPLATE_PHASE_COVER.md) · [Exact rank inverse](DUAL_SECTION_RANK_INVERSE.md) · [Combining successive tower corrections](TENSOR_DISPLACEMENT_PREPARATION.md)
