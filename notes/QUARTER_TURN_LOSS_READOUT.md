# Read only the half words exposed by a quarter-turn loss

Use the fixed Gaussian pivot at sites \(0,m\) of the degree-\(2m\) native lattice. Fix a nonzero physical pivot \((a,b)\), put \(i=\omega^m\), \(c=a+ib\bmod p\), and \(s=c/(1+i)\). The two unshifted half labels \(r,y\) complete the original equation exactly when
\[
                            r+s=-i(y+s).
\]
Both halves are copies of the same physical source. The common cap on the two halves may be \(\lfloor B/2\rfloor\). The completed word still pays its exact summed energy, including \(a^2+b^2\). [Fixed antipodal coverage](FIXED_GAUSSIAN_PIVOT.md)

## A one-source loss that covers all completions

Put \(g=-i\), acting on shifted labels \(x=r+s\). Choose a real function \(h\) with \(h(gx)=-h(x)\). Then \(h(-x)=h(x)\). For every exact completion, at least one of its two physical half records has \(h(x)\le0\) at its own shifted label. That record contributes at least one to the nonnegative loss
\[
            L=\sum_{\text{physical half records }u}
                                \bigl(1-h(\sigma(u)+s)\bigr)^2 .
\]
Each physical record is counted with its true multiplicity, including repeated labels. A prefix whose loss is below one can be discarded. Any leaf retained by this test gives an actual half word, which can be used in either arm. If its unshifted key is \(r\), the other key is \(i(r+c)\) when the retained half is on the left, and \(-ir-c\) when it is on the right. Use paid exact named-label lifts at the remaining cap and verify the original word. Thus every genuine completion is covered if all the loss branches and the named calls are paid. Fitting an imperfect \(h\) only changes the price.

In particular, if the prefix loss oracle gives certified intervals of width at most \(1/2\), reject when the upper endpoint is below one. Every retained prefix has actual loss at least \(1/2\), and the losses of distinct prefixes at one depth add. Hence at most \(2L\) prefixes per depth have to be expanded. The priced physical prefixes are \(O(1+nA(1+L))\), where \(A\) bounds the physical alphabet. The number of named partner calls has the same bound, or at most twice the number of retained leaves before reuse. A high loss leaves the original branch unresolved unless a separate price applies.

## Acquire the angular test from exact one-half moments

For a written frequency menu \(T\), use the functions
\[
          \phi_t(x)=\cos(2\pi t x/p)-\cos(2\pi t g x/p),
                \qquad t\in T.
\]
They satisfy the required antisymmetry because \(g^2=-1\) and cosine is even. A rational linear combination therefore works exactly. Fit any such \(h\) to the constant one in physical least squares. The corresponding matrix and response use only one-half Fourier moments at the frequencies appearing in each \(\phi_t\), their pairwise sums and their differences. The fitted coefficients need only be proposed numerically. Round them to written rationals and reprice the resulting true squared loss independently.

For each frequency \(k\), sum the phase \(e_p(k\sum_j \omega^j u_j)\) over the half's ordinary energy tape. A digit \(d\) multiplies the transition by \(e_p(k\omega^j d)\) and consumes \(d^2\) of its physical cap. Cache suffix moments indexed by the remaining energy. Any pinned prefix and any different Gaussian pivot shift multiply the same cached moments by a known phase. Expand \((1-h)^2\) as a single finite cosine sum before pricing the prefixes. There is no full residue or Fourier-frequency array. A fixed physical monomial mark, such as a specified fourth-degree product of digits, only changes the relevant local transition weights. The same tape prices this marked upper loss. A bound on an exact native moment also needs a verified joint partner readout or another bound on the surviving foreign records.

With outward complex ball arithmetic, interval width \(1/2\) costs precision polynomial in the logarithm of the physical population bound, coefficient heights, and the written tape and frequency lengths. One can compute the actual enclosure and raise precision as needed. The phases have modulus one, and the expanded finite cosine coefficients give explicit absolute error bounds before cancellation. A successful proof of small loss prices the search without assumptions on the number of distinct half labels. A uniform bound on such a fitted loss, or a preserving cut from all failed fits, remains open.

There is an intrinsic loss even for unrestricted antisymmetric functions. For a nonzero quarter-turn orbit let \(W_0,W_1\) be the total multiplicities on its two antipodal orientations. Its minimum contribution is \(4W_0W_1/(W_0+W_1)\) when the denominator is positive, by minimizing the two weighted squares in the one value of \(h\). The zero label contributes its whole multiplicity because its \(h\) value is zero. This explains why loss is sensitive to attained collisions even though each moment comes from a single source. Some of these collisions can be too expensive under the original joint budget, which the exact completion checks retain.

## Finite exact checks

The [replay](../code/experiments/quarter_turn_loss_readout.py) tries the input pivot menu from the original LLL cap. It proposes rational coefficients with a numerical least-squares solve. Every pruning decision uses a fresh Arb upper enclosure of the true loss. The named half lifts price actual raw targets by the exact arithmetic-progression tape. The final independent half join audits the returned original minimum.

| Input | Minimum | Physical half leaves read over all pivot arms | Named exact raw targets | Phase transitions |
|---|---:|---:|---:|---:|
| \(n=8,p=113,\omega=35\) | 5 | 36 | 41 | 912 |
| \(n=8,p=337,\omega=191\) | 6 | 95 | 171 | 2,718 |
| \(n=16,p=641,\omega=160\) | 4 | 201 | 131 | 7,084 |

A leaf may occur in several pivot arms. These are charged path, target and tape counts. The previously priced single shared catalogue on some small inputs can be cheaper. The scope here is exact output-sensitive readout from bounded loss and an exact named-lift backend. [Raw-target lift price](RAW_TARGET_DEFICIT_ESCAPE.md) · [Half projection counterpart](GAUSSIAN_HALF_SUPPORT_COUNTS.md)
