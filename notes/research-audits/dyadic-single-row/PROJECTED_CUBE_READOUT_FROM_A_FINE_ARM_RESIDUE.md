# Classical readout from a fine arm residue in a rational cubic chart

Alexander Kolpakov

Let a lattice \(L\) of ordinary rank \(n\) have a written isometric chart in rational Euclidean coordinates, so that the physical squared grade is the sum of coordinate squares. Project onto \(s\) chosen coordinates, with projection \(p\), and let
\[
 k=\operatorname{rank}(L\cap\ker p),\qquad
 K=\big|(pL+\mathbb Z^s)/\mathbb Z^s\big|.
\]
Given a positive integer \(H\), a source residue \(x_0+HL\), and a rational squared cap \(B\), exact classical minimization through \(B\), including nonzero search and certification of an empty ball, takes
\[
 K(2s+1)^{\lfloor4B/H^2\rfloor}2^{O(k)}\operatorname{poly}(\beta),
\]
where \(\beta\) includes the chart, chosen coordinates, residue, and cap. Dependent projected coordinates may be discarded by rational elimination, keeping \(k\) fixed and decreasing \(K\); thus one may always use \(s=n-k\le n\). This is strict quasipolynomial when \(\log K,k=O(\log^2 n)\) and \(B/H^2=O(\log n)\). The chart can be the written coefficient realization of a fractional cyclotomic ideal with its canonical metric. An arbitrary input Gram requires a supplied or separately acquired isometric chart. The algorithm computes \(K\) and \(k\) from that chart before enumerating.

## The projected search

Hermite and Smith forms on a common denominator give representatives \(\gamma\) for all \(K\) fractional residues of \(pL\). Every feasible normalized projection \(p(x/H)\) lies in one of the shifted grids \(p(x_0/H)+\gamma+\mathbb Z^s\). For each grid take its point \(u\) nearest zero by coordinate rounding with a fixed rule at half-integers. If any point \(v\) in that grid has \(\|v\|^2\le B/H^2\), then
\[
 v-u\in\mathbb Z^s,\qquad \|v-u\|\le2\sqrt B/H .
\]
In particular \(\|v-u\|_1\le\|v-u\|^2\le4B/H^2\). Every correction therefore occurs among sums of at most \(\lfloor4B/H^2\rfloor\) signed coordinate vectors. Enumerating sequences of that length, allowing a zero step, gives the displayed bound. For zero budget only the zero correction is tested.

For each resulting \(v\) through the projected cap, solve \(x\in x_0+HL,\ p(x)=Hv\) by integer normal form. In an attained fiber all variation is in \(H(L\cap\ker p)\). Exact ordinary affine CVP there yields its cheapest point in the original metric. If physical zero must be excluded and is returned, the fiber is the kernel lattice itself; take its shortest nonzero word by ordinary SVP, or discard it when \(k=0\). Compare all returned words to the full cap. All exact searches have dimension at most \(k\). Integer coordinates, normal forms, squared distances and output witnesses use polynomially many original bits; the numerical loop over the correction budget is charged in the running time. [Exact Euclidean CVP and SVP](https://doi.org/10.1137/100811970)

## Applying a supplied fine arm address

For the one-arm bank \(S_j=2/(1-\zeta^j)\), let an attained arm residue be \(y_0+hL\) for even \(h\), and put \(H=h/2\). If it contains a useful arm, \(y_0\) lies in \((1-\zeta)^{n_0-1}L\), where \(n_0\) is the field degree. This condition is testable by HNF and guarantees all \(x_j=(1-\zeta^j)y_0/2\) are integral source words for odd \(j\). For a correct phase, a shortest word belongs to
\[
 x_j+H(1-\zeta^j)L\ \subseteq\ x_j+HL .
\]
Price the larger coset for each phase with nonzero required. A cap containing the true shortest grade \(E\) guarantees the least returned word has grade \(E\) on a supplied successful residue. The phase factor is at most \(n_0\). A threshold run at \(B=E\), or a proved cap \(B\) comparable to \(E\), costs the displayed bound with that actual \(B\). If only the residue is supplied, search with integer squared caps \(1,2,4,\dots\) after clearing a known grade denominator, stopping at the first successful nonzero word *across all phases*. Any found word at an earlier cap would itself be a shorter source word. At the stopping cap take the cheapest among all phases; the final cap is less than \(2E\) on the original integral grade grid, with equality harmless for the cost bound. For general rational grades start at the reciprocal of the grade denominator in physical units.

This permits \(H\) of order \(\sqrt{E/\log n}\) on a chart passing the measured test, even when the physical arm ball has many cheaper words in the disclosed address. For \(I=P/\bar P\) at an odd completely split degree-one prime over a rational prime \(p_0\), the full coefficient denominator group has size at most \(p_0\), since \(I\subseteq\bar P^{-1}\). Every coordinate projection has at most that many fractional residues. A numerical quasipolynomial bound on \(p_0\) therefore suffices for this part of the price. The search assumes a successful arm residue unless the independent homogeneous criterion below applies. [The arm inverse](ONE_ARM_DIFFERENCES_AT_A_SHORT_BINARY_ADDRESS.md) · [Cheaper words in fine residues](SHORTER_WORDS_IN_EVERY_FINE_RESIDUE_OF_A_USEFUL_ARM.md) · [A degree-256 example](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

## A homogeneous search without a supplied residue

Suppose now that \(L=L^\#\), with duality taken inside its real span \(W\) in the written rational cubic chart. Among the selected coordinates choose \(s_0=n-k\) functionals whose restrictions to \(W\) are independent. Each \(l\)-site indicator on these coordinates induces a character \(\gamma\mapsto\langle z,\gamma\rangle\bmod1\) on the \(K\)-element projected denominator group, by padding the indicator with zeros. If \(\binom{s_0}{l}>K\), two different indicators induce the same character. Their difference \(z\), padded to the full cubic ambient, pairs integrally with every word of \(L\). Its orthogonal projection onto \(W\) is nonzero by independence and lies in \(L^\#=L\). Its squared grade is at most \(\|z\|^2\le2l\). This supplies the cap \(B=2l\) from the chart alone. An explicit witness is optional and can be found by enumerating and hashing the indicators, then applying the rational orthogonal projector.

Set \(H=1,x_0=0\) and use the projected search with physical zero excluded. If \(k,\log K=O(\log^2 n)\), then for sufficiently large \(n\) some \(l=O(\log n)\) works by \(\binom{s_0}{l}\ge(s_0/l)^l\). Find the least passing \(l\) by exact binomial comparisons. The whole original shortest-vector search, with no address and no incumbent, now costs deterministic \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). Finite small dimensions may be solved directly. The argument works whether or not the cyclotomic mark permutes the chart axes. Conversely, \(\mu(L)>2l\) forces \(K\ge\binom{n-k}{l}\) in every such chart. In particular, the growing-minimum window examples with \(\mu\gg\log n\) cannot satisfy the small-index and small-kernel bounds simultaneously, even after choosing a different rational cubic embedding.

In the standard cyclotomic coefficient chart the mark signed-permutes the axes transitively. If \(G=(L+\mathbb Z^n)/\mathbb Z^n\), a uniform member has entropy \(\log|G|\); every rotation of the \(s\) selected coordinates has entropy \(\log K\). Each coordinate occurs exactly \(s\) times among the \(n\) rotated sets. The entropy chain rule (Shearer's inequality) gives \(|G|\le K^{n/s}\) for \(s>0\). Thus when \(s=n-O(\log^2 n)\), the small projected index here also gives small full index in this particular chart. For a self-dual lattice the latter is also \([\mathbb Z^n:L\cap\mathbb Z^n]\) by determinant comparison. One can enumerate the full fractional classes and use a finite-group dynamic program on integral coordinate increments with this many syndrome states. Consequently the projected theorem in these transitive coordinates is compatible with the existing small-index regime. A supplied rational cubic chart can instead have a mark which mixes its coordinates. [Earlier finite quotient and packet prices](THETA_FORWARD_ON_PRIME_MODIFICATIONS_OF_SMALL_PACKETS.md)
