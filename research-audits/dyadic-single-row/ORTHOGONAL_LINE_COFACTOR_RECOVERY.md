# Recovering orthogonal half-field lines from a cofactor

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(F=\mathbb Q(\zeta^2)\), \(R=O_K\), and \(\tau(\zeta)=-\zeta\). Give a fractional \(R\)-ideal \(I\) the squared norm \(q_\alpha(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\) with totally positive \(\alpha\in K^+\). Assume the physical lattice is self-dual, equivalently \(\alpha I\bar I=R\) in the coefficient normalization. The input includes a named integral ideal \(D\) and a rational excess bound \(T\ge1\). For every fixed \(c\), if \(\log(2T)\le c\log^2(2n)\), the following bounded-error quantum algorithm lists **all** \(F\)-lines with cofactor \(D\) and physical glue index at most \(T N_KD\), in \(2^{O_c(\log^2(2n))}\operatorname{poly}(\beta)\) bit operations. Here \(\beta\) includes the written bits of the ideal and the metric. The numerical size of \(N_KD\) may exceed this running time. An explicit ideal chart suffices, or one may first recover the chart and form from the written Gram and mark and express the supplied ideal in this chart. [Gram-to-ideal conversion](../../SLOPE_IDEAL_DESCENT.md)

## The exact excess

For \(U=uF\) put \(B=(u^{-1}I)\cap F\), \(S=I\cap U=uB\), and define the integral cofactor
\[
 D_U=(u)(BR)I^{-1}.
\]
Replacing \(u\) by \(uf\), \(f\in F^\times\), leaves \(D_U\) unchanged. Write \(h=\alpha u\bar u\) and \(Z=h/\tau h\). The physical orthogonal complement is an \(F\)-line by nondegeneracy of the relative Hermitian trace. Since \(S\) is primitive and \(I\) self-dual, \(\pi_U I=S^\#\). Therefore
\[
 \Delta(U)=[I:S\oplus(I\cap U^\perp)]=\operatorname{covol}(S)^2
     =(N_F B)^2 N_F\big((h+\tau h)/2\big).
\]
The standard coefficient lattice \(O_F\) has covolume one for the normalized trace form. Multiplying the form by the positive relative trace factor contributes its field norm to the Gram determinant. Also \(N_K I\sqrt{N_K\alpha}=1\). For each embedding \(\gamma:F\hookrightarrow\mathbb C\), choose either extension \(\sigma\) to \(K\) and put \(\ell_\gamma=\tfrac12\log \sigma(Z)\). Changing extensions changes its sign. Dividing the determinant by \(N_KD_U\) gives the exact formula
\[
     C(U):=\frac{\Delta(U)}{N_KD_U}
       =\prod_{\gamma:F\hookrightarrow\mathbb C}\cosh \ell_\gamma .
\]
The product of the embeddingwise positive square roots of \(h\tau h\) over \(F\) is \(\sqrt{N_K\alpha}\,|N_Ku|\). Both embeddings in each complex conjugate pair are counted. The ratio \(Z\) and the excess depend only on the line.

The arithmetic input to the decoder is the fractional ideal
\[
     J=(I/\tau I)(D/\tau D).
\]
On a requested line, \(J=(u/\tau u)R\) because \(BR\) is extended from \(F\). Hence \(Z\) generates the known fractional ideal \(H=(\alpha/\tau\alpha)J\bar J\), of absolute norm one. The earlier slope decoder recovers the associated lines if a center near \(Z\) is supplied. We construct a list of centers from \(T\) alone. Previous searches charging the full index may acquire the cofactor when that index is small. [Slope-ideal decoder](../../SLOPE_IDEAL_DESCENT.md#the-relative-ratio-in-coefficient-space) · [Acquisition by full gluing index](../../BLIND_SMALL_GLUE_FRAMES.md)

## A priced list of centers

Use \(K_0=\lceil\log_2(2T)\rceil\) and choose representatives for the \(n/4\) orbits of embeddings under conjugation and \(\tau\). For large \(n\), call a representative exceptional if \(|\ell|>(\log n)/16\). Since \(\sum_\gamma\log\cosh\ell_\gamma\le\log T\), the number of exceptional representatives is \(O(1+K_0/\log(2n))\), by \(\log\cosh x\ge |x|-\log 2\). Every \(|\ell|\) is at most \(\log(2T)\).

Enumerate all subsets up to this bound. On each selected representative predict \(Z_\sigma\) by an integer power of \(17/16\) with exponent of absolute value \(O(K_0)\). Use the inverse prediction on its \(\tau\)-partner, the same predictions on the complex-conjugate embeddings, and one elsewhere. At the correct trial the predicted value differs from each exceptional value by a factor at most \(17/16\). There are
\[
       \big(C n(1+K_0)\big)^{O(1+K_0/\log(2n))}
\]
trials for large \(n\). One can use subset bound \(\min(n/4,\lceil64K_0/\log_2 n\rceil+1)\) for \(n\ge 2^{32}\), and exponent bound \(32K_0\).

Realize a trial by a totally positive \(s=a/\tau a\) with \(a\in K^+\), so \(s\tau s=1\) exactly. At one extension in each selected pair prescribe the chosen power for \(a\), and prescribe one at the other extension. Elsewhere prescribe one, respecting complex conjugation. Invert the power-basis embedding transform, round the coefficients to dyadic rationals, and take the conjugation average. The normalized inverse transform is a Fourier matrix with entries of magnitude \(1/n\). Absolute coefficient errors at most \(\delta/n\) give embedding errors at most \(\delta\). Each prescribed entry is between \(e^{-O(K_0)}\) and \(e^{O(K_0)}\). Thus \(O(K_0+\log(2n))\) bits of absolute precision, with sufficient guard bits for the phase approximations and sums, give relative embedding error at most \(1/(100n)\) and preserve positivity. The rational field operations computing \(s\), \(H/s\), and their bases have polynomial bit cost.

At the correct trial the normalized coefficient norm satisfies \(\|Z/s-1\|_c<1/2\), where \(\|v\|_c^2=n^{-1}\sum_\sigma|\sigma v|^2\). At selected slots the relative error after rounding is below \(1/8\). For \(|\ell|\le1\) we have \(|e^{2\ell}-1|\le2e^2|\ell|\) and \(\ell^2\le4\log\cosh\ell\). Their total squared deviation from one over all \(K\)-embeddings is \(O(K_0)\). There are \(O(K_0)\) remaining unselected slots with \(1<|\ell|\le(\log n)/16\), and each squared deviation is \(O(n^{1/4})\). The contribution of all unselected slots to the normalized squared error after rounding is \(O(K_0 n^{-3/4}+n^{-2})\), tending to zero at the stated budget. For an effective fallback, enumerate exponents on all representatives whenever \(n<2^{32}\) or \(10^5(K_0+1)n^{-3/4}>1/16\). The preceding elementary bounds are smaller than this conservative error test. For each fixed \(c\) only boundedly many degrees use the fallback.

## Recovering and checking the lines

For each \(s\), use the released list decoder on the canonical coefficient ideal \(H/s\) at center one, with any fixed radius strictly between \(1/2\) and one. Its minimum normalized determinant is one by irreducibility of the scalar mark and its covolume one. Thus a correct trial lists \(Z/s\). Multiply returned values by \(s\) and test total positivity, \(Z\tau Z=1\), and \((Z)=H\) exactly. For each retained value set \(b=(\tau\alpha/\alpha)Z\) and use the deterministic prescribed-generator algorithm on \((J,b)\) to find \(k\) satisfying \((k)=J\) and \(k\bar k=b\), if one exists. All generators with that same absolute square differ by roots of unity. Try the \(2n\) root multiples and keep those with \(k\tau k=1\). [Released list-decoding theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Lenstra–Silverberg prescribed generators](https://arxiv.org/abs/1706.07373)

For the true slope \(k=u/\tau u\), the kernel of \(x\mapsto x-k\tau x\) is precisely \(uF\). Compute each kernel and its saturated intersection with \(I\) by rational and integer linear algebra. Check \(D_U=D\) and \(\Delta(U)\le T N_KD\) from the cofactor and the integer gluing index, and deduplicate equal spans. These final comparisons are exact and discard spurious lines and rounding ties. Budget the decoder's failure probability across all trials. At \(K_0=O_c(\log^2(2n))\) their number and each decoding cost are \(2^{O_c(\log^2(2n))}\operatorname{poly}(\beta)\). Optimizing on a returned line uses its actual restricted metric and requires a separate degree-\(n/2\) homogeneous SVP call. The cofactor of a winning line must still be acquired. On typical canonical classes even a shortest word's line can have \(\log C(U)=\Omega(n)\). [Spread on conjugate pairs](TYPICAL_PROFILE_SPREAD.md#separated-pairs-and-the-geometric-mean)
