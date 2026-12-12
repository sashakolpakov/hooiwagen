# Pricing a supplied two-track residual through a cutoff

The public input consists of a positive rational Gram \(G\) on the written lattice \(\mathbb Z^{2n}\), the residual row as a rank-\(n\) rational matrix \(D:\mathbb Q^{2n}\to\mathbb Q^n\) in written bases, and a positive rational squared cutoff \(T\). A query supplies one exact rational label \(z\in\mathbb Q^n\) in the row's output basis. For the strengthened compiler below, deterministic polynomial-time preprocessing and polynomial-time queries return the unique \(y\in\mathbb Z^{2n}\) with
\[
                 Dy=z,\qquad y^{\mathsf T}Gy\le T,
\]
together with its squared cost, or certify absence. The bit bound includes the size of \(z\) and applies to unsuccessful queries. The graph slope, the source ideal and its coordinate map are unnecessary. Under a change of written lattice basis the caller gives both the Gram and the row in that basis.

## A check on the public data

Clear the row denominator. Compute integer normal forms with transformations for the resulting matrix, obtaining an image-membership and integral-preimage procedure and a basis of the full kernel \(K=\mathbb Z^{2n}\cap\ker D\). Apply exact LLL to this rank-\(n\) basis with Lovász parameter \(3/4\) and size reduction at most \(1/2\), using its rational Gram induced by \(G\). Denote the resulting basis matrix by \(B\) and its Gram–Schmidt vectors by \(b_i^*\). Compute and check
\[
                        \min_i \|b_i^*\|_G^2>4T.                    \tag{1}
\]
This is a sufficient certificate for all labels. If it fails on arbitrary data, preprocessing reports that this test is inconclusive. Store the normal forms, reduced basis, rational Gram–Schmidt coefficients and the \(G\)-orthogonal projection onto the real kernel span,
\[
                  P=B(B^{\mathsf T}GB)^{-1}B^{\mathsf T}G.
\]

For each label \(z\), check that the same denominator clearing gives integral output coordinates and use the stored normal forms to solve \(Dx_0=z\) in integers. Failure certifies an empty fiber. Otherwise apply Babai's nearest-plane algorithm in \(K\) to \(-Px_0\), and denote its output by \(k\). Return \(x_0+k\) and its exact cost if it satisfies both tests in the display above. A failed cost test certifies that the fiber has no integral lift through \(T\).

Indeed if \(x_0+k_*\) is affordable, then \(\|Px_0+k_*\|_G\le\sqrt T\). At the last basis coordinate its deviation from the correct integer is at most \(\sqrt T/\|b_n^*\|_G<1/2\). After rounding and projecting to the preceding basis span the discrepancy only decreases. Induction proves that the algorithm returns \(k_*\). The same argument proves uniqueness. Positive definiteness, integer normal forms, rational Gram–Schmidt, LLL and nearest-plane rounding all admit polynomial bit bounds in the written inputs. One can clear a common denominator in the kernel Gram for LLL and use the original scale to test (1). A rejection reports cost greater than \(T\) or an empty fiber and need not compute the minimum beyond the cutoff. [Earlier use of the LLL and nearest-plane radius](../../../ARCHIMEDEAN_CONDUCTOR_SHEAR.md)

## How the compiler guarantees the certificate

Use the deterministic exact two-track compiler with \(T=A^2B_{\rm src}\). Keep its lower bound on \(\ell\) for the cold embeddings and require the stronger hot-place inequality
\[
                  2^{4\ell}>(2^{n+2}d^2H_0T)^n .
\]
Increasing the original \(\ell\) by \(\lceil n(n+2)/4\rceil\) suffices. The one-place weight retains polynomial bit length. The same Schur-complement proof now places every off-graph integral word strictly above squared cost \(2^{n+2}T\). The residual map on the graph reads \(x\mapsto Fx\), with \(F\ne0\). Hence every nonzero word of the public row kernel is off the graph and \(\lambda_1(K)^2>2^{n+2}T\). A common scale applied to the Gram and cutoff preserves the certificate. [Compiler separation inequality](../../../EXACT_TWO_TRACK_METRIC.md#separate-the-graph-at-one-place) · [Independent exact-ball audit](EXACT_TWO_TRACK_AUDIT.md)

The exact LLL inequalities give \(\|b_{i+1}^*\|_G^2\ge\frac12\|b_i^*\|_G^2\), while \(\|b_1^*\|_G=\|b_1\|_G\ge\lambda_1(K)\). Therefore every squared Gram–Schmidt length exceeds \(2^{-(n-1)}2^{n+2}T=8T\), with slack in (1). The zero label returns the origin.

With a supplied graph and coefficient chart, \(u=Fx\) in the original rational row normalization already determines the sole candidate by division, membership and a cost comparison. The public-data method above certifies the same through-cutoff query from the written Gram and row using standard bounded-distance decoding. It prices a *single supplied label* in the integral fiber. Finding a nonzero label with minimum physical lift cost remains an acquisition problem, even though the whole low ball admits an exact two-track encoding.
