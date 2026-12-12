# A fixed-rank cyclotomic target for the pure right order

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge4\) a power of two, \(F=K^+\), \(d=[F:\mathbb Q]=n/2\), \(R=O_K\), \(D=O_F\). Write \(\operatorname{av}\) for normalized field trace. Suppose \(L\) is a marked free binary even unimodular input of the right-order theorem. Write \(J\) for the action of \(\zeta\), \(S\) for its conjugate-linear quaternionic isometry and \(\mathcal E\) for the integral operators commuting with \(J,S\). Its rational algebra is a totally definite quaternion algebra over \(F\), split at every finite place. The order \(\mathcal E\) is maximal and quaternion conjugation is adjunction for the input metric. Put \(M=\mathcal E^-=\ker\operatorname{trd}\), \(Q(T)=\operatorname{av}_F\operatorname{nrd}(T)\). Reduced norms take values in \(D\); their averages are integers because normalized trace on the dyadic power basis picks out the integral constant coefficient. The bilinear polarization of \(Q\) may have half-integral entries. [Maximality theorem](../../PROJECTIVE_RIGHT_ORDER_DESCENT.md#even-unimodular-inputs-give-maximal-ideals) · [Strengthened family hypotheses and pure minima](../sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md)

## Construction from the supplied Gram and scalar

Construct the ordinary lattice, scalar mark and squared metric
\[
 Z=\{X\in\operatorname{End}_{\mathbb Z}L:XJ=JX,\ \operatorname{tr}_K X=0\},
 \qquad J_ZX=JX,\qquad
 H(X)=\frac1n\operatorname{Tr}_{\mathbb Q}(X^\dagger X).
\]
Here \(\operatorname{tr}_K\) is the matrix trace on the two-dimensional \(K\)-space. Its vanishing is equivalent to \(\operatorname{Tr}_{\mathbb Q}(J^jX)=0\) for \(0\le j<n\), by nondegeneracy of the field trace. Saturated integer kernels, the input Gram for the adjoint and matrix multiplication compute the marked Gram in deterministic polynomial time in the written input size. \(J_Z\) is an isometry with \(J_Z^n=-I\). The encoder needs neither a basis over \(R\), a chosen \(S\), nor the hidden right CM action. Trace-zero endomorphisms already occur in the earlier frame algorithm. [Earlier determinant estimate](../../QUADRATIC_FRAME_ACQUISITION.md#the-determinant-estimate-in-trace-zero)

In fact \(R\otimes_D\mathcal E=\operatorname{End}_R(L)\). Rationally this identifies the quaternion algebra after extending its center with the split two-by-two matrix algebra. Integrally it is an inclusion of orders. At each finite prime the left side is maximal since base change of a full matrix order over a local DVR is a full matrix order, including at the dyadic ramified prime. This forces equality. Reduced trace becomes matrix trace, and flat base change of the kernel gives \(Z=R\otimes_D M\). It is free of rank three over the original \(R\) because \(L\) is free and traceless two-by-two matrices have the usual free basis. The dimension over \(\mathbb Z\) is \(3n\).

On this tensor \(c(X)=SXS^{-1}\) is scalar conjugation. Its integral fixed lattice is exactly \(M\). Indeed \(R=D\oplus\zeta D\), so \(X=A+\zeta B\), \(A,B\in M\), is fixed only when \((\zeta-\bar\zeta)B=0\). The conjugate-linear involution on \(Z\) is also **\(c(X)=-X^\dagger\)**, since both maps agree on \(M\).

## The minimum gap and the square-root certificate

The unscaled extension \(q=H/2\) restricts to \(Q\) on \(M\). For \(X\ne0\) the two operators \(U=X+c(X)\), \(V=(X-c(X))/i\), with the public scalar \(i=\zeta^{n/2}\), are integral and fixed. The parallelogram law gives \(Q(U)+Q(V)=4q(X)\). If both are nonzero one costs at most \(2q(X)\). If one vanishes, \(X\) or \(X/i\) already belongs to \(M\) with energy \(q(X)\). Hence
\[
 \mu(M,Q)\le\mu(Z,H)\le2\mu(M,Q).
\]
The argument for \(q\) applies to the Hermitian extension of any positive \(D\)-quadratic module. It bounds the energy of an extracted witness. The degree-four replay has 120 words at \(H=2\) and \(\mu(M,Q)=1\); the nonzero raw projections cost two or four. In that degree division by \(\sqrt2\) and the treatment of the vanishing case recover a real shortest vector from each. This last identity uses the degree-four scalar and does not enter the general bound. [Frozen replay and extraction details](complexification/RESULTS.md)

On the strengthened modulus-six family \(M\) has squared minimum 9, attained by the two hidden right endomorphisms \(\pm3i\); in particular \(Z\) has words of \(H=18\). On the strengthened modulus-22 family \(M\) has minimum 121, so every nonzero extended word has \(H\ge122\) by evenness proved below. A decision at cap 18 distinguishes the two, as would a length-approximation search oracle with factor strictly less than \(\sqrt{122/18}\).

There is also an exact certificate in the raw input matrices. The conditions \(X\in Z\), \(X^2=-9I\), \(H(X)\le18\) hold exactly for \(X\in M\) squaring to \(-9I\). Indeed tracelessness and the square imply \(\det_KX=9\). At each complex embedding the squared singular values for the given Hermitian metric have product 81, hence sum at least 18. Equality of the average forces \(X^\dagger X=9I\) everywhere. Consequently \(X^\dagger=-X\) and \(c(X)=X\). Conversely every genuine solution attains equality. A complete cap-18 list therefore recovers the true pair by direct matrix multiplication and its eigenspaces recover the original track lines. The approximation result gives only a family decision. Neither oracle has been priced here. Even the complete integral cap-18 ball has polynomial output size: the squared distances between distinct words are even integers through 72, so \(\prod_{j=1}^{36}(\|v-X\|^2-2j)\), one polynomial per word \(X\), are linearly independent by evaluation at those words. This bound counts answers rather than finding them.

## Determinants of the real and extended forms

The \(H\)-Gram is integral because unimodularity of \(L\) preserves integrality under adjunction and the normalized field trace of a matrix trace in \(R\) is integral. It is even. For \(X=A+\zeta B\), the field-valued squared Hermitian norm is
\[
2\operatorname{nrd}(A)+2\operatorname{nrd}(B)
+(\zeta+\bar\zeta)\big(\operatorname{nrd}(A+B)-\operatorname{nrd}(A)-\operatorname{nrd}(B)\big).
\]
The parenthesis belongs to \(D\). For every \(u\in D\), the two terms in \(\operatorname{av}_K((\zeta+\bar\zeta)u)\) have equal integral averages, proving parity.

In an \(R\)-basis of \(L\), the \(R\)-bilinear matrix trace \(\operatorname{tr}_K(XY)\) on traceless matrices, in the basis \(\operatorname{diag}(1,-1),E_{12},E_{21}\), is \(\langle2\rangle\) plus a unimodular hyperbolic plane. The normalized field trace pairing on \(R\) is unimodular since its power-basis matrix is a signed permutation. Thus the ordinary bilinear trace pairing on \(Z\) has cokernel \(R/2R\). Applying the integral additive automorphism \(X\mapsto X^\dagger\) in the first argument gives the positive \(H\)-Gram with the same cokernel. Consequently
\[
 \det(Z,H)=2^n,\qquad \det(Z,q)=2^{-2n},\qquad
 \det(Z,H)^{1/(3n)}=2^{1/3}.
\]
The last expression is the squared covolume scale. The earlier trace-ball algorithm requires ring rank one, and target energy 18 is well above \(1.74\cdot2^{1/3}\) in any case. Retaining the whole endomorphism algebra adds the central identity of squared norm two, orthogonal to our trace-zero space. Locating that direction leaves the rank-three problem. [Rank-one trace criterion](../../TRACE_BOUND_EXACT_SVP.md)

For the real \(Q\)-Gram each finite local model is the traceless matrix lattice \(\left(\begin{smallmatrix}a&b\\c&-a\end{smallmatrix}\right)\). Its reduced norm is \(-a^2-bc\), whose polarized determinant is \(1/4\) up to a local unit. Trace restriction on a projective rank-three \(D\)-lattice multiplies the ideal norm of the relative determinant by \(\operatorname{disc}(F)^3\), as follows from the field trace matrix in a fractional ideal pseudo-basis. Normalizing the trace divides by \(d^{3d}\). In the dyadic tower \(|\operatorname{disc}K|=n^n\) from \(X^n+1\). The relative discriminant is generated by \((\zeta-\bar\zeta)^2\) and has absolute norm 4, since \(R=D[\zeta]\) and \(N_K(1-\zeta^2)=4\). Thus \(\operatorname{disc}F=n^d/2\) and
\[
 \det(M,Q)=4^{-d}(n^d/2)^3/d^{3d}=2^{d-3}.
\]
For \(n=4\) the real Gram determinant is \(1/2\) and the rank-12 doubled extension has determinant 16. The replay verifies both normalizations in a supplied small maximal order. An independent root replay verified all frozen hashes and reproduced every non-time result, including the zero first-shell hits of the raw projections. The hidden large-degree six and 22 models remain without a quasipolynomial short-word acquisition algorithm. [Exact small-degree matrices](../../../code/research-audits/cm-packet-audit/complexification/results.json) · [Independent verification](../../../code/research-audits/cm-packet-audit/complexification/root-verification.json)
