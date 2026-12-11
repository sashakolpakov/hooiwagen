# Recovering a unary word from powered partial frame labels

Fix a unary fractional ideal \(I\) of the dyadic cyclotomic field \(K\) of degree \(n\), with physical metric \(q(x)=\operatorname{av}_\sigma\sigma(\alpha)|\sigma x|^2\) and squared determinant scale \(g=(NI)^{2/n}(N\alpha)^{1/n}\). The [flat cyclic frames](A_COMPACT_CYCLIC_COFACTOR_FROM_A_FLAT_RANDOM_PENCIL.md) give \(F_i\in I\), \(A_i=(F_i)I^{-1}\), and an additive label \(\lambda_i:I/F_iR\longrightarrow\mathbb Z/Q_i\) with \(Q_i=N A_i\). Fix \(h\ge1\). For divisors \(d_i\mid Q_i\) suppose the *actual values* \(\lambda_i(x)^h\bmod d_i\) are given for one unknown \(x\) of grade at most a given rational \(R_0^2\). We use integer normal forms, fixed-native-rank quantum processing and field factorization to recover a list containing every matching \(x\) under the inequalities below. In particular, independent signs in the local square roots do not multiply the cost.

## The affine data after taking powers

Lift \(1\) under \(\lambda_i\) to \(w_i\in I\). Set \(B_i=A_i+d_iR\). The kernel of the partial label is \(B_i I\), since it is the inverse image of the multiples of \(d_i\) in the cyclic quotient. Also \(N B_i=d_i\). Writing \(t_i=\lambda_i(x)\) gives \(x\equiv t_iw_i\bmod B_i I\), hence
\[
                 x^h\equiv (t_i^h)w_i^h\bmod B_i I^h .
\]
Intersect these affine lattices inside \(I^h\) by HNF. If nonempty they give \(x^h\equiv a\bmod BI^h\), \(a\in I^h\), \(B=\bigcap_iB_i\). Valuations of \(B\) are maxima. For the [common pencil](A_COMMON_PENCIL_OF_COPRIME_CYCLIC_FRAMES_COVERS_EVERY_UNARY_FIRST.md) the ideals divide pairwise coprime cofactors and \(N B=\prod_i d_i\), even if their rational norms have primes in common. All operations here avoid factoring those norms.

For \(h=1\) the unary affine list theorem at parameter three directly recovers \(x\) when \((NB)^{1/n}\sqrt g\ge3R_0\). Indeed \(BI\) is semistable under its irreducible scalar rotation and its least length slope is its normalized determinant \((NB)^{1/n}\sqrt g\). An affine ball of one third this scale contains at most one word. More generally apply the same theorem to the powered coset in metric \(\alpha^h\). Conjugate pairing gives \(q_{\alpha^h}(x^h)\le(n/2)^{h-1}R_0^{2h}\), so the sufficient test is
\[
           (NB)^{1/n}\ge3(n/2)^{(h-1)/2}(R_0/\sqrt g)^h .
\]
Recover all \(h\)-th roots of the returned value in \(K\) and check the original data. [Affine decoder and unary determinant scale](LOWER_FIELD_NORMALIZATION_FOR_A_FIRST_DIRECTION.md)

## A stronger polynomial interpolation test

Fix \(l\ge2\) and \(m=hl-1\). There is a list of at most \(m\) words whenever
\[
       (NB)^{1/n}>\left(2R_0/\sqrt g\right)^{(hl-1)/(l-1)} .
\]
For example for squared values at the universal unary cap \(R_0^2=ng\), with algebraic bounds approximated by rationals if necessary, this requires only \((NB)^{1/n}>(2\sqrt n)^{2+1/(l-1)}\). Both \(h,l\) are fixed for the strict quasipolynomial quantum guarantee. The underlying method is the existing polynomial-module residue interpolation and first-filtration evaluation lemma; this specialization uses the given Kummer polynomial and a complex monomial evaluation bound. [Polynomial-module interpolation and antecedents](LOCAL_HERMITE_CAPACITY_AUDIT.md) · [First-term evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

On \(M_0=\bigoplus_{j=0}^m I^{-j}T^j\) use the local Hermitian metric on raw monomial coefficients
\[
       H_\sigma(c)=\sum_{j=0}^m \binom mj^{-1}
                           (R_0^2/\sigma\alpha)^j|\sigma c_j|^2 .
\]
Use normalized trace for its rational marked Gram. For a candidate \(x\), the evaluation norm at \(\sigma\) is \((1+\sigma(\alpha)|\sigma x|^2/R_0^2)^{m/2}\); its geometric mean is at most \(2^{m/2}\) by AM–GM. Here \(R_0>0\); zero radius requires only testing zero. Each coefficient ideal has length scale \((R_0/\sqrt g)^j\binom mj^{-1/2}\), so \(\operatorname{nd}(M_0)\le(R_0/\sqrt g)^{m/2}\).

Let \(E_j=T^{j\bmod h}(T^h-a)^{\lfloor j/h\rfloor}\). The monic triangular transformation \(T^j\to E_j\) preserves the full lattice when coefficient \(j\) lies in \(I^{-j}\): every term lowering degree by \(hv\) multiplies by an integral binomial and \(a^v\in I^{hv}\), and triangular inversion has the same containment. Compute the actual coefficient module
\[
          M=\bigoplus_{j=0}^m I^{-j}B^{\,l-\lfloor j/h\rfloor}E_j .
\]
It has ordinary index \((NB)^{h l(l+1)/2}\) in \(M_0\). At each eligible \(x\), its evaluation lies in \(B^l\). Let \(W\) be the first canonical filtration term of \(M\) in the raw metric. Its scale is at most \(\operatorname{nd}(M_0)(NB)^{(l+1)/(2n)}\). If evaluation on \(W\) is nonzero, its image is an ideal in \(B^l\) and has ordinary length scale at least \((NB)^{l/n}\). The saturated evaluation-kernel quotient of the semistable \(W\) has length scale at most that of \(W\), since its kernel has scale at least that of \(W\) when nonzero. On this quotient of native rank one the geometric mean of the local evaluation norms bounds the increase in scale. Thus
\[
        (NB)^{l/n}\le 2^{m/2}(R_0/\sqrt g)^{m/2}
                                  (NB)^{(l+1)/(2n)},
\]
contradicting the strict test. Consequently every polynomial in the same acquired \(W\) vanishes on all eligible words. Factor one nonzero polynomial, test all field roots against the original congruences, membership and exact grade, and keep the least nonzero verified grade if requested. At fixed \(h,l\), the filtration has fixed native rank \(hl\), the ideals and rational Grams have polynomial written height, and field factorization is polynomial in the written size. For \(h\ge2\) one also has an information-only uniqueness test: if \(x,y\) are eligible then \(x^h-y^h\in BI^h\). At every site \(|z^h-w^h|\le(|z|^2+|w|^2)^{h/2}\). Multiplication across places and AM–GM force \(x^h=y^h\) whenever \((NB)^{1/n}>(2R_0^2/g)^{h/2}\). This last inequality alone is not a decoding algorithm.

The required powered values are data. For a supplied joint menu of \(H\) compatible tuples, try \(H\) cosets. In particular the cost is the actual product of independent menu sizes unless the joint list has its own construction. Over pairwise coprime \(B_i\) the unrestricted map \(I\to\bigoplus_i I/B_iI\) is onto by ideal CRT, so every attainable powered component can occur simultaneously with every attainable component at the other sites. At overlapping sites the changes of frame are known changes of local generator and the precisions combine only to their maximum. None of this guarantees an occupied tuple from the physical cap. [All-source projective incidence and reading costs](PROJECTIVE_LABEL_MENUS_AND_SHORT_READINGS_ACROSS_CYCLIC_FRAMES.md)
