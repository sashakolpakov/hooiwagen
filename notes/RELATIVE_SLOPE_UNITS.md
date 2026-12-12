# Two residue classes for a prescribed slope ideal

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(\sigma(\zeta)=-\zeta\), \(F=K^\sigma\), \(M=K^+\), \(G=F^+\), and \(d=[G:\mathbb Q]=n/4\). Put \(\theta=\zeta+\zeta^{-1}\). For a rank-one input of positive invariant weight \(\alpha\in M\), a vector \(v\) determines \(k=v/\sigma v\), \(J=(k)\), and
\[
        Z=(\alpha/\sigma\alpha)k\bar k,\qquad
        D=(\alpha/\sigma\alpha)J\bar J .
\]
Given \(J\), two fixed-rank decoding calls cover every such \(Z\) within coefficient distance \(4\cdot 2^{2/n}/\gamma\) of a supplied rational center, for any fixed \(\gamma>1\). The ideal acquisition and distance hypotheses still enter the shortest-vector reduction. [Slope-ideal reduction](SLOPE_IDEAL_DESCENT.md)

## The two shifts and their computation

Check \(J\sigma J=R\). Compute a compact principal generator \(b\), then solve \(u\sigma u=(b\sigma b)^{-1}\) in \(R^\times\). Full ordinary unit bases of \(K,F\) give an integer norm matrix, including the finite root-of-unity coordinate. Smith form returns a correcting \(u\) or detects an empty fiber. Failure of principality also gives an empty fiber. These steps use the unconditional quantum ordinary-unit and principal-ideal algorithms. Put \(k_0=bu\) and \(Z_0=(\alpha/\sigma\alpha)k_0\bar k_0\). [Biasse–Song, Theorem 1 and Section 8.3](https://arxiv.org/pdf/2510.02280) · [Computing compact unit coordinates](IDEAL_CLASS_WINDOWS.md)

Every unit \(w\in R^\times\) is \(\zeta^j e\) for a real unit \(e\). Indeed, \(w/\bar w\) is a root of unity. An odd exponent in this root would, after a root rotation, place a unit in \((1+\zeta)M\), whose elements have odd valuation at the dyadic prime of \(K\). For \(w=k/k_0\), the identity \(w\sigma w=1\) forces its root factor to be one of \(\pm1,\pm i\), since \((-1)^j\zeta^{2j}N_{M/G}(e)\) is one. Hence \(Z/Z_0=e^2\) with \(N_{M/G}e=\pm1\). The real unit \(c=i(\zeta+1)/(\zeta-1)\) has norm \(-1\).

For \(N_{M/G}e=1\), write \(e=a+\theta b'\) in \(O_M=O_G\oplus\theta O_G\). Then \((a-1)(a+1)=\theta^2(b')^2\), where \(\theta^2\) generates the dyadic prime of \(G\) and \(v_G(2)=d\). For \(e\ne\pm1\), a valuation \(v_G(a-1)<d\) would give \(v_G(a+1)=v_G(a-1)\), contradicting the odd valuation on the right. Thus both valuations are at least \(d\) and their sum at least \(2d+1\). It follows that \(b'\in2O_G\) and \(e=1+2x\) for \(x\in O_M\). The residue field at \(\theta\) is \(\mathbb F_2\), so \(e^2-1=4x(x+1)\in4\theta O_M\). The same congruence holds for \(e=\pm1\). For norm \(-1\) apply it to \(e/c\). We obtain the two affine lattices
\[
                    Z_0+4\theta D,\qquad c^2 Z_0+4\theta D .
\]

Only residues of the compact shifts are needed. At the unique dyadic prime, \(v(J)=v(D)=0\) by the norm-one identities. Write every explicit factor in a compact product as \((1-\zeta)^a\) times a dyadic unit. The exponents of \(1-\zeta\) cancel for each shift. The remaining factors have odd coefficient denominators and are invertible modulo \(8R\), so binary modular powering computes each shift there in polynomial time. A basis matrix of \(D\) is invertible over \(\mathbb Z_{(2)}\). Reduce it modulo eight, solve for the shift's basis coefficients modulo eight, and take small integral lifts. They give the correct coset because \(8D\subset4\theta D\).

The coefficient norm is \(\|x\|_c^2=n^{-1}\operatorname{Tr}(x\bar x)\). Here \(D\) has covolume one and \(|N_K\theta|=4\), so \(4\theta D\) has normalized determinant \(4\cdot 2^{2/n}\). Its minimum normalized subdeterminant is the same by irreducibility of the scalar isometry. Apply the radius decoder to each translated center and verify \(Z\), the prescribed absolute square and the recovered \(F\)-line exactly. The two residues are distinct since \(c^2-1=-2\zeta\theta/(\zeta-1)^2\) has dyadic \(K\)-valuation \(n\). Both occur for slope units, using \(1\) and \(ic\). In the norm-\(+1\) branch \(e=(1+\theta)/(1-\theta)\) is a unit, since the minimal polynomial \(2T_{2d}(X/2)\) of \(\theta\) takes unit values at \(\pm1\). Its difference \(e^2-1=4\theta/(1-\theta)^2\) generates exactly \(4\theta O_M\). This proves sharpness of the common congruence for that branch. [Published decoding radius](PUBLISHED_BOUNDARY.md)

## Limits of individual annihilators and dyadic selection

Let \(g(\zeta)=\zeta^5\). On the real anti-invariant log space \(g^d=-1\). Let \(\Lambda\) be the full unit log lattice intersected with this space and \(\Lambda_c\) the circular unit log lattice intersected with it. They are rank-one projectives over the Dedekind ring \(A=\mathbb Z[X]/(X^d+1)\). The index \(k_c=[\Lambda:\Lambda_c]\) is odd because the quotient embeds in the ordinary full-to-circular quotient of odd order in this tower. Identifying both lattices with fractional ideals, set \(\mathfrak a=\Lambda_c\Lambda^{-1}\). The quotient \(\Lambda/\Lambda_c\) is invertible over the finite ring \(A/\mathfrak a\), hence free of rank one there by decomposition into local rings. An individual unit class therefore has annihilator exactly \(\mathfrak a\). It occurs in the image of \((1-\sigma)\ell(R^\times)\) modulo \(\Lambda_c\), since this image contains all doubles. [Circular index and the unit search](IDEAL_CLASS_WINDOWS.md) · [Odd class numbers in the dyadic tower](IDEAL_CLASS_MINIMUM.md)

For that class any nonzero annihilator \(p=\sum_{j<d}p_jX^j\) satisfies
\[
   k_c=N\mathfrak a\ \mid\ |\operatorname{Res}(p,X^d+1)|,\qquad
   |\operatorname{Res}(p,X^d+1)|^{1/d}
      \le \left(d^{-1}\sum_{\xi^d=-1}|p(\xi)|^2\right)^{1/2}
      =\left(\sum_j p_j^2\right)^{1/2}.
\]
This is AM–GM and negacyclic Parseval. A polylogarithmic RMS Fourier bound for every individual unit class would therefore bound \(k_c^{1/d}\) by the same quantity. Which classes occur for shortest words under a particular generator-selection rule is a separate question.

Finite dyadic reductions alone give identical images for all circular cosets of the real relative unit group. Its circular subgroup has odd index, while \((O_M/2^a)^\times\) is a \(2\)-group. Even within circular units, enumerating square residues modulo eight subject to the available slope-height bound can exceed \(n^{O(\log n)}\).

To see the count, put \(e_j=g^j((1+\theta)/(1-\theta))\), \(0\le j<d\). Modulo eight, \(e_j^2=1+4g^jr\), where \(r=\theta/(1+\theta^2)\) in \(O_M/2=\mathbb F_2[\theta]/(\theta^{2d})\). The \(g^j\theta\) form a basis of \(W=\theta\mathbb F_2[\theta^2]\) in this quotient. Up to sign their lifts are the monic odd cosine polynomials of degrees \(1,3,\ldots,2d-1\). Each has odd linear coefficient, and \(g\) cycles the basis modulo two. Thus \(W\) is the regular \(\mathbb F_2[C_d]\)-module, with augmentation given by the coefficient of \(\theta\). Since \(r\) has augmentation one, it is a cyclic generator too. Subset products of the \(e_j^2\) give \(2^d\) distinct residues modulo eight. Inverting any factors leaves their residues unchanged.

The same construction gives many residues with small mean absolute log. The log vector of \(e_0\) is a signed sum of four permutations of \(\log|1-\zeta^a|\) at odd \(a\), by factoring \(1\pm\theta\) with \(1\pm\zeta^3\). The normalized second moment of this sine-grid logarithm is bounded absolutely, using \(\sum_{j\le q/2}\log^2(q/j)=O(q)\) at conductor \(q=2n\). For each subset of \(s=\lfloor c_0\log^2 n\rfloor\) indices, independent random signs on the exponents \(2\) give expected mean absolute log at most \(C\sqrt{s}\) by Cauchy–Schwarz. Choose signs meeting \(4\log(1+n)\) for a sufficiently small absolute \(c_0>0\). The resulting \(\binom ds=\exp(\Omega(\log^3 n))\) distinct residues are all positive slope ratios with \(J=D=R\) and \(\alpha=1\). Indeed \(e_j\) is the \(\sigma\)-quotient of the unit \(1+g^j\theta\). This lower bound applies to an explicit residue list using ideal feasibility and the mean-log bound. It leaves open a selector using the full metric and shortest-vector condition. [Height bound for shortest words](SLOPE_IDEAL_DESCENT.md#a-log-height-bound-for-every-minimum)
