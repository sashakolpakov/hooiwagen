# What one positive theta value can decide

The fixed-nome evaluation in the homogeneous-annulus reduction uses the **unscaled canonical graph itself**. The gap deliberately built around one annulus makes one bit visible despite carries from the rest of the series. Full-prefix recovery for an arbitrary integral quadratic form uses a different device and requires an evaluator admitting rescaling. [Annulus construction and source promises](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)

## A single scaled query recovers an arbitrary finite prefix

Use squared-energy grading \(\Theta_G(z)=\sum_{j\ge0}a_j z^j\) for a positive definite, integral-valued quadratic form in \(D\ge1\) integer variables. Let \(A=(D+1)^4\), and suppose \(T\ge1\). At every positive grade \(j\),
\[
 a_j\le {D+4j\choose 4j}\le \tfrac34 A^j .
\]
Indeed \(2\langle v,w\rangle\) is integral. For each point \(v\) of the shell, \(\prod_{k=-2j}^{2j-1}(2\langle v,X\rangle-k)\) vanishes on all other shell points and is nonzero at \(v\), by Cauchy–Schwarz and its equality case. Their restrictions are linearly independent. For the second inequality the ratio \({D+s\choose s}/(D+1)^s\) decreases with \(s\), and at \(s=2\) it is at most \(3/4\). This is the earlier interpolation-polynomial shell bound with its constant retained. [Positive-node prefix recovery](../sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

Take an integer \(c\ge (T+1)\log_2 A+3\), \(B=2^c\). The number \(B^T\Theta_{cG}(1/2)\) differs from the integer \(\sum_{j=0}^T a_jB^{T-j}\) by the nonnegative tail
\[
 \sum_{j>T}a_jB^{T-j}\le \frac{3A^{T+1}}{4B(1-A/B)}<\frac18 .
\]
Thus one absolute-error \(2^{-cT-3}\) query, followed by nearest-integer rounding, returns that integer. Every \(a_j\) through \(T\) is smaller than \(B\), so ordinary base-\(B\) expansion recovers every coefficient. Without the factor \(3/4\), the same assumptions give a tail at most \(1/7\), still sufficient for rounding. Choosing \(c=O((T+1)\log(D+1))\) gives precision \(O(T(T+1)\log(D+1))\) bits, polynomial in the **numerical** cutoff. If only integer physical homotheties of the input lattice are allowed, take \(m=\lceil\sqrt c\rceil\) and replace \(c\) by \(m^2\) throughout. Scaling a Gram by \(c\) alone does not require \(c\) to be square.

Every unscaled canonical graph with \(H=1\bmod2R\) and dyadic modulus \(Q\ge2\) has squared-norm gcd two. The graph with scaled Gram \(cG\) has gcd \(2c\), so for \(c>1\) even an isometry cannot put it back in that input class. In the standard dyadic coefficient extension with \(e\) orthogonal residue blocks, the induced graph has theta \(\Theta_H(z)^e\); at a fixed positive \(z\) this determines only a power of the same scalar. It does not implement the change \(z\mapsto z^c\). Positivity, even shell grades and signed-orbit divisibility alone also permit exact carries, for instance \(2n z^j=8n z^{j+2}\) at \(z=1/2\) for even \(j\). This formal ambiguity gives no noninjectivity theorem for genuine lattice theta values. [Canonical graph content](EXACT_FOLD_CONTENT_AUDIT.md)

## The unscaled annulus uses a gap in the actual grades

In the notation of the construction, let \(s=\lfloor\lambda(C-1/4)\rfloor\), \(u=\lceil\lambda(C-1/16)\rceil\), \(w=\lfloor\lambda(C+1/16)\rfloor\), and \(v=\lceil\lambda(C+3/8)\rceil\). Above grade \(s\), the source half-integer spacing and compiler error guarantee the first possible grade is at least \(u\). A YES input has a word in \([u,w]\); on NO the first possible grade above \(s\) is at least \(v\). These are properties of the written graph. Earlier occupied grades need not be known.

For a coefficient graph in dimension \(D=2n\), \(a_j\le(2\sqrt j+1)^D\) by the coordinate box. For \(m\ge2D\),
\[
 \sum_{j\ge m}a_j2^{-j}\le L_D(m)2^{-m},\qquad L_D(m)=4(3\sqrt{m+1})^D .
\]
In fact the bound for \(j=m+i\), divided by \((3\sqrt{m+1})^D2^{-m}\), is at most \((e^{D/(2(m+1))}/2)^i\). Its geometric sum is below four. Guard (2) in the construction gives \(u,v\ge2D\) and \(\log_2 L_D(u),\log_2 L_D(v)\le\lambda/128\). Therefore \(2^{s-u}L_D(u)<1/4\). The entire contribution of grades \(\le s\) to \(2^s\Theta_H(1/2)\) is integral. Its distance to the nearest integer is exactly the scaled positive tail. This distance is at least \(2^{s-w}\) on YES and at most \(2^{s-v}L_D(v)\) on NO. The latter is below \(2^{s-w}/4\) by \(v-w\ge5\lambda/16\). The distance-to-integers function is 1-Lipschitz, so precision \(w+3\) bits already separates the cases by comparison with \(2^{s-w}/2\). The slightly larger precision specified in the primary theorem also suffices. Since \(w\) is polynomial numerically here, all comparisons have polynomial bit cost.

This proves the single-value readout under the construction's verified grade separation. It does not recover arbitrary coefficients of an arbitrary unscaled graph. The hard decision concerns a higher annulus in instances whose entire first shell is explicitly known.
