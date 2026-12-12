# Folded root recovery in a two-track cube

Alexander Kolpakov

The fixed source is \(\mathbb Z[\zeta_8]^2\) in its ordinary coefficient metric. The supplied reading frame is the identity. Packing the lanes as even and odd coefficients gives \(z\in\mathbb Z[\xi]\), \(\xi=\zeta_{16}\). The cap is 8, the auxiliary prime is 37, and the three features are \(z,\sigma z,z\sigma z\), with \(\sigma(\xi)=\xi^5=i\xi\). The target property is linear dependence over \(\mathbb Q(i)\). [General construction](../UNKNOWN_FOLDED_WORD_RELATIONS.md)

The script uses only the standard library. The recorded run took 0.60 seconds under a 60-second timeout. From the repository root run

    python3 research-audits/dyadic-single-row/folded-word-check/check.py

**Root computation.** Use \(\pi=6+i\). The quotient field is \(\mathbb F_{37}[T]/(T^4+6)\): \(i=-6\bmod\pi\), every root has order 16 and 37 has order four modulo 16. Frobenius \(\Phi\) acts diagonally on \(1,T,T^2,T^3\), with eigenvalues \(1,31,36,6\). For a nonzero residue \(z\), divide the features by \(z\Phi(z)\) and put \(u=z^{-1}\). Dependence over \(\mathbb F_{37}\) is equivalent to dependence of \(\Phi u,u,1\). This is precisely the union of \(\ker((\Phi-\lambda)(\Phi-1))\), \(\lambda\in\mathbb F_{37}\): applying \(\Phi-1\) tests whether \(\Phi u-\lambda u\) is constant. The constant \(u\) case is included. The root computation enumerates all 37 kernels, deduplicates, inverts their nonzero members, and adds zero. It computes every residue root before checking any cap or rational relation.

**Completion.** For each of the 4,033 roots, lift its four field coordinates to integers and round the coefficients after division by \(6+i\). Since \(8<37/4\), there is at most one affordable representative, namely the lift minus \((6+i)\) times that rounded quotient. Of the 4,033 candidates, 3,600 exceeded the cap. The remaining 433 passed Gaussian-integer minor tests and the reverse packing check. They include zero, all 16 signed minima of grade one, and the dense grade-eight word \(2/(1-\xi)=1+\xi+\cdots+\xi^7\). Its three features have rank two, with relation \(-2z+2i\,\sigma z+(1-i)\,z\sigma z=0\).

**Comparison.** An independent traversal of the original eight coefficient coordinates enumerated all 21,697 words through the cap and tested Gaussian rank by exact determinants. The four rank counts, in increasing order, were \(1,24,408,21264\). The two sets of source coordinates agreed exactly. This small finite check uses the specialized additive-polynomial kernel method for root enumeration. General finite-field factorization and quantum frame construction are outside the replay. [Runnable source](../../../../code/research-audits/dyadic-single-row/folded-word-check/check.py) · [Grade counts and source-set digest](../../../../code/research-audits/dyadic-single-row/folded-word-check/result.json)
