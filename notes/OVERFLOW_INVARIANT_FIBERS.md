# Split the paid overflow by an invariant spectral reading

For a paid native overflow chart at positive exact grade \(e\), write \(f=x+y\) for its actual physical word and \(\Delta\) for its integer mismatch. Fix a written auxiliary prime \(\ell\ne p\) and a root \(\theta\in\mathbb F_\ell\) of order \(2n\). The extra label

\[
                    b=f(\theta)f(\theta^{-1})\bmod\ell
\]

is an evaluation of the real profile \(h=f\bar f\), so it preserves the entire signed orbit. The auxiliary label is computed from the physical digits and does not use any guessed lift or the exact native residue. [Unconditioned overflow source](OVERFLOW_VECTOR_SOURCE.md)

## Condition matched moments before doing the fit

Keep two scalar counters, the evaluations at \(\theta\) and at \(\theta^{-1}\), on each actual child DAG. An arc adds the two written powers times its physical digit. At a paid bridge, join child counter tuples \((a,c),(a',c')\) as ordinary moments into label \(b=(a+a')(c+c')\). Keep the original signed raw discrepancy and original grade. There are at most \(\ell^2\) states per original node and \(\ell^4\) counter pairs at a bridge. Sparse dictionaries can pay just the actual counter pairs. The native prime still enters by its bit length.

On each reached chart and label, fit

\[
                 v=f+\sum_{j=1}^d\Delta^j A_j(f,1).
\]

The resulting \(V_{C,b}=\sum vv^{\mathsf T}\) dominates the genuine physical covariance. Keeping the unconditioned fit on every bin was feasible, hence \(\sum_b V_{C,b}\preceq V_C\) for the optimal fits. Form \(W_b\) by summing over all charts with the label, averaging by signed rotation and dividing by two. It is a rational element in the real field and it dominates \(\sum h\) for the actual signed orbits in that label, embedding by embedding. This is a cover by incomparable envelopes. It does not assume that a norm bound for the whole grade is already tight.

If \(N_F(W_b)<p\), no orbit is present in the bin. If \(N_F(W_b)<2^{n/2}p\), there is at most one signed orbit, even if the unmarked fit permitted many. Missing labels require no search because all genuine chart paths were covered. For distinct physical profiles \(h_i\) at a given grade, a split prime not dividing any \(N_F(h_i)\) or any nonzero \(N_F(h_i-h_j)\) gives distinct, nonzero labels at every primitive root. The number of excluded primes is at most \(O(k^2 n\log(2+ne))\) for \(k\) distinct profiles, by \(|\sigma h_i|\le ne\). Thus a sufficiently large paid split-prime panel can supply the separating mark without profile advice. Separation by itself gives no guarantee that a conditional envelope is sharp enough.

## Lift from weighted prefixes in the original coefficients

For a nonzero \(W_b\) let \(G_b=M_{W_b}^{-1}\) be inverse multiplication by the upper profile. Use weight \(w(f,\Delta)=v^{\mathsf T}G_bv\) on every marked chart record, retaining its already fitted coefficients. The exact total over the marked charts is \(2n\), because \(G_b\) commutes with rotation and the averaged covariance is \(2M_{W_b}\). If the word is genuine, then \(v=f\), and

\[
  w(f,0)=\frac1m\sum_{\sigma}\frac{\sigma(h)}{\sigma(W_b)}
          \ge (p/N_F W_b)^{1/m},\qquad m=n/2 .
\]

For a certified upper bound \(\widehat D\) on \((N_F W_b/p)^{1/m}\), keep prefixes of weight at least \(1/\widehat D\). There are at most \(2n\widehat D\) at each depth across the marked charts. Each prefix extends the two known tags, so suffix moments select their complementary residues by the same product rule. The contraction uses the fixed fit and metric. At a leaf test the original physical word. This directly lifts true words in the original lattice and can certify emptiness at any affordable \(\widehat D\), with no search over ideal allocations. If the bin permits at most one orbit, one lift suffices for its full list by signed rotations. [General weighted prefix rule and stronger metric choice](SPECTRAL_PREFIX_NORMALIZATION.md)

All probed labels, fits, counter joins, suffix preparations, and failed prefix prices count toward the total. One can choose among different auxiliary primes and conditioning strengths by the computed determinant and the actual prices. A quasipolynomial total bound still requires that these purchased refinements expose a small enough normalized envelope or a different preserving cut.

## Three native orbits from one auxiliary prime

For \(n=16,p=641,\omega=160,e=4\) and the original cap 100, the actual first rounded overflow has width 127 at scale 128. Use raw degree one and \(\ell=97,\theta=19\), chosen by the least available split auxiliary prime and least primitive root of the requisite order. From the two tagged child tapes, 229 original charts give 645 reached chart-label fits. Of 82 reached labels, 79 have determinant below \(p\). The remaining labels are 13, 23 and 85, with upper norm ratios \(N_F(W_b)/p\) equal to 2, 8 and 4.

The deterministic weighted descent checks three full physical words after 55 prefix prices and 786 conditional arc updates. Their signed rotations give all 96 original shortest words. It runs before the separate norm-profile and dyadic-allocation audit, which gives the same three orbits. An independent original half join verifies every shortest word and excludes all positive lower grades. On the same fixture the secondary modulus 193 gives 118 empty reached labels and the same three surviving orbits. These are measured preparation and readout prices, not an elapsed-time speedup claim. [Exact invariant-fiber replay](../code/experiments/overflow_profile_fibers.py)
