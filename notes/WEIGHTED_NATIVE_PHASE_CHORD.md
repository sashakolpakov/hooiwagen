# Opposite embedding weights separate two native test chords

On the degree-eight native fiber at \(p=17,\omega=3\), the complete unweighted line LP for one five-anchor pool admits the entire intersection of the raw hyperplane with the ambient integer hull. Opposite weights on two real embeddings cut two points of that intersection. All original integral completions survive.

Use the five anchors of the first failed phase search in \(F=\mathbb Q(Y)\), \(Y^4=-1\). They are the first five compatible lifts of energies 5 through 13 in descending order of \(c_3-c_1\), with lexicographic tie breaks. The named right coordinate has energy cap \(e=2\), centered row \(h=(1,-8,-4,-2)\), residue 3, and raw lift \(h\cdot b=3\). All 560 distinct-phase secants were priced. None returned an affordable word. No three anchors lie on one real-subfield line. With the complete asymmetric norm window \(W=8\), the unweighted threshold is \(t=\sqrt{136}\). Every feasible word has at most two covered anchors. [Original secant argument and anchor construction](PROJECTIVE_CM_PHASE_CUTS.md)

## A two-anchor choice from the input

Write \(S=Y+Y^{-1}=\sqrt2\). On two anchors choose the opposite weights \(A+BS\) and \(A-BS\), with \(A>0\), \(A^2-2B^2=1\). Each weight is positive at both real embeddings and has geometric mean one, so the same threshold \(t\) applies to each. The sum of the two weights is the scalar \(2A\). With three unchanged anchors, the sum of the quadratic terms involving \(b\) is at most \((3+2A)e\) on every feasible word.

At a trial point \(x\), put \(d_i=e+q(c_i)-2\langle c_i,x\rangle\) and \(s_i=\langle S c_i,c_i-2x\rangle\). Weighting anchors \(i,j\) with the better of the two signs gives the affine majorant
\[
        \sum_k d_k+(A-1)(d_i+d_j)-|B|\,|s_i-s_j|.
\]
After phase exhaustion it must be at least \(3t\) at every affordable word. At least three anchors there are uncovered, so their individual weighted energies exceed their respective thresholds. The other two energies are nonnegative.

This pair test permits continuous optimization. With \(D=d_i+d_j\) and \(k=|s_i-s_j|\), the infimum of \(AD-|B|k\) is \(\sqrt{D^2-k^2/2}\). Indeed the expression is nonnegative for every positive opposite pair at \(q(x)\le e\), by writing the two majorants as the sum of their true squared distances at \(x\) plus \(2A(e-q(x))\). This gives \(k\le\sqrt2D\); differentiating in \(B\) gives the infimum, including zero as a limit. Rational pairs are dense via \(A=(1+2s^2)/(1-2s^2), B=2s/(1-2s^2)\) for rational \(|s|<1/\sqrt2\). The finite replay uses just \(s=1/3\).

## Exact comparison with the unweighted LP

The replay tries all 210 chords joining integral points of the coefficient ball \(q\le2\) on strictly opposite sides of \(h\cdot x=3\). At every intersection point, all unweighted deficits belong to \([0,1]\) after replacing negative values by zero, and their sum is at most two. These are the complete unweighted LP conditions on this pool. Every pair is an available line and no line contains three anchors; the downward closure of the convex hull of pair indicators is \(\{z:0\le z_i\le1,\sum z_i\le2\}\). Points of the original integral ball on the hyperplane also pass. Every vertex of the sliced integer hull is one such point or an intersection with an edge of the unsliced hull. Convexity therefore gives the claim for the whole slice.

For each chord the replay tries all ten anchor pairs. Two tests separate distinct chords. The first successful chord is
\[
 x=\tfrac13(-1,0,0,1)+\tfrac23(0,-1,0,1)=(-1/3,-2/3,0,1).
\]
Its five unweighted majorants sum to \(112/3\), all positive and below \(t\). Assign \((11+6\sqrt2)/7\) to the fourth anchor and its conjugate to the fifth. The weighted sum majorant is \(680/21<3\sqrt{136}\). In original coordinates the inequality is
\[
  (472-8L)/7\ge3\sqrt{136},\qquad L=-6b_0-13b_1-b_2+20b_3 .
\]
It implies \(L\le28\) for integral words. The trial has \(L=92/3\); the two affordable completions have \(L=7\) and \(-26\). The source, chord scan and sign choices use no minimizing word. This is a strict weighted cut on a finite fixture; there is no bound here on the number of cuts needed on other fibers. [Exact chord and weight replay](../code/experiments/weighted_native_failed_phase_cut.py)
