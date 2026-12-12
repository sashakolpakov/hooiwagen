# Common zero readings from two native dual rows

On the native input \((n,p,\omega)=(8,3217,279)\), the shortest nonzero reading arrays of two input-selected rows lift to physical energies at least 14 and 13, respectively. The physical incumbent is 12. A quadratic form in the **two readings of the same word** forces at least three common zero sites. Seven rank-two searches then recover every original word through the incumbent. The same selection rule on \((16,1153,194)\) forces eight common zero sites and recovers the entire minimum shell. [Executable replay](../code/experiments/joint_dual_zero_window.py)

## An exact full-rank certificate

Let \(L\) be a full lattice in a rational vector space of dimension \(d\), with positive squared norm \(q(x)=x^\top Gx\). Let \(J\) preserve \(L\) and \(q\), with \(J^n=-I\). Choose a rational matrix \(A\) with \(r\) rows such that \(A L\subseteq\mathbb Z^r\). Define \(A_j=AJ^j\) for \(0\le j<n\). A row may have an independent fixed rotation before assembling \(A\).

Choose a rational positive semidefinite matrix \(Q\) such that \(v^\top Qv\ge1\) for every nonzero \(v\) in any of the images \(A_j L\). This local lower bound is part of the certificate. In the replay \(r=2\) and the form is \(u^2+k uv+v^2\), \(k\in\{-1,0,1\}\). Each is positive definite and integer-valued on \(\mathbb Z^2\), giving the bound immediately. Given a positive cap \(B\) and an integer \(1\le t\le n\), test

\[
 tG-B\sum_{j=0}^{n-1} A_j^\top Q A_j \quad\text{positive definite}.
\]

Clear denominators and test the leading principal determinants over the integers. For every nonzero \(x\in L\) with \(q(x)\le B\), this gives \(\sum_j(A_jx)^\top Q(A_jx)<t\). Every occupied site costs at least one. Thus at least \(z=n-t+1\) sites have the *entire* reading \(A_jx=0\). Cross terms allow the certified sum on attainable directions to be smaller than the sum of the two separate spectral upper bounds. Strictness in the matrix test pays the last whole site.

Generate the \(z\)-element site sets up to cyclic shift. For each representative \(S\), compute the saturated kernel \(L_S=L\cap\bigcap_{j\in S}\ker A_j\). In row-basis coordinates, form the matrix of the joint check on the original generators. The zero rows in its Hermite reduction, with their unimodular transformation recorded, give a basis of \(L_S\). Every affordable orbit meets one of these kernels. Indeed choose \(z\) of its zero sites and rotate their set onto its cyclic representative. The wrap acquires only a sign and preserves zero. Enumerate the nonzero points through \(B\) in each original kernel and take their signed rotations. This returns exactly the original nonzero ball, including words with more than \(z\) zero sites.

Sorting and deduplicating gives a table with a rank and its inverse computed on the physical word. A uniform index prepares the uniform physical state through \(B\). Keeping only the least attained grade first prepares its uniform shell. Both operations charge table construction as well as the per-kernel price. The raw site-set loop costs \(\binom nz\) before cyclic canonicalization in the replay. A full-input quasipolynomial bound would also require control of the kernel prices and materialized output, or an alternative preparation avoiding that listing.

## Selecting the rows before the physical search

For \(P=\{x\in\mathbb Z^n:\sum_i x_i\omega^i=0\bmod p\}\), a calibrated row belongs to \(p\mathbb Z^n+\mathbb Z(1,\omega,\ldots,\omega^{n-1})\). Dividing by \(p\) makes its inner product integral on \(P\). Every signed cyclic rotation has this property. The algorithm obtains an LLL basis for the calibrated rows, adds all signed sums and differences of two distinct basis rows up to sign, then canonicalizes over signed rotations. It obtains the physical cap from ordinary native Gram-LLL. An individual orbit matrix \(D\) in the numerator passes the preliminary test if \(np^2I-B D^\top D\) is positive definite.

For each passing row enumerate the first two nonzero squared reading grades, namely all unit arrays and all pairs of signed units on distinct sites. The nonzero orbit row gives an invertible rational matrix because \(X^n+1\) is irreducible. The inverse and the native basis therefore test exact integral membership and supply the original energy. A nonempty first grade, or a nonempty second grade following an empty first, resolves the true individual proxy minimum. The pair search uses only rows for which that entire cheapest proxy shell misses the physical incumbent. A row whose first two grades are both empty is skipped.

Try every pair of distinct retained row classes, every relative shift and all three \(k\). For each form determine the least passing \(t\) by binary search, marking failure if none passes through \(n\). Select the least tuple \((t,\text{first row},\text{second row},\text{shift},k)\) in lexicographic order. Thus selection uses the input and failed individual proxies, before solving any of the original zero sections. The degree-eight case uses Sylvester's criterion. At degree sixteen the program computes the characteristic polynomial \(P_H\) of the integer symmetric scaled joint matrix \(H\) once per form. The equivalent test at threshold \(s\) asks whether all coefficients of \(P_H(s+X)\) are strictly positive. The roots are real; a nonpositive eigenvalue of \(sI-H\) would give a nonnegative root, which those coefficients exclude.

The replay caps raw site sets at 16,000 and aggregate sphere nodes at 200,000. Each sphere call is checked in advance with its Gram–Schmidt coordinate widths and the remaining node budget. Both instances finish within those limits.

## Degree eight

The selection tests 40 row classes. The individual tests use 180 leading principal determinants and pass nine rows. Across 816 inverse-array tests, six proxy minima are resolved and three miss cap 12. The 72 joint candidates take 286 matrix comparisons and 534 leading determinants. Five candidates certify a common zero.

The selected numerator rows are

\[
 (-1266,656,-345,255,371,565,2,558),\qquad
 (-854,-208,-126,233,667,-493,784,-20).
\]

Their cheapest proxy grades are 2 and 1, each attained by 16 native words. The smallest physical energies on those grades are 14 and 13. After rotating the second row by two sites, the form \(u^2-uv+v^2\) passes with \(t=6\). The 56 triples give seven cyclic shapes, all with rank-two saturated kernels. Enumeration takes 25 nodes in total and returns four section hits with multiplicity. Their rotations give 16 words of energy 11 and 16 of energy 12. Before optimizing, the uniform cap state has ground mass \(1/2\). Independent enumeration of the original physical sphere takes 148,785 nodes and agrees word for word. Other single-row kernel searches can reach 11 on this fixture; the individual failure demonstrated here concerns the shortest reading shells of these two particular rows.

## Degree-sixteen holdout

The same rule and tie order were fixed on degree eight before testing this previously studied native input. The initial cap is four. The catalogue has 180 row classes. The individual test uses 2,223 principal determinants, passes 76 rows, and resolves 18 proxy minima in 36,992 inverse-array tests. Sixteen of these minima miss the cap. The pair search tests all 5,760 forms using as many characteristic polynomials and 27,969 shifted-polynomial comparisons. Of these forms 1,112 certify a common zero.

The two selected proxy minima both have reading grade one, each with 32 native words. Their best physical energies are 95 and 7. The pair uses relative shift zero and the form \(u^2+v^2\). The strict threshold is \(t=9\), forcing at least eight common zero sites. The 12,870 eight-subsets give 810 cyclic shapes. The resulting kernel ranks are zero in 342 cases, one in 370, two in 94 and three in four. All section searches together take 1,134 nodes. Their 92 hits with multiplicity yield exactly 32 distinct physical words, all of energy four. This cap state has ground mass one. An independent 121,329-node physical enumeration confirms the complete shell. Native LLL already supplies an energy-four incumbent here.

Run both cases from the repository root.

~~~sh
python3 experiments/joint_dual_zero_window.py
python3 experiments/joint_dual_zero_window.py --degree 16
~~~
