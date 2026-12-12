# Acquiring a translated conductor symmetry from a family of possible centers

In a quadratic conductor extension \(K/F\), write \(X^2=Y\), \(\sigma X=-X\), and \(S=O_F=\mathbb Z[Y]\), with \(m=[F:\mathbb Q]\). An original search domain is a rational translate \(\mathcal A=r+I\) of a fractional \(O_K\)-ideal. The squared norm \(q\) is rational, positive definite and invariant under signed root rotations. The initial SVP uses \(r=0\) and excludes zero. A closest-vector child can allow zero. A constant perpendicular contribution to an affine child's squared distance is carried separately.

An affine reflection has the form
\[
       Hx=Tx+d,\qquad T=(v/\sigma v)\sigma,\quad Td=-d .
\]
The fixed and negative directions of \(T\) are \(V_+=vF\) and \(V_-=XvF\). A nonzero \(d\) already determines the negative direction \(Fd\). The fixed points of \(H\) form the affine line \(d/2+V_+\). Throughout, a line has dimension one over \(F\).

## Two actual closest-vector targets for a named reflection

Compute \(\mathcal C=\mathcal A\cap H(\mathcal A)\) by an affine integer solve. If inhabited, it is a translate of \(M=I\cap TI\), and \(H\) permutes it. Write \(J_\pm=I\cap V_\pm=M\cap V_\pm\). The quotient \(M/(J_+\oplus J_-)\) has order one or two. Indeed \(M/v\) is a conjugation-stable ideal for \(K/F\). In the split presentation it is \(A O_K\), and in the ramified presentation it is \((1-X)A O_K\) for a fractional \(S\)-ideal \(A\). The latter imposes one binary equality on its two components. Representatives of the required cosets follow by HNF and Smith form. [Conductor ideal classification](CONDUCTOR_FOLD.md)

For each representative \(x_0\in\mathcal C\) put \(m_0=(x_0+Hx_0)/2\), \(h_0=(x_0-Hx_0)/2\). Every ordered pair in this coset has the unique presentation
\[
       (x,Hx)=(m'+h',m'-h'),\qquad
       m'\in m_0+J_+,\quad h'\in h_0+J_- .
\]
Adding \(u_++u_-\) to \(x_0\) adds precisely \(u_+\) to \(m_0\) and \(u_-\) to \(h_0\). The two variables run independently. By the parallelogram law the average endpoint energy is \(q(m')+q(h')\). Thus two ordinary half-degree CVPs per coset minimize this average. Their metrics are the original restrictions. Any component of a center perpendicular to its direction adds a known rational constant. Return the cheaper physical endpoint.

If the two endpoints must be nonzero, remove the at most two records with \(x=0\) or \(Hx=0\). One can do this by retaining three cheapest distinct choices in each arm and testing their products. Restricted to a written cost cap, the first three choices reduce to polynomially many ordinary CVPs. After obtaining a word \(w\) to exclude, partition its coset by the first level where \(z-w\) leaves \((1-Y)^jJ_\pm\). Each quotient has order two, so there is one sibling per level. At depth \(mL\) the lattice is \(2^L J_\pm\). Choose \(L\) with \(2^L\sqrt{g}>2\sqrt{B'}\), where \(g\) lower-bounds the squared minimum of the direction ideal and \(B'\) bounds each arm cost being tested. At most one affordable word lies in any such terminal coset. Removing a second record splits at most one live coset in the same way. Branches whose minimum exceeds the cap are unneeded.

If the original \(q\) is integral on \(I\), a minimum \(f\in I\) and a distinct nonzero mate \(Hf\in I\) with \(q(Hf)\le\mu+1\) suffice. The cheaper endpoint returned has integer energy at most \(\mu+1/2\). On an affine domain substitute its actual energy spacing for the unit spacing. If the **linear part** \(T\) is already an isometry of \(q\), \(V_+\perp V_-\). Then on a coset \(x=x_0+u_++u_-\) minimize the original \(q(x)\) by its two orthogonal projections. Every admitted minimum is recovered at its energy, regardless of the cost of its reflected partner. Only the physical zero is forbidden in this version of SVP.

## Discovering a reflection without its control values

Suppose \(v(\mathbf t)\ne0,d(\mathbf t)\) are written rational functions over \(K\) of \(k\) rational controls, with explicit expanded degree and coefficient height. Use parameters at which the functions exist and the stated reflection identities hold. Let \(f,g=Hf\in\mathcal A\), with both energies at most a trial \(B\). There is an input algorithm giving a list of affine children or named reflections with the following guarantee:

* If \(g=f\), one listed affine child contains \(f\).
* If \(g\ne f\), one listed reflection is this exact affine map, including its translation.

For polylogarithmically many controls, polynomially bounded \(B/g_0\), and polynomial expanded degrees and input sizes, the list and its construction cost are quasipolynomial using fixed-rank canonical filtration. Here \(0<g_0\le\mu(I)\) is an available lower bound. The controls may have unbounded rational height. The statement concerns discovery of a bounded pair; pricing the resulting CVPs has the separate costs above. [Full-ring rational-control selector and filtration](RATIONAL_CONTROL_LINE_CUTS.md)

First \(f-g\in I\cap V_-\) and \(q(f-g)\le4B\). Apply the homogeneous rational-control selector to the family \(Xv(\mathbf t)F\) in \(I\). For a distinct pair one of the returned exact lines is its negative direction. This determines \(T\) completely since multiplying a negative-direction generator by \(X\) gives the positive direction.

Independently \(s=f+g\in 2r+I\), \(q(s)\le4B\), and \(s\in d(\mathbf t)+v(\mathbf t)F\). In \(K\oplus F\) take the rank-three \(S\)-module
\[
 D=\{(s,z):z\in S,\ s-2rz\in I\},\qquad
 Q(s,z)=q(s)+B\,q_S(z)
\]
where \(q_S\) is the squared coefficient norm. Its nonzero minimum is at least \(g=\min(g_0,B)\). The point \((s,1)\) costs at most \(5B\). Homogenize the family of affine lines to planes in \(K\oplus F\) generated over \(F\) by \((d(\mathbf t),1),(v(\mathbf t),0)\).

Compute the three coordinates of the normal to each such plane as rational functions of the controls. At a small rational prime \(\ell\) normalize the projective triple and list its possible residues in **all** primes over \(\ell\) simultaneously using the localized prefix basis. For clarity, divide by a linear combination with coefficients \(1,\lambda,\lambda^2\) and try \(2m+1\) distinct \(\lambda\). For a given specialization at most two values are forbidden at each prime once its common valuation is removed. In the power basis all coefficients of the normalized entries are then \(\ell\)-integral. Products of the digit indicators \(1-(y_i-a_i)^{\ell-1}\) distinguish their actual residue prefixes. Retaining actual columns forming a localized basis at each depth preserves every realized prefix, even if the common rational-function denominator has positive valuation. Their degrees are polynomial in \(m,\ell\) and the expanded degree. This bounds the table by \(\binom{k+D'}k\) at the resulting degree \(D'\). Choose \(\ell>2m+1\) avoiding the denominators and the written lattice frame as in the homogeneous selector. Normalization handles poles of the projective presentation at \(\ell\).

Imposing one listed primitive normal on \(D\) has index \(\ell^m\). Hermite gives \(\operatorname{covol}(D)\ge(g/(3m))^{3m/2}\). Taking \(\ell>(15m B/g)^{3/2}\) makes the full constrained covolume exceed \((5B)^{3m/2}\). Its canonical filtration prefix at \(\sqrt{5B}\) therefore has \(F\)-rank at most two, and contains every affordable homogeneous record. Intersect its rational span with \(z=1\). The result is empty, one point, or one affine line \(W\) of possible sums \(s\). Every retained \(W/2\), intersected with the original affine domain, is itself a candidate child for the fixed-pair case.

For a candidate \(T\) and a point \(s\), the only possible translation is \(d=(1-T)s/2\). If \(W\) is a line parallel to \(V_+\), this formula is constant on \(W\); choose any point on it. In the remaining case \(W\) and \(d(\mathbf t)+V_+\) have distinct directions. Their unique intersection \(s(\mathbf t)\) is a written rational point of \(W\), obtained by a two-by-two linear solve. Use the **known** \(V_+\) in this calculation. Including parameters that originally described a different \(T\) can only add candidates.

Homogenize \(W\) and saturate in \(D\), obtaining a rank-two module with the same lower bound \(g\). In any field basis of that plane, apply the homogeneous line selector to \(F(s(\mathbf t),1)\) at cap \(5B\). A returned line meets \(z=1\) in at most one exact point. Its corresponding \(d\) is now known. Choosing a prime exceeding \(10mB/g\), enlarged to avoid this frame's denominators, suffices by Hermite in real dimension \(2m\). This second pass avoids any enumeration of the coefficients of \(s\). All output reflections are checked algebraically, and every returned physical word is tested in the original domain. A nonempty exact search branch cannot certify by itself that a covered pair exists on an arbitrary input.

## Repeating the reduction

The children remain ordinary affine searches on rank-one ideals over \(F\). The difference lattices of their physical coordinates lie in the original direction lattice \(I\), so a squared lower bound \(g_0\) on differences remains available. Subtracting an orthogonal component of the center transfers a child to its own field coordinates. Recompute the energy spacing there if relying on a near-optimum rather than an exact mate. For the branches that exclude a few individual words, the same descent applies to the smaller affine ideal cosets.

A conditional quasipolynomial recursion follows when the required affine objectives at the winning branches have preserving input families at subsequent edges, and the cap ratios, expanded degrees, bit heights, and menu costs obey the stated bounds throughout the visited tree. An unsuccessful arm can return a verified candidate or no answer within the same budget. The number of half-degree levels is logarithmic. Both child optima needed by a successful independent join must be covered. An exact lower-field CVP on an unrestricted input is a remaining subproblem whenever those conditions are unavailable.

## Exact two-control replay

At \(n=8,p=17,\omega=3\) use \(T=\sigma\) and \(d=X\alpha\) with \(\alpha=u+vY\), where \(u,v\) are rational controls. If both endpoints are integral then \(u,v\) are integers. To exercise recovery in poorly scaled coordinates the replay writes the controls as \(u=t_1-Ct_2,\ v=t_2-H\) with explicit 194-bit and 168-bit constants. It takes the original LLL cap of three. The doubled midpoint has even coefficients on its even arm, is native, and has odd arm exactly \(\alpha\). The replay imposes these tests on its homogenized lattice at all 121 control pairs modulo 11, then intersects the computed spans with the last coordinate equal to one. Exact Gram–Schmidt exclusions certify 112 labels directly; the nine other spans use 373 enumeration nodes in this finite instance.

There are 49 integral control readings and 33 with a compatible doubled midpoint through the cap. The centered child problems give two distinct original minima exchanged by \(x\mapsto\sigma x-X(1+Y)\). The ordinary child costs are one and two. Independent enumeration counts 32 original minima. The recovered raw controls have 361 and 168 bits. The same example could instead be solved by a box of just 49 physical translations. This checks acquisition and child pricing on a small input. [Exact two-control replay](../code/experiments/affine_mate_control_replay.py)

A prescribed translation also produces a gap-one pair. For all dyadic degrees in the family \(I=(a-X)O_K\), an input-computed shift preserves both ordinary child optima through every level, with polynomial total bit cost even at growing \(a\). [Native gap-one examples](TRANSLATED_CONDUCTOR_EXAMPLES.md) · [Growing-base proof and replay](GROWING_BASE_AFFINE_FOLDS.md)
