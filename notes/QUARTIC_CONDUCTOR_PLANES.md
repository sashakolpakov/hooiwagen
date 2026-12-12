# A four-line cut in the original conductor tower

On a rank-one conductor edge let \(\gamma\) send \(\zeta\) to \(-\zeta\). Every nonzero word \(x\) has a phase \(y=\gamma x/x\), with \(y\gamma y=1\). Knowing \(y\) specifies one lower-field line containing \(x\). The usual single-child theorem obtains a suitable line from an isometry of the original input. Here three input directions specify a plane of *possible phases*. We compute its entire intersection with the norm-one equation. The plane can have arbitrarily many rational coefficients, including two free scalars in a field of degree \(n/4\). [Isometry theorem](CONDUCTOR_FOLD.md)

## Intersecting a plane

Let \(K/F\) be cyclic quartic, with generator \(\sigma\), \(\gamma=\sigma^2\), quadratic intermediate field \(H=K^\gamma\), and characteristic different from two. Let \(a,b,c\in K\) be distinct and satisfy \(N(y)=y\gamma y=1\). Their affine \(F\)-plane has at most four norm-one points over \(F\). The possible fourth point is rational over the same fields and takes a constant number of field operations and automorphisms. In the conductor application \(K=\mathbb Q(\zeta_{2n})\), \(n\ge8\) dyadic, \(F=\mathbb Q(\zeta^4)\), and \(\sigma(\zeta)=\zeta^{1+n/2}\).

Put \(u=b-a,\ v=c-a,\ P=N(u),\ Q=N(v)\), and \(R=u\gamma v+v\gamma u\). The norm-one equation for \(a+Uu+Vv\), with \(U,V\in F\), reads
\[
              P(U^2-U)+Q(V^2-V)+RUV=0\quad\text{in }H.
\]
There are no three distinct collinear seed phases. Indeed on their first chord the equation reduces to \(P(U^2-U)=0\). After permuting the origin, \(P,Q\) are independent over \(F\). Otherwise all three nonzero squared chord lengths are proportional over \(F\), so \(Q/P,R/P\in F\) since \(R=P+Q-N(b-c)\). The element \(z=v/u\) has norm \(Q/P\) and relative trace \(R/P\), hence lies in a field of degree at most two over \(F\). Cyclicity makes \(H\) the unique quadratic subfield. Thus \(z\in H\), its relative trace is \(2z\), and \(z\in F\), contradicting noncollinearity.

Solve \(R=sP+tQ\) in the basis \(P,Q\) of \(H/F\). The two scalar equations factor as
\[
             U(U-1+sV)=0,\qquad V(V-1+tU)=0 .
\]
The choices with \(UV=0\) give the seeds. The other choice gives
\[
          U=\frac{1-s}{1-st},\qquad V=\frac{1-t}{1-st}.
\]
If \(st=1\), the homogeneous leading equations have a nonzero solution \((-s,1)\), so \(N(-su+v)=0\). A field norm is anisotropic and \(u,v\) are independent. The denominator is therefore nonzero. The formula may return an original point. Every new point is a genuine norm-one phase. These calculations also work over finite fields of odd characteristic in a cyclic quartic extension. Fixed points of the finite-field iteration, and the effect of repeating it on native shells, were tested separately. [Finite-field iterations](GAUSSIAN_ROW_FAMILIES.md)

## Integral lifts and the original prime

For each phase \(y\), take \(w=1+\gamma y\) unless \(y=-1\); then take any nonzero \(\gamma\)-anti-invariant element, for example \(\zeta\) in the conductor tower. We have \(\gamma w=yw\), and all rational solutions of \(\gamma x=yx\) form exactly \(wH\). Intersect \(wH\) with the original lattice by rational linear algebra and integer kernel computation. Use the original quadratic form on that intersection. This handles arbitrary positive rational metric heights. If a true phase lies in the stated plane, one of the computed children contains that very word.

At a split native prime \(\mathfrak p\), a point with \(v_{\mathfrak p}(y)<0\) also satisfies
\[
                  wH\cap R=wH\cap\mathfrak p .
\]
Indeed an integral \(x\ne0\) on the line has \(v_{\mathfrak p}(x)=v_{\gamma\mathfrak p}(x)-v_{\mathfrak p}(y)>0\). One can directly verify inclusion for an entire computed line by evaluating a saturated integer basis at the original root. This gives an arithmetic success condition for the prime check. Its energy is an independent issue.

On the systematic nonminimum rows in each of two exact degree-eight trials, five seed phases generated ten distinct new rational lines. Six of the ten in each trial had automatic original membership. At \(p=17\) the cheapest new line had squared minimum 245, compared with five on the cheapest seed line. At \(p=97\) the corresponding values were 105850 and 13. Their original minima were three and four. These are exact line prices, computed by full rational Gram–Schmidt enumeration in four dimensions. They exhibit the loss in energy even after the native prime condition has been absorbed into the line. [Exact rational replay](../code/experiments/quartic_conductor_phase.py)

## Cost of repeating the cut

Start with one original input lattice of rank one over the cyclotomic ring. At each reached node choose a finite family of triples in coordinates of its *current* field \(K_j\). Map each child back to the original physical space. If some minimum has its phase in one reached plane at every edge along the same path, the best leaf attains the original minimum. Listing all ties in that fixed-dimensional leaf also recovers the particular covered word. For \(s\le\log_2 n\) levels and at most \(M\ge1\) triples per node, there are at most \(\sum_{j=0}^s(4M)^j\) nodes. The degree-four leaves admit ordinary fixed-dimensional exact SVP. Duplicate lines may be merged. The theorem charges every tested triple, including those from an empty child.

Bit heights can be reset at each step. Choose once a common denominator clearing the original lattice into integral physical coefficients. From the inverse original Gram matrix and the search cap obtain \(H_0\ge1\) bounding every coordinate of an affordable word in this integral chart. A degree-\(d\) rational line over the current subfield, viewed in the original rational space, is spanned by \(d\) signed coefficient rotations of any nonzero member \(x\) on it. If \(x\) is affordable, those vectors have entries at most \(H_0\). Thus the numerators and denominators in the canonical reduced row echelon basis of that space are at most \((\sqrt d\,H_0)^d\), by the ratio-of-minors formula. Reject a line exceeding that threshold. On each surviving line use the first echelon row as a fresh spanning element over the current field. Its rotation basis and the coordinate conversion have polynomial bit height by the same determinant estimate. Compute intersections against the original integral lattice each time. This prevents a succession of field divisions from inflating stored heights on unsuccessful recursive branches.

For example an input rule at each surviving node can take the normalized field traces of original supplied anchors divided by the fresh spanning element, discard zeros, and form triple phases from the resulting current-field elements. Those operations have polynomial bit cost per anchor, since all linear systems are in the original degree and all stored coordinates have the above bound. More generally the per-node cost of acquiring the triples is part of the bound. Polynomially many polynomial-bit triples per node give quasipolynomial **total** work for this covered search, on successes and failures. The result takes no isometry of the original metric as an input condition. To obtain an unrestricted solver one must still prove that a generated plane meets a minimum on a complete path, or pay for the search outside all planes. Repeated fourth-point operations at one level also have to be charged. Their closure stays in the affine hull of their initial phases.
