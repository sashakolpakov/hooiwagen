# Exact joint optimization when one Gaussian reading lies in a low-dimensional plane

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge2\), let \(i=X^{n/2}\), and use ordinary squared coefficient norm \(q_0\). Suppose \(2^t R^2\subseteq L\subseteq R^2\) is a full \(R\)-module given by an integral basis. This includes the native two-track graph \(y=Hx\bmod 2^tR\). Use physical energy \(q(x,y)=q_0(x)+q_0(y)\). For a supplied Gaussian row \(f(x,y)=a x+bX^j y\), with \(a,b\in\mathbb Z[i]\) not both zero, and a supplied rational affine \(k\)-plane \(V\subset R\otimes\mathbb R\), consider the physical words in \(L\) with \(f(w)\in V\).

**Theorem.** The public cap \(B_*\) defined below contains a shortest word of \(L\). At any specified \(0<B\le B_*\), the least nonzero physical word satisfying the plane condition through \(B\), or a certificate of emptiness there, can be computed deterministically in
\[
      (2+n)^{O(k)}(2+k)^{O(k+1)}\operatorname{poly}(\beta).
\]
Here \(\beta\) includes the written lattice, row and plane. The dependence on the numerical row coefficients, the plane coefficients and the dyadic index is through their bit lengths. Trying a supplied collection of planes and rows costs the sum of their individual bounds. If one contains a shortest word, the cheapest result is a shortest word of the original lattice. The last section gives a computable test for coverage by sparse readings.

The small-residue-family algorithm prices a plane of free input residues at the graph cap. A Gaussian reading can leave a large kernel of unfixed physical residues even on a single affine plane. The Gaussian-row algorithm prices each named reading in polynomial time and can enumerate readings in order of their marginal norm. The argument here optimizes all the amplitudes on the plane jointly, including all their integral completions. [Small residue families at the parent cap](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md) · [Gaussian rows and their individual fibers](BEST_GAUSSIAN_ROWS_ON_DYADIC_MODULES.md)

## Two exact scales

Align the second track by \(X^j\) and use the rotated module. Divide a common Gaussian gcd out of the row and pull \(V\) back under multiplication by that gcd. From now on \(f(x,y)=a x+b y\) is primitive. Put
\[
   S=a\bar a+b\bar b>0,\qquad g(x,y)=-\bar b x+\bar a y,
   \qquad v=(-b,a).
\]
The Gaussian Bézout identity gives \(f(R^2)=R\) and \(\ker f=Rv\). Write \(\pi=1-X\). Both \(f(L)\) and \(J=\{z:vz\in L\}\) are integral ideals containing \(2^tR\), so they equal \(\pi^hR,\pi^lR\) respectively. Compute their indices by integer normal forms. The exact sequence for \(f\) gives \(h+l=\log_2 [R^2:L]\). Define
\[
   D=2^{\lfloor h/n\rfloor},\quad P=2^{\lfloor l/n\rfloor},
   \quad I=[R^2:L],\quad B_*=2n\,2^{\lceil(\log_2 I)/n\rceil}.
\]
Since \(\pi^nR=2R\), \(DP>I^{1/n}/4\). Minkowski's cube bound in dimension \(2n\) gives \(\mu(L)\le 2n I^{1/n}\le B_*\), and \(B_*/(DP)\le16n\). All subsequent steps also work with any positive rational cap \(B\le B_*\).

Take the coefficient vectors
\[
       u=f(w)/D,\qquad z=g(w)/S .
\]
Then \(u\in\mathbb Z^n\), \(z\in S^{-1}\mathbb Z^n\), and the **full physical energy** is
\[
              q(w)=(D^2/S)\|u\|^2+S\|z\|^2.                \tag{1}
\]
The plane on \(u\) is \(D^{-1}V\). If two words have the same \(u\), their difference is \(v z'\) with \(z'\in J\subseteq PR\). Since \(g(v z')=S z'\), their \(z\)-coordinates are equal modulo \(P\mathbb Z^n\). This last property persists after projecting \(z\) to any prefix while retaining **all** coordinates of \(u\).

## Enumerating a bounded set of readings

Put \(r_0=P\sqrt S/(2\sqrt B)\) and \(T=\max(2,4B/(DP))\). The comparison \(r_0\le T\) uses rational squares. When it holds, every affordable input has
\[
          \|u\|\le \sqrt{SB}/D=2r_0 B/(DP)=O(n^2).
\]
Choose \(k\) ordinary coordinate positions on which projection of the plane is injective, by rational elimination. Enumerate the integers of absolute value at most \(\lfloor\sqrt{SB}/D\rfloor\) at those positions. Each tuple determines at most one possible \(u\). Recover it exactly and check integrality, the norm bound and attainability via \(f(w)=Du\) on \(L\).

For an attainable value, normal form gives one physical lift \(w_0\). All other lifts are \(w_0+vJ\), and their \(z\)-coordinates comprise \(g(w_0)/S+J\). The unary dyadic ideal decoder finds the closest point of that translate to zero in polynomial bit time. Equation (1) returns the cheapest full lift. At \(u=0\) use the shortest nonzero element of \(vJ\), of grade \(S\,2^{\lceil2l/n\rceil}\). Keep the least eligible word through the cap. [Unary ramified CVP and SVP](../../manuscript/src/dyadic-decoding/ramified.tex)

## Acquiring small affine hulls from the original joint lattice

Assume \(r_0>T\). For each prefix use the exact image of the affine lattice
\[
     \{(u,z): w\in L,\ f(w)\in V\}
\]
on **all** of \(u\) and the first \(j\) coordinates of \(z\). Affordability on this image uses (1) restricted to those coordinates. An attainable prefix can have a more expensive full completion.

Take \(d+1\) affinely independent affordable points of a prefix. The \(d\) differences from one of them have weighted lengths at most \(2\sqrt B\). Their full \(u\)-matrix has rank \(s\le k\). Select \(s\) independent \(u\)-rows and extend them to a nonzero square minor with \(d-s\) prefix \(z\)-rows. A unimodular integer change of the \(d\) columns places a basis of the integer kernel of the \(u\)-matrix in the last \(d-s\) columns. These columns have zero \(u\) and entries divisible by \(P\) in every \(z\)-row because each integer combination extends to an actual lattice difference with zero full reading. The top-left block of the resulting minor is nonsingular integral. The bottom-right block is \(P\) times a nonsingular integral matrix. The lower-left block can be rational. Thus the original minor has absolute determinant at least \(P^{d-s}\).

Scale its \(u\)-rows by \(D/\sqrt S\) and its \(z\)-rows by \(\sqrt S\). Hadamard's inequality on the **original differences** gives
\[
       (D/\sqrt S)^s(P\sqrt S)^{d-s}\le(2\sqrt B)^d,
       \qquad r_0^{\,d-2s}\le (4B/(DP))^s .
\]
Consequently \(d\le3s\le3k\), and \(s=0\) forces \(d=0\). Both scales in (1) enter this bound.

Compute the joint affine lattice of each prefix by rational normal forms from the written \(L,f,V\), clearing denominators first. At \(j=0\) its rank is at most \(k\). At each following step intersect the new **original** prefix lattice with the last computed affine hull times one unrestricted real coordinate. This intersection has rank at most \(3k+1\). It still contains every affordable point, since dropping the last coordinate decreases cost.

In integral lattice parameters, find one point in the restricted ellipsoid. Then find successive points outside the affine span of the collected witnesses. For each cleared linear equation of their span, test its two integer violations separately using a linear inequality and the same quadratic bound. If every test fails, the witnesses give the exact affine hull. An empty intersection at any stage certifies emptiness through the cap. The procedure needs \(O((k+1)^2)\) integer feasibility calls per prefix. At the final stage minimize the integer physical grade by binary search on the bounded lattice, including the two signs of a nonzero physical coordinate when zero must be excluded. Inverting the two-row transformation recovers the original word.

An affordable \(u\)-coordinate has absolute value at most \(\sqrt{SB}/D\), and an affordable \(S z\)-coordinate has absolute value at most \(\sqrt{SB}\). Thus each new hull can be stored from actual witnesses of polynomial bit length. Projections, intersections, lattice parametrizations and hull equations have polynomial bit length by the minor bounds for integer normal forms. An invertible coordinate minor bounds the integer parameters of each ellipsoid by numbers of polynomial bit length. These bounds use the original prefix data and the current witnesses at each stage. Fixed-dimensional convex quadratic integer feasibility takes \((2+k)^{O(k+1)}\operatorname{poly}(\beta)\) here. [Hildebrand and Köppe, bounded quasiconvex integer optimization](https://arxiv.org/abs/1006.4661)

## A full-energy certificate from both readings

Use the two orthogonal rows after primitive normalization. For either \(p=f,g\), put
\[
       m_p(k)=\min\{q_0(t):t\in p(L),\ |\operatorname{supp}t|>k\},
\]
with value \(+\infty\) for an empty set. This is polynomial-bit computable. Write \(p(L)=2^c\pi^bR\) with \(0\le b<n\). After removing \(2^c\), a leaf of the unary parity decoder has choices zero, odd nonzero and even nonzero, of least squared costs \(0,1,4\). Add a support-count state capped at \(k+1\), sum the children’s counts at a merge, and restore the scale \(4^c\). This gives exactly \(m_p(k)\).

Run the plane solver for every ordinary coordinate support of size at most \(k_f\) on \(f\), and of size at most \(k_g\) on \(g\), up to \(B_*\). This costs \(n^{O(1+\max(k_f,k_g))}(2+\max(k_f,k_g))^{O(1+\max(k_f,k_g))}\operatorname{poly}(\beta)\). An omitted word has physical grade at least
\[
                      \bigl(m_f(k_f)+m_g(k_g)\bigr)/S.
\]
If any returned incumbent has cost at most this number, the cheapest returned word is a global minimum. Equality permits additional unvisited ties. The certificate adds the exact support-constrained marginal lower bounds in the physical metric. The two marginal minimizing values need not share a lift. The theorem supplies no uniform low-dimensional winning plane or small support threshold for an arbitrary multiplier.

**Acquiring the best Gaussian certificate.** Fix \(0\le k_f,k_g<n\). For every relative lag and every \(0\le h_1,h_2\le\log_2 I\), require
\[
                f(L)\subseteq\pi^{h_1}R,\qquad g(L)\subseteq\pi^{h_2}R.
\]
On the written basis these are ordinary integral linear congruences in the four integer components of the unknown Gaussian pair \(a,b\). Conjugation in \(g\) is integer-linear. By normal forms, intersect the resulting coefficient lattice with each of the three nonzero pairs of residue classes modulo \(1+i\). In each nonempty intersection a four-dimensional CVP minimizes \(S\). A minimizing pair is primitive. A common nonunit divisor would be odd, and dividing by it preserves both pure dyadic inclusions and the same residue pair, while decreasing \(S\).

Compare any primitive Gaussian pair at its two actual exponents. The recorded row for this trial has no greater \(S\), and both image ideals are contained in the original two. Each support-constrained numerator can therefore only increase. Computing the actual numerators for the polynomial catalogue and comparing the rational ratios gives the **maximum** certificate value \(A\) over all lags and primitive Gaussian pairs of arbitrary height.

The maximizing row decides the true first-grade question through \(\min(A,B_*)\), including equality. Below \(A\) the two indicated sparse banks cover all words. At \(A\), an uncovered word must simultaneously attain both marginal minima outside the banks. For \(f(L)=D\pi^bR\), \(0\le b<n\), one has \(2DR\subseteq f(L)\). A word with \(k_f+1\) entries equal to \(2D\) gives \(m_f(k_f)\le4(k_f+1)D^2\). An uncovered tie then has at most \(4(k_f+1)\) nonzero entries in \(f(w)\), since \(f(w)/D\) is integral. Enlarge that one bank to \(\min(n,4(k_f+1))\) for the cutoff test. Finding a word through that cutoff and taking the least among the searched families gives an actual global shortest word. Exhaustion certifies that the global minimum exceeds the cutoff. The running time has the same form as for the original support thresholds.

## Supplied full-field rows with constant squared length

The joint plane algorithm and the two-reading certificate also work for supplied \(a,b\in R\) satisfying \(a\bar a+b\bar b=S\in\mathbb Q_{>0}\) when their integral content ideal \(C=aR+bR\) has 2-power norm. Both premises are testable by field arithmetic and integer normal forms. Write \(C=\pi^sR\). On the ambient module \(f\) has image \(C\), and its kernel is \(vC^{-1}\). Indeed a field-kernel vector has the form \(v z=(-b z,a z)\), which is integral exactly when \(zC\subseteq R\). On \(L\), \(f(L)\) is between \(2^tC\) and \(C\), while \(J=\{z:vz\in L\}\) is between \(2^tC^{-1}\) and \(C^{-1}\). Thus these are \(\pi^hR\) and \(\pi^lR\) with \(l\) possibly negative. Their relative indices give
\[
                  I=[C:f(L)]\,[C^{-1}:J]=2^{h-s}2^{l+s}.
\]
The definitions of \(D,P\), equation (1), and both inequalities on \(DP\) and \(B_*/(DP)\) still hold. Local kernel differences along \(z\) are in \(P\mathbb Z^n\) even for rational \(P\). The bottom-right block in the minor proof is still \(P\) times an integral matrix. All normal forms and the unary CVP can be evaluated after multiplying the fractional kernel by a rational power of two. This rescaling also gives the same formula \(S\,2^{\lceil2l/n\rceil}\) for the first nonzero word at zero reading, including \(l<0\). The complementary row has the same pure dyadic content \(\bar C=C\). The four-variable catalogue above concerns Gaussian coefficients.

For example \(a=1+2X,\ b=2-X\) give \(S=10\). Their ideal contains \(5=a+2b\), and reduction modulo \(5,\,X-2\) gives the zero ring because \(2^n+1=2\bmod 5\) for dyadic \(n\ge4\). Thus this is a primitive full-field pair. More generally a binary Golay complementary pair of dyadic length \(n\) has \(S=2n\). As \(S\in C\), every prime dividing \(C\) is dyadic, so the algorithm applies to each supplied pair. [Acquisition and coverage of complementary rows on native graphs](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md)
