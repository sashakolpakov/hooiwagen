# A translated closest-vector target from three nearby phase readings

Let \(K=\mathbb Q(X)\), \(X^n=-1\), have dyadic degree \(n\ge8\). Put \(\iota X=-X,\ \sigma X=X^5,\ D=n/2,\ F=K^\iota\). The split native ideal is \(P=(p,X-\omega)\), with \(\omega\) of order \(2n\) modulo \(p\). We seek \(x\in c+P\) with coefficient squared distance \(q(x-t)\le B\) to a given rational center \(t\). Here \(c\in O_K\). The search can also minimize the true distance on each of the returned slices.

Round every coefficient of \(t\) to a nearest integer to obtain \(g\). The unknown \(z=x-g\) is integral with
\[
                  q(z)\le Q=(\sqrt B+\sqrt n/2)^2.
\]
An integer upper bound on \(Q\) suffices. The bit length of the denominator of \(t\) has no effect on this bound. For a coefficient \(a/(p^h d)\) of \(t\), with \(p\nmid d,\ h>0\), subtract \(b/p^h\) where \(b\equiv a/d\bmod p^h,\ |b|\le p^h/2\). Leave coefficients with \(h=0\) unchanged. This gives a \(p\)-integral probe center \(t_0\). All final distances and all rounding used in \(Q\) use \(t\).

Choose \(w=1\) or \(X\), and examine the three probe centers \(t_0+s w\) for \(s=0,1,2\). At a split root \(u\), a correct triple consists of the three images in \(\mathbb P^1(\mathbb F_p)\) of
\[
  [(x-t_0-sw)(u):\iota(x-t_0-sw)(u)]
\]
under one common unknown projectivity \(M\). The calibration can differ between the two \(5\)-cycles and between choices of \(w\); within a cycle and choice of \(w\) it is fixed at all three shifts. The triple must concern the same \(x\) at all three probes. A supplier may give lists of size at most \(\ell\) for each component. At a local base zero \([0:0]\) either omit the site or allow any component there. The nondegenerate branch below never encounters such a zero.

Write \(A=(x-t_0)(u)/w(u)\) and \(B_u=\iota(x-t_0)(u)/(\iota w)(u)\). Absorb the known factor \(w/\iota w=\pm1\) into \(M\), obtaining \(M'\). The measured triple is the value of
\[
                          h_s=M'\!\left((A-s)/(B_u-s)\right)
\]
at \(s=0,1,2\).

## A bounded absolute reading

When \(A\ne B_u\), this map of \(s\) is a projectivity. Its three values are distinct. Interpolating the projectivity at each candidate triple gives at most \(n\ell^3\) trial values of its value at infinity. On a correct triple this is the common marker \(M'(1)\). For a trial marker, apply one fixed projectivity sending it to infinity. On correctly marked triples the transformed readings satisfy
\[
                    H_s=\lambda(B_u-s)/(A-B_u)+\mu,
\]
where \(\lambda\ne0\) and \(\mu\) are the same on the entire cycle. Keep only triples whose transformed values are finite and affine in \(s\), with nonzero slope. From each such triple compute \(l=(H_0-H_1)^{-1}\). Then \(lH_0=B_u+\mu l\) and \(A=lH_0+(\lambda-\mu)l\). The output is an affine table for the integral absolute coordinate
\[
                 z(u)=a_u+\theta b_u,\quad
       a_u=(t_0-g)(u)+w(u)lH_0,\quad b_u=w(u)l,\quad \theta=\lambda-\mu .
\]
The coefficients are field symbols of at most \(\log_2 p\) bits. No denominator from the center enters the physical interpolation signal. Each cycle has one unknown \(\theta\); the algorithm eliminates it using starts and ends from that cycle.

## Pricing the actual affine slice

For any nonzero lag \(j\bmod D\), choose \(T\) distinct starts with a matched pair of table records at \(u\) and \(v=u^{5^j}\). At each impose on a field triple the hyperplane with normal
\[
                 (b_u a_v-b_v a_u,\ b_v,\ -b_u).
\]
It contains the true reduction of \((1,z,\sigma^j z)\). Each is a nonzero normal since \(b_u,b_v\ne0\). Intersect these inverse images in \(O_K^3\). Their index is \(p^T\) by splitting and CRT.

Use the least positive \(T\) with \(p^{2T}>(1+2Q)^{3n}\). Compute the canonical lattice filtration and use its entire prefix through normalized determinant \(\sqrt{1+2Q}\). This is a proper prefix because the full lattice has normalized determinant \(p^{T/(3n)}\). The canonical terms are invariant under the isometric action of \(X\), so their rational spans are \(K\)-spaces. The prefix contains the signal. If the signal projected nontrivially to the quotient, its \(n\) rotations there would be rationally independent by irreducibility, each of length at most \(\sqrt{1+2Q}\). By Hadamard they would give a sublattice of normalized determinant at most that threshold in a tail whose minimum normalized determinant is strictly larger. This contradicts the filtration slope bound. This use of the whole prefix permits several smaller independent terms. The fixed-rank quantum canonical-filtration computation and probability amplification may be used at each tested branch. [Canonical filtration algorithm, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

Any nonzero \(K\)-linear annihilator of the prefix gives a true affine equation \(a+bz+d\sigma^jz=0\). A genuine branch has \((b,d)\ne(0,0)\). Solve over \(\mathbb Q\), discard inconsistent systems, and intersect the resulting affine space for \(x=g+z\) with the original coset by integer normal form. The solution direction is zero or a single line over \(E_j=K^{\sigma^j}\): division of two nonzero solutions of the homogeneous equation gives an element of \(E_j\). Its rational dimension is at most \(2\gcd(j,D)\). Price the original rational CVP directly when this is small. For every nonzero \(j\), \(E_j\subset F\), so enlargement to one true affine \(F\)-line is also available. On that line the target is its ordinary metric projection and the fixed squared orthogonal distance must be added back. Word verification and the final cost always use the original \(c+P,t\).

If a cycle has at least \(\beta D\) matching nondegenerate triples, take \(L=\lceil 4/\beta\rceil\le D\). In cyclic intervals of length \(L\), the average number of matched sites is at least \(\beta L\). Each ordered pair of forward lag \(1\le j<L\) is counted in \(L-j\) intervals. Convexity of the binomial coefficient therefore gives some such \(j\) with at least \(\beta^2D/2\) matched starts. This suffices when \(\beta^2D/2\ge T\). Pricing the affine slice then costs \(2^{\operatorname{poly}(1/\beta)}\) times a polynomial in its written size, by fixed-dimensional exact integer CVP. The marker choices, distinct start subsets, and their local entries cost at most \(2n\ell^3 L\binom nT\ell^{6T}\) branches. Both failed and successful branches are included. Amplify the filtration algorithm across that many calls. For \(p\ge2^{n/4}\), polynomial \(B\), inverse-polylogarithmic \(\beta\), and quasipolynomial-size input lists this is quasipolynomial. The arithmetic on \(t\) has polynomial cost in its written bits.

If two correct readings at distinct shifts coincide, then \(A=B_u\), since otherwise the map is injective on \(\mathbb P^1\). This remains valid when the remaining shift yields a base zero. These sites give known affine equations on \((1,z,\iota z)\) because
\[
 z(u)- (w/\iota w)(\iota z)(u)
     =(t_0-g)(u)-(w/\iota w)(\iota(t_0-g))(u).
\]
The same \(T\)-site calculation yields an affine \(F\)-line in the physical variables, now without paired starts. A degenerate set thus admits a genuine conductor descent even when the rational dimension is large. If both \(w=1,X\) views are simultaneously covered at many sites, the sites degenerate for both have \((x-t_0)(u)=\iota(x-t_0)(u)=0\), since \(p\ne2\). Their exact reading is \(z(u)=(t_0-g)(u)\). Apply the same prefix calculation to \((1,z)\), now at \(p^{2T}>(1+Q)^{2n}\), obtaining the word. If at least \(\beta D\) sites have complete matched views for both directions, one of these exact-reading sites or one of the two nondegenerate sets has density at least \(\beta/3\). This gives a direct low-dimensional price subject to the corresponding thresholds.

## Keeping the physical winner fixed while changing the probe residues

Suppose \(c+P\) has a point through the input cap \(B\). All three or five probes can have the same **unique** closest point, even when the original target has several minima. The algorithm can prescribe their finite residues in advance.

Let \(R=\lceil\sqrt B\rceil+3\), let \(d_t\) be a common denominator of \(t\), set \(M=4R+5\), and put \(v=(1,M,\ldots,M^{n-1})\). Integer points in the radius-\(R\) ball about \(t\) have distinct integer \(v\)-scores: each coefficient of a difference has absolute value at most \(2R\), and the highest differing digit dominates all earlier digits. Choose
\[
              \eta=1/(64d_tR\lceil\|v\|_2\rceil),\qquad t_*=t+\eta v .
\]
The difference of two original squared distances belongs to \(d_t^{-1}\mathbb Z\), since \(q(t)\) cancels. Among points in the ball, changing the center to \(t_*\) changes each such difference by at most \(4R\eta\|v\|_2\le1/(16d_t)\). Among tied original minima it selects the largest \(v\)-score by a margin at least \(2\eta\). A further change in the center of norm at most \(\eta/(8R)\) changes any such difference by at most \(\eta/2\). Points outside that ball remain farther than the selected point by the triangle inequality, since the original minimum was within \(\sqrt B\) and the total perturbation has norm less than \(1/2\).

Select any desired base residue \(\tau\in O_K/pO_K\), for example the earlier \(t_0\bmod p\). Take \(H=1+pk\) large enough that \((p\sqrt n/2+2)/H<\eta/(8R)\). For each coefficient take \(b_i\equiv\tau_i\bmod p\) nearest to \(H(t_*)_i\). The physical centers
\[
             \sum_i (b_i/H)X^i+s w/H,\qquad s=0,1,2,\quad w=1,X
\]
all lie in the stability ball. They have residues exactly \(\tau+s w\) at every split site. Thus the previous formulas apply with base residue \(\tau\). The integer \(g\), radius \(Q\), and final distances still use \(t\). The bit lengths of \(M^n,H,\eta^{-1}\) are polynomial in the input size. The construction makes independent optimizer probes concern a shared original winner. The common calibration and sufficient agreement of their readings remain hypotheses.

### Independent phase-line suppliers and exact recovery

When the projective calibration differs between probe centers, the same stability construction can still be used with any algorithm that lists phase lines for one view at a time. Program three centers with residues \(g,\ g+1,\ g+X\bmod pO_K\). At those centers the projective observations of their shared optimizer \(x\) agree, at each regular site, with those of the integral words \(z,\ z-1,\ z-X\), respectively. All three have norm at most \(\sqrt Q+1\). Before calling a line supplier, directly check the possibilities \(x=g,g+1,g+X\). For every other \(x\), a correct output for each view gives the three affine lines
\[
        g+Fz,\qquad g+1+F(z-1),\qquad g+X+F(z-X).
\]
All contain \(x\). They cannot all coincide since then \(1\) and \(X\) would lie in the same one-dimensional \(F\)-space. Thus two meet in the single point \(x\). Enumerate cross-view pairs of returned lines, solve their rational affine intersection, and verify the resulting points against the original coset and distance. The correct views may use different calibrations, cycles, and positions. It suffices that each complete list is affordable and contains the corresponding line. This argument requires no further calls on a descendant. For example, an affine-calibrated supplier can use the scattered rectangle theorem on each bounded word separately, including its two axes; the same argument works with any separately established projective-calibrated line supplier. [Affine-calibrated line selector](AFFINE_CONDUCTOR_PHASE_READINGS.md)

For the original nonzero SVP one can apply this construction to ordinary affine CVPs without admitting zero. With \(\delta=1-X\), one has \((\delta^n)=(2)\) since the \(n\) dyadic conjugates of \(\delta\) generate the same norm-two ideal and their product is 2. Each quotient \(\delta^jP/\delta^{j+1}P\) has two elements. The complement of its zero class is the single affine coset \(p\delta^j+\delta^{j+1}P\), since \(p\) is odd and \(P\) is prime to \(\delta\). Every shortest word of \(P\) is outside \(2P\), so the \(n\) explicit cosets for \(0\le j<n\) contain all shortest words and exclude zero. Price distance to the original target zero on them, preserving the exact coset throughout. Only one minimizing coset and its three views must meet the supplier hypotheses to acquire an optimum. As usual, an incumbent alone does not certify emptiness of another unpriced coset. A guaranteed selector on a minimizing coset gives the correct smallest returned cost under that promise; a uniform implementation still needs its input coverage proof.

## Verified closest-vector instance

Take \(n=16,\omega=44,\ p=44^{16}+1\), a prime certified by the replay, \(c=0,\ B=4\), and
\[
 t=44+\tfrac47-2X+\tfrac35X^2+
                 \frac{p}{2^{321}+1}X^3+\frac{1}{p^4}X^4 .
\]
The last coefficient is removed in \(t_0\); the center has a 350-bit denominator coefficient. The table supplier is \(y=44+X\), outside \(P\). Evaluate the three ordinary \(w=1\) probe phases of this word, apply different projectivities on the two cycles, remove one site and alter one reading at a second site. These operations depend only on the displayed input and donor. The choice of donor and center was designed for this test.

The intended native \(x=44-X\) has the same even component as the donor. At every split site the donor's odd residual from \(t_0\) is three times the intended odd residual, because the odd part of \(t_0\) reduces to \(-2X\). For every even shift \(s\) this transforms the phase by the same projectivity \([A:B]\mapsto[2A-B:-A+2B]\). Thus a physically different word really supplies all the calibrated data. The decoder uses neither that homography nor the intended word.

The decoder obtains three trial markers from the observed triples. The input cap gives \(Q=16,\ T=2\). Each of the two surviving marker classes has six usable lag-one starts. For the finite computation, find an integral row \((a,b,d)\) proportional to the corresponding local normal at each tested site using exact LLL. If \(S=q(a)+q(b)+q(d)\) and \(k\) starts were used, certify it by \(((1+2Q)S)^n<p^{2k}\). Indeed \(a+bz+d\sigma z\) vanishes at all \(k\) primes. Cauchy–Schwarz at the embeddings and AM–GM give the displayed strict bound on its squared norm, so it vanishes in \(K\). This standalone certificate is sufficient when it passes. The canonical filtration supplies the stated asymptotic selector.

Both tests returned a genuine two-dimensional affine rational space. Each contained the native word \(44-X\), with exact squared distance
\[
         1+(4/7)^2+(3/5)^2+\bigl(p/(2^{321}+1)\bigr)^2+1/p^8.
\]
Independently \(P=(44-X)R\) by equality of indices, and every nonzero \(P\)-vector has length at least 43. Since the verified point has distance less than two, it is the unique closest vector. This fixture includes a known generator. It checks the physical calibration, both affine constraints, the \(p\)-primary target adjustment, and the original objective. For an arbitrary input there is no proved source of enough correct translated probe readings. [Exact replay](../code/experiments/translated_phase_probes.py)


The replay also checks the stability construction on a tied instance. For \(n=8,p=17,\omega=3\), put \(v=1+X+X^4\) and \(t=v/2\). The only native points among the eight closest ambient cube corners are \(0\) and \(v\); every other ambient point has squared distance at least \(7/4\). The three constructed probe centers have prescribed residues \(0,1,X\) and all select the same unique original optimum \(v\). This check uses the actual rational centers and physical distances.
