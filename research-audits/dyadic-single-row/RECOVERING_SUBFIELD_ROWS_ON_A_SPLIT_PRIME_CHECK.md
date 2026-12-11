# Recovering a small-subfield row on a split prime check

Let \(n\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), and let \(r\ge2\) be fixed. Given a split prime \(P=(p,\zeta-a)\) and a row \(c\in\mathbb F_p^r\), \(c_r=1\), write \(H_P\) for the words \(w\in R^r\) satisfying \(\sum_i c_i w_i(a)=0\). Use squared coefficient length and write \(\mu\) for its nonzero minimum. The determinant scale \(g(H_P)\), the covolume to the power \(2/(nr)\), is \(p^{2/(nr)}\).

There is a deterministic algorithm that discovers a subfield lift of the modular row and computes all first words when the strict inequality (1) below holds. Its cost is \(2^{O(rd)}\operatorname{poly}(n,\log p)\) for the standard dyadic subfield of degree \(d\), with the tall-prime requirement \(d p^{4/n}<p^{2/d}\) for discovery. No field row, ideal class or coefficients of a minimum are supplied. One can try the standard dyadic degrees up to \(O(\log^2 n)\), and independent root rotations of the fixed number of lanes, in strict quasipolynomial time. The argument uses a shortest modular lift as in the earlier Gaussian search and accounts for arbitrary content ideals in the small field. [Optimizing Gaussian rows](BEST_GAUSSIAN_ROWS_ON_DYADIC_MODULES.md) · [Local normalization of nonprimitive rows](SUBFIELD_SLOPES_AT_ARBITRARY_INTEGER_MODULUS.md)

## Original words in the exact kernel

Take \(E=\mathbb Q(\zeta^{n/d})\) of degree \(d\) and \(P_E=P\cap O_E\). A lift is an \(E\)-line of forms with a representative \(b=(b_1,\ldots,b_r)\) whose reduction at \(P_E\), after dividing out its local content, is the projective row \([c]\). Write \(C=\sum_i b_iO_E\) for its fractional content ideal, \(S=\sum_i b_i\bar b_i\), and put
\[
 H(b)=\frac{(N_E S)^{1/d}}{(N_E C)^{2/d}} .
\]
This quantity is unchanged by common field scaling. Let \(Z=\{u\in O_E^r:\sum b_i u_i=0\}\), and let \(\nu\) be its first nonzero squared coefficient length. The test is
\[
                       H(b)\nu < p^{2/n}.                         \tag{1}
\]
For \(w\in H_P\), the value \(y=\sum b_i w_i\) belongs to \(C R P\). At \(P\) this follows by dividing by a local generator of \(C\) before reducing the row. At other primes ordinary integrality relative to \(C R\) suffices. For \(y\ne0\), ideal containment, Cauchy–Schwarz at each embedding, and AM–GM give
\[
    p^{2/n}(N_E C)^{2/d}\ \le\ |N_K y|^{2/n}
    \ \le\ (N_E S)^{1/d}\,q_0(w).
\]
Every word with \(\sum b_i w_i=0\) satisfies the original check, since the normalized local row is \([c]\). Write \(w=\sum_{j<n/d}\zeta^j w^{(j)}\) with the \(w^{(j)}\) in \(O_E^r\). The coefficient energies add, and the exact equation is equivalent to \(w^{(j)}\in Z\) for every \(j\). This makes the exact kernel an orthogonal sum of \(n/d\) identical copies of \(Z\). Under (1), \(\mu=\nu\) and every tie occupies just one copy. HNF and ordinary exact SVP in dimension \(d(r-1)\) recover \(\nu\). All ties in that dimension can also be listed in single-exponential time by exact CVP in the parity classes of \(Z\). Within any one parity class two distinct shortest vectors must be antipodal, since their midpoint would otherwise be a shorter nonzero integral vector. Rotating the resulting list through the packets gives the original ties.

## Finding the projective lift

Construct \(M_c=\{v\in O_E^r:v_i\equiv c_i v_r\bmod P_E\}\) and compute one ordinary shortest nonzero \(v\) in its coefficient metric \(q_E\), in dimension \(rd\). Suppose a lift \(b\) passes (1). The coefficient lattice \(O_E\) has covolume one. The scalar lattice \(C^{-1}\) with metric \(q_E(tb)=d^{-1}\operatorname{Tr}_E(t\bar t S)\) has squared determinant scale \(H(b)\). Minkowski thus supplies \(0\ne t\in C^{-1}\) with \(q_E(tb)\le dH(b)\). Every such integral \(tb\) satisfies the congruences for \(M_c\), even if its local reduction vanishes. Hence \(q_E(v)\le dH(b)\).

If \(v\) and \(b\) are independent, some two-by-two minor is nonzero and belongs to \(C P_E\). Its norm, bounded by the product of the two archimedean row lengths at each embedding, gives \(H(b) q_E(v)\ge p^{2/d}\). Since \(\nu\ge1\), the tall-prime requirement and (1) exclude this case. Thus \(v\) is proportional to \(b\). Also \(v\) cannot have all coordinates in \(P_E\), since any nonzero such vector has \(q_E(v)\ge p^{2/d}>dH(b)\). Verify its row, compute \(\nu,H(v)\), and test (1) with exact integer powers. Each failed trial costs the same as a successful one. The small-degree CVP and SVP calls use the single-exponential ordinary algorithms. [Ordinary exact SVP and CVP, Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

## Completing nonzero values of the row

One can also use the existing complete closed unary ball through \(5/2\) times its determinant scale. This variant inherits the quantum running time and success guarantees of that list algorithm. It certifies every first word when
\[
                    H(b)\mu \le (5/2)p^{2/n}.                      \tag{3}
\]
Here \(\mu\) is the unknown original minimum. The test after decoding is observable.

The image of the check lattice under \(b\) is exactly \(C R P\). Every \(y\) in that ideal has an integral lift because the \(b_i\) generate \(C R\). Locally at \(P\) the normalized row sends every such lift to zero modulo \(P\), so it belongs to \(H_P\). The orthogonal quotient metric on \(y\) is the unary weight \(1/S\). Its squared determinant scale is \(g_y=p^{2/n}/H(b)\). Use the unary list through the rational cutoff \(\lfloor(5/2)g_y\rfloor\). The floor is harmless because the source cost is integral and the image cost never exceeds it. [Complete unary ball algorithm](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For each nonzero listed value, expand its preimage equation in the \(n/d\) coefficient packets. HNF gives an actual lift and the solution in each packet is a coset of \(Z\). Use one exact CVP per packet to obtain the cheapest source lift. For the zero value use the nonzero minimum \(\nu\) of the kernel. Let \(U\) be the best of these attained original grades. If \(U\le(5/2)g_y\), every source word through \(U\) has its image in the list, and \(U=\mu\). A promised lift in (3) is found by the same shortest-vector search in \(M_c\) provided \(d(5/2)^2p^{4/n}<p^{2/d}\), using \(\mu\ge1\) in the minor comparison. Every failed row, list and lift is included in the time bound.

All ties of a certified minimum can be returned within the same asymptotic time. Revisit only values whose cheapest lift has cost \(U\). In a packet with two cheapest lifts, their difference has squared length at least \(\nu\), so that packet costs at least \(\nu/4\). As \(U\le\nu\), at most four packets for a winning nonzero value can have ties. Within one packet distinct cheapest lifts have different parities relative to one chosen lift modulo \(2Z\); their midpoint would otherwise be a cheaper lift. One CVP per parity therefore lists all choices, at most \(2^{d(r-1)}\). Their Cartesian product has size at most \(2^{4d(r-1)}\). This enumeration takes place after minimization. For (3) the right side of (2) below acquires a factor \((5/2)^{1/r}\), since one always has \(\mu\le\nu\).

For example take \(n=4,p=73,a=10,c=(2,1)\) and \(E=\mathbb Q\). The shortest modular lift is \(b=(2,1)\) up to sign, with \(H(b)=\nu=5\). The word \((-1-\zeta,-\zeta^3)\) has grade three and nonzero row value \(-2-2\zeta-\zeta^3\). No grade-one word passes the check. Within one lane two distinct signed coefficient units cannot cancel at \(a\), and between lanes their cancellation would require \(2\in\langle10\rangle\bmod 73\), which is false. Thus \(\mu=3\). The zero-value test (1) fails while (3) passes. Every minimizer in this example has nonzero row value.

An exhaustive check at \(n=4,p=1321,a=235,c=(3,1)\) also exercises the tied lifts. Each lane has 425 integer vectors through grade nine. Joining their two evaluation residues and filtering the total grade leaves the zero word and 24 words of grade nine. These have 16 distinct nonzero row values. Eight values have one cheapest lift and eight have two. Here \(\nu=10\) and \(H(b)\mu=90<(5/2)\sqrt{1321}\). At \(n=8,p=65537,a=64,c=(65282,1)\), the Gaussian lift \((1+i,1)\) instead gives \(H(b)=\nu=3\). Exhausting the 4,992 nonzero integral words through grade three leaves the 16 predicted zero-value words.

## A growing normalized minimum

One can obtain passing rows for any sufficiently tall \(P\), including a prime with the hidden cofactor described above. In rank two let \(2\le d=2^k<n/2\), \(\xi=\zeta^{n/d}\), and take
\[
       F_d=\prod_{j=0}^{k-1}(4+\xi^{2^j}),\qquad
       N=\left\lfloor(p^{2/n}/(100\cdot272^k))^{1/4}\right\rfloor .
\]
Choose \(p\) large enough that \(N\ge2\) and the discovery guard holds. Write the native row as \(c=(N F_d(a^{n/d}),1)\), where evaluation denotes substitution in the displayed product. The decoder needs only \(n,p,a,c\). One projective lift is \(b=(N F_d,1)\). Its integral kernel in the small field consists of \((y,-N F_d y)\).

The minimum of \(q_E(F_d y)\) for nonzero integral \(y\) is \(17^k\), attained on the signed roots. At a split \(y=u+\xi v\) into even and odd coordinates, one occupied child multiplies the child's energy by \(17\) after averaging over the two extensions. Two occupied children contribute at least \(9\) times the sum of their energies because \(|4+\xi|\ge3\). Thus they cost at least \(18\) times the child's minimum. In the Gaussian bottom layer \(|4+i|^2=17\). This also proves all the stated ties by induction. Adding \(q_E(y)\) gives \(\nu=1+N^2 17^k\).

For each layer of degree \(j=2,4,\dots,d\), the norm of its factor is \(4^j+1\). Hence the geometric mean of \(|F_d|^2\) lies between \(16^k\) and \(2\cdot16^k\); the logarithmic excess is at most \(\sum_{j\ge2}4^{-j}<\log2\). Since all conjugates of \(|F_d|\) are at least one, \(H(b)\le4N^2 16^k\). It follows that \(H(b)\nu\le8N^4 272^k <p^{2/n}\). Accounting for the floor in \(N\), the normalized native minimum is
\[
                     \frac{\mu}{p^{1/n}}=\Theta\bigl((17/16)^{k/2}\bigr).
\]
In particular the certificate can solve inputs whose normalized minima tend to infinity even with \(d=\Theta(\log^2 n)\). The original signed-word binomial calculation supplies the exact within-packet cost. [Binomial tower identity](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md)

## How far this test reaches

There is an upper bound on the normalized minimum of every passing input, even when the best projective lift is supplied. The map \(O_E^r\to C\) defined by \(b\) is onto. Give the image its orthogonal quotient metric, with weight \(1/S\) at each embedding. It has covolume \((N_E C)/(N_E S)^{1/2}\). The covolumes of this quotient and the integral kernel multiply to one, so \(Z\) has squared determinant scale \(H(b)^{1/(r-1)}\). For the ordinary Hermite constant \(\gamma_{d(r-1)}\), Minkowski gives \(\nu\le\gamma_{d(r-1)}H(b)^{1/(r-1)}\). Consequently (1) forces
\[
       \frac{\mu}{g(H_P)} < \gamma_{d(r-1)}^{(r-1)/r}.              \tag{2}
\]
In particular this test with logarithmic field degree cannot certify minima of order \(n\,g(H_P)\). At fixed \(r\), even \(d=n\) gives only \(O_r(n^{1-1/r})\) by the ordinary Hermite bound. This limit is specific to (1).

Such high minima occur for some rows at **every sufficiently tall split modulus**. Here is a direct count independent of how \(P\) was acquired. Put \(D=rn\) and \(B=(D/100)p^{2/D}\). Choose \(p^{1/D}\ge10\) and \(B<p^{2/n}\). A nonzero integral vector through grade \(B\) has some coordinate polynomial nonzero at \(a\bmod p\), by the field norm lower bound on \(P\). For a uniformly drawn row with \(c_r=1\), its incidence probability is at most \(1/p\). The number of integer points in the radius-\(\sqrt B\) ball is at most the volume after increasing the radius by \(\sqrt D/2\), by disjoint unit cubes. Since the unit-ball volume is at most \((2\pi e/D)^{D/2}\), the expected number of nonzero incidences is at most
\[
       \left[\sqrt{2\pi e}\left(\tfrac1{10}+\tfrac12p^{-1/D}\right)\right]^D
       < (0.63)^D .
\]
Thus almost all rows at such a modulus have \(\mu>B\); one may also require every \(c_i\ne0\), losing at most \((r-1)/p\) in the success probability. This applies to any modulus with the recoverable prime cofactor. Moreover one can take these marked examples as sources for the two-stage reduction. The pullback sandwich in that reduction changes the ratio of minimum to determinant scale by at most the ratio of its two metric factors. Thus there are actual compiler outputs outside (1) for every lift at every degree as \(n\) grows. The small-field search solves a checkable family and identifies why the cofactor promise alone cannot guarantee success for this row test. [Recoverable determinant cofactor on all fixed-rank inputs](A_RECOVERABLE_PRIME_COFACTOR_AT_EVERY_FIXED_RANK.md)

## Cost of listing all projected values

Even a choice of row made from the full input can leave too many individually affordable values for explicit enumeration. Let \(L\) be an ordinary Euclidean lattice of dimension \(D\) and nonzero squared minimum \(\mu\). Take any linear projection with discrete image \(Y\) of rank \(m>0\), measured in the orthogonal quotient metric. Write \(S\) for its integral kernel, of rank \(k=D-m>0\). Suppose \(S\) contains an orthogonal sum of lattices of rank at most \(b\), of finite index \(j\) in \(S\). Then
\[
 \#\{y\in Y:\|y\|^2\le\mu\}
 \ \ge\ \frac{(\mu/g(L))^{D/2}}{j\,m^{m/2}b^{k/2}} .           \tag{4}
\]
Every summand has squared minimum at least \(\mu\), hence covolume at least \((\mu/b)^{\dim/2}\) by Minkowski. Thus \(\operatorname{covol} S\ge(\mu/b)^{k/2}/j\). The covolume of \(Y\) is \(\operatorname{covol}L/\operatorname{covol}S\). Averaging translates of a radius-\(\sqrt{\mu}/2\) ball in \(Y_\mathbb R\) and subtracting one resident produces distinct image points of length at most \(\sqrt\mu\). The ball contains a cube of side \(\sqrt{\mu/m}\). Substituting its volume gives (4). This applies the same translated-ball counting method used for projected prefix syndromes. [Earlier projected-value count](SPARSE_SYNDROME_FIRST_MINIMUM.md)

The residents can be chosen in the open half-radius ball. Their pairwise differences have norm strictly below \(\sqrt\mu\). Thus the resulting list also has distinct residues modulo the projected image of \(L\cap S_\mathbb R^\perp\), since a nonzero orthogonal lift costs at least \(\mu\).

For the single row above, \(D=rn,m=n,k=(r-1)n,b=d(r-1)\) and \(j=1\). When \(\mu/g(H_P)\ge c_r n\), the image list through the true source minimum has size at least \(e^{-O_r(n)}(n/d)^{(r-1)n/2}\) for **every** projective lift of the specified kind. Each value has an integral lift. Ordinary packing bounds the number of source words through \(C\mu\) by \((1+2\sqrt C)^{rn}\). If \(n/d\) tends to infinity, taking \(C=c'_r(n/d)^{(r-1)/r}\) with a sufficiently small positive constant shows that an exponentially small fraction of the counted values can be lifted within that cost. Formula (4) counts the work of enumerating the full projected list. An algorithm that optimizes across the packet lift costs implicitly, or acquires one occupied value from source information, can avoid that enumeration. [Earlier half-projection count](NATIVE_GRAPH_HALF_PROJECTIONS.md)

For a row whose normalized reduction is independent of \(c\) at \(P\), its image on \(H_P\) is the entire content ideal \(C R\). Away from \(P\) this is the unconstrained image. At \(P\) the normalized row takes a unit value on the kernel of the check modulo \(P\), which proves equality locally. The quotient scale is \(1/H(b)\). One has \(H(b)\ge1\) by using any nonzero coordinate and its principal-ideal containment in \(C\). The same translated ball therefore supplies at least \((\mu/n)^{n/2}\ge c_r^{n/2}p^{1/r}\) individually affordable values on the high-minimum rows. This last estimate permits coefficients in the full field. It too leaves open selecting a winning residue using its actual lift cost.
