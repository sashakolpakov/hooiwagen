# Exact search by periodic shifts on a path Gram

Alexander Kolpakov

Let \(G\) be an integral positive definite tridiagonal Gram of dimension \(D\). Given a rational center \(c_0\), the algorithm finds the two cheapest distinct integer words for \((x+c_0)^{\mathsf T}G(x+c_0)\), allowing equality of their costs. At \(c_0=0\) the second word is a shortest nonzero vector. The exact number of residue scans for the best interval tree is computable before solving an affine subproblem.

For fixed cyclotomic rank a polynomial-bit reduction takes every marked input to such a Gram in the same dimension and transports any shortest word back. Its general construction can break source ties. The canonical unitary unary construction gives an integral unimodular isometry. Earlier finite separator searches learn periods of local tables. Here the two exact affine shifts and their common period come directly from the written Gram. [Path reduction and exact canonical chart](POLYNOMIAL_BIT_PATH_CHARTS.md) · [Earlier finite abelian separator tables](../../ABELIAN_SEPARATOR_RECOVERY.md)

## Computing the search tree

Write \(G_I=G_{I,I}\) on a nonempty contiguous interval \(I\). Assigning arbitrary exterior integers leaves the conditional center in a translate of
\[
 H_I=\big(G_I^{-1}G_{I,I^c}\mathbb Z^{I^c}+\mathbb Z^I\big)/\mathbb Z^I,\qquad
 h_I=\frac{\det G_I}{[\mathbb Z^I:G_{I,*}\mathbb Z^D]} .
\]
Multiplication by \(G_I\) identifies the group with the row image modulo \(G_I\mathbb Z^I\). At most two exterior columns are nonzero. The translate has representative \(G_I^{-1}(Gc_0)_I\).

A pivot \(j\in I\) leaves the two intervals strictly to its left and right. Discard empty children. For each child \(s\) set \(a_s=G_s^{-1}G_{s,j}\), and let \(P_{I,j}\) be the least positive integer making every \(P_{I,j}a_s\) integral. With no child use \(P=1\). Compute \(h_I\) by Hermite normal form and \(P_{I,j}\) by rational inversion and least common multiples. The optimum number of residue scans obeys
\[
 W(\varnothing)=0,\qquad W(I)=\min_{j\in I}\{h_I P_{I,j}+W(I_{<j})+W(I_{>j})\}.
\]
There are \(O(D^2)\) intervals and \(O(D^3)\) candidate pivots. Determinant bounds give polynomial bit length throughout this preliminary calculation. Store a minimizing pivot for each interval.

## Two cheapest witnesses in a shifted lattice

At an interval use the coordinatewise fractional part \(c\) as the table key. Subtract the discarded integer parts from the stored words when lifting a result. For the chosen pivot let \(t=x_j\) and \(\delta=1/(G_I^{-1})_{jj}\). Completing squares gives the exact objective
\[
 \delta(t+c_j)^2+\sum_s\big\|x_s+c_s+a_s(t+c_j)\big\|_{G_s}^2 .
\]
The child words can be chosen independently after fixing \(t\). Both offsets shift by integral vectors when \(t\) increases by \(P_{I,j}\), so both lists of child costs repeat together. For each residue \(u\bmod P_{I,j}\), put \(b=\lfloor(-c_j-u)/P_{I,j}\rfloor\). Use the two values \(u+P_{I,j}b\) and \(u+P_{I,j}(b+1)\). Any other value in this class admits two distinct pivot values with no greater scalar cost and identical child minima. Combine the two cheapest distinct witnesses from each child, restore their integer shifts, and keep the two cheapest distinct full words. Omitting a third child witness cannot improve the second cost. The proof permits arbitrary choices among ties. With no children this is nearest-integer rounding plus a second distinct integer.

Before fractional reduction write \(G_I c=(Gc_0)_I+G_{I,I^c}u\) with actual exterior integers \(u\). Restricting this identity to a child gives \(G_s(c_s+a_s c_j)=(Gc_0)_s+G_{s,I^c}u\). Adding the pivot supplies the remaining exterior contribution. Changing the parent representative by an integer just reindexes the pivot and each child word. Thus every key belongs to the indicated translate.

Conversely the root has its one attainable key. If the procedure reaches every key at a parent, take any prescribed exterior assignment for a child. Its parent key is reached and the scan includes the assigned pivot residue, adjusted by the integer part discarded at the parent. A different representative of that residue gives the same fractional child key. Induction proves that **every one of the \(h_I\) keys is actually queried**, including when identical subproblems are cached. Thus \(W\) is the number of scans and \(W\,\mathrm{poly}(D,\text{input bits})\) bounds the bit running time. Keys and pivot representatives have polynomial bit length by the determinant bounds. For each normalized center, the two trial words \(0,e_1\) bound the second optimal cost, and the inverse diagonals bound the coordinates of the witnesses. Integer shifts in the recursion also have polynomial bit length.

One may instead stop at designated small leaves of size \(s\), paying \(2^{O(s)}h_I\,\mathrm{poly}(\text{bits})\) per leaf. For each center compute one closest word \(w\) by exact CVP. A second distinct cheapest word differs from \(w\) modulo \(2\mathbb Z^s\), since an integral midpoint would be strictly cheaper than that second word. Take the least among the exact closest words in the other \(2^s-1\) parity classes. This includes ties. [Exact low-dimensional CVP](https://doi.org/10.1137/100811970)

## When the periods help and when they grow

For a unit upper bidiagonal basis \(V\) with arbitrarily large binary superdiagonal entries, \(G=V^{\mathsf T}V\) has a right-to-left tree with every \(h_I=P_{I,j}=1\). Its prefixes are unimodular. Thus \(W=D\) even when coordinates of a shortest word have bit lengths adding along the chain. In dyadic dimension, \(V^{-1}J_0V\) gives the ordinary cube its integral cyclotomic mark, with \(J_0\) the negacyclic shift.

On an integral unimodular path Gram the full row image on every interval is \(\mathbb Z^I\). Thus \(h_I=\det G_I\). Write \(\mu\) for the true squared minimum. The coordinate sublattice of any size-\(k\) interval has squared minimum at least \(\mu\). Minkowski's cube bound in dimension \(k\) gives \(h_I\ge(\mu/k)^k\).

For growing \(\mu\) and leaves smaller than \(\mu/4\), follow the larger child until its size first becomes at most \(\mu/2\). Such a node exists since \(\mu\le D\). Its size is at least \(\mu/4-1\). Hence the exhaustive algorithm evaluates \(2^{\Omega(\mu)}\) distinct conditional shifts at that node. This holds simultaneously for every pivot tree and every integral unimodular path presentation of the lattice. There are polynomial-bit canonical unitary inputs with \(\mu=\Omega(D)\). Their shifted tables rule out a uniform quasipolynomial bound for this traversal. Incumbent pruning, implicit evaluation, changes of metric and selective visits require a separate analysis. [High-minimum canonical inputs](../../IDEAL_CLASS_MINIMUM.md) · [Related coordinate-width bound](NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md)

The executable replay compared two distinct returned witnesses against exhaustive enumeration on 20 centered and translated problems of dimensions one through four. The dimension-eight marked shear with superdiagonal magnitude \(2^{35}+1\) took eight residue scans and returned squared minimum one. The \(A_7\) path took 28 scans and returned squared minimum two. Every case checked actual scans against the predicted optimum. [Executable replay](../../../code/research-audits/dyadic-single-row/check_periodic_path_separators.py)

Grouping parents with a common cycle of joint child offsets reduces the work per pivot to \((h_I+h_{I\setminus\{j\}})\mathrm{poly}(\text{bits})\). The second term counts jointly attainable child offsets. Within each cycle all parents share one lower envelope of parabolas; storing witness identities also gives the second distinct word at a tie. The implementation above tests the individual residue scans. [Batched search and proof](PERIODIC_PATH_BATCHED_ENVELOPES.md)

## Distinct table values on unimodular inputs

Even a table storing only distinct minimum energies has exponential size at the indicated node on the high-minimum inputs. Work at the homogeneous source center. On an interval \(I\), the two exterior boundary columns generate \(H=G_I^{-1}\mathbb Z^I/\mathbb Z^I\) after multiplication by \(G_I^{-1}\), hence its exponent \(e\) satisfies \(e^2\ge |H|\). The pairing \(b(z,w)=z^{\mathsf T}G_Iw\bmod1\) on \(H\) is nondegenerate, by duality. The quadratic value \(q(z)=b(z,z)\) is the fractional part of the minimum at \(z\), since each translated lift changes its energy by an integer.

For each \(p^a\Vert e\) a \(p\)-primary element of order \(p^a\) has a pairing of order \(p^a\) with another \(p\)-primary element. The equality \(q(z+w)-q(z)-q(w)=2b(z,w)\) shows that one of these three quadratic values has denominator divisible by \(p^a\) for odd \(p\), and by \(2^{a-1}\) at two. Elements in different primary subgroups pair to zero. Their sum therefore has a quadratic value of denominator \(m\ge e/2\). For this element \(z\), the shifts \(tz\) for \(0\le t\le\lfloor\sqrt{m-1}\rfloor\) give distinct fractional parts by comparing integer squares less than \(m\). Thus the true minimum function on the interval assumes at least a constant times \(|H|^{1/4}\) distinct values. Equality-merging and sign symmetry cannot make this value list quasipolynomial on the high-minimum family. A succinct formula can take exponentially many different values.

Counting all unit squares strengthens the lower bound to \(|H|^{1/2-o(1)}\) as \(|H|\) grows. The squaring kernel on units modulo \(m\) has at most \(2^{\omega(m)+1}\) elements, by the solutions to \(t^2=1\) on each prime power. Also \(\varphi(m)\ge m/(\omega(m)+1)\): the \(j\)-th distinct prime is at least \(j+1\), and the corresponding Euler factors telescope in the lower bound. The same ordering gives \(m\ge(\omega(m)+1)!\). The number of unit squares is consequently \(m^{1-o(1)}\). At a prefix or suffix interval the boundary has at most one column, so \(H\) is cyclic. Nondegeneracy forces the self-pairing of a generator to have exact denominator \(|H|\), yielding \(|H|^{1-o(1)}\) distinct values there.

The fractional part itself costs polynomial bit time from one specified center. At the homogeneous root, writing \(F_s(t)=\min_x\|x+a_st\|_{G_s}^2\) for each child gives
\[
 \delta t^2+\sum_s F_s(t)
 =G_{jj}t^2+\sum_s\big(F_s(t)-t^2a_s^{\mathsf T}G_sa_s\big).
\]
Each parenthesized term is an integer because \(G_sa_s=G_{s,j}\) is integral. At cap \(B\), an affordable \(F_s(t)\) has only \(\lfloor B\rfloor+1\) possible integer parts even when its fractional parts are all different. A count of distinct energies does not exclude a compressed algorithm joining their integer parts at a common pivot. Such an algorithm must compute which residues take each integer part and account for their intersections.

## A simultaneous sign test in the all-input chart

In a connected path with strictly negative edges, every shortest word has connected support and a common sign there. Disconnected support splits its energy into positive summands, while opposite signs across an occupied edge strictly improve under taking absolute values. Each marked rotation is itself shortest. Consequently the sign test applies to all rotations of the same proposed word.

On the all-input cyclic chart from (2) of the path reduction, the test holds automatically on a much larger set. Let \(v\in V\) be nonzero with \(\|v\|_\infty<1\), choose the final signed basis column \(-y\), and put \(t=-Qv_{D-1}\). Unit progression steps give \(t\ne0\): if \(v_{D-1}=0\) the word is integral. Choose its sign so \(t>0\). The earlier path coordinates are integers obeying
\[
 x_0=v_0+y_0t,\qquad x_i=a_{i-1}x_{i-1}+v_i+y_it \quad(1\le i\le D-2).
\]
All \(y_i>0\), so \(x_0\ge0\) and \(x_i\ge a_{i-1}x_{i-1}\). Together with the last coordinate \(t\), the occupied coordinates form a positive suffix. This holds simultaneously for all rotations since the physical action is a signed permutation and preserves \(V\) and the open cube.

For a concrete instance take \(F=sI+J_0\), \(V=F^{-1}\mathbb Z^n\) and integer \(s>1+\sqrt n\). Its cyclic index is \(Q=s^n+1\); the image of each coefficient axis generates the quotient because \(\zeta=-s\bmod F\) and \(s\) is invertible modulo \(Q\). The inverse circulant progression has unit steps at every coordinate. Each nonzero binary source word \(u\) gives \(\|F^{-1}u\|_2\le\sqrt n/(s-1)<1\). Thus at least \(2^n-1\) distinct words satisfy the simultaneous suffix test. For sufficiently large \(s\) and \(n\ge2\) these include nonminimal words, by comparing weights one and \(n\) with the singular bounds \(s\pm1\). Their individual energies can still be compared once supplied.

### The canonical unitary isometry at its native cutoff

In the canonical chart (1), let \(n\ge8\) be dyadic and \(q>1\). Write \(I'=B/\bar B\), where \(B\) is the kernel of evaluation at \(\rho\bmod q\). Use its signed final column \(-y\), with \(a\in[1,q-1]\) representing \(\rho^{-1}\bmod q\) and \(0\le t<q^2\) representing the lift in (1). Put \(L_0=t a^{n-2}\). For a physical coefficient vector \(x\in I'\) and its integral path coordinates \(z\), set \(w_j=z_j\) for \(j<n-2\) and \(w_{n-2}=qz_{n-2}\). The last coordinate is \(z_{n-1}=-q x_{n-1}\). Substitution in the bidiagonal basis gives
\[
 a^{-j}w_j=\sum_{h=0}^j a^{-h}x_h
      - L_0 x_{n-1}\sum_{h=0}^j a^{-2h}
 \qquad(0\le j\le n-2).
\]
Cauchy–Schwarz bounds the first sum by \(\|x\|_2(\sum_{h=0}^j a^{-2h})^{1/2}\) in absolute value. Hence \(L_0|x_{n-1}|>\|x\|_2\) forces every path coordinate to have the strict sign of \(-x_{n-1}\). [Canonical basis and lifting equation](POLYNOMIAL_BIT_PATH_CHARTS.md#an-exact-isometry-on-every-canonical-unitary-unary-input)

The chart itself gives \(L_0/q>2\sqrt n\). Indeed \(\rho\) has order \(2n\) modulo every prime divisor of \(q\), so \(a\ge2\). Since \(t\equiv a\bmod q\), either \(t\ge q+a\), giving \(L_0/q>2^{n-2}\), or \(t=a\). In the second case \(qy\) represents \(\sum_{j=0}^{n-1}a^{n-1-j}X^j\), which vanishes modulo \(q^2\) at the lifted root \(\widehat\rho\). Multiplying by \(a-\widehat\rho\) gives \(q^2\mid a^n+1\). Thus \(L_0/q\ge a^{n/2-1}/\sqrt{1+a^{-n}}>2\sqrt n\) for \(n\ge8\).

**Nonintegral words.** Every \(x\in I'\setminus R\) with \(\|x\|_2^2\le n\) passes a stronger test. After reducing its common denominator to \(q'>1\), its fractional coordinates have numerators congruent modulo \(q'\) to a fixed unit times \(\rho^j\), by column (1). Every coordinate has magnitude at least \(1/q\). Their magnitudes are pairwise distinct because equality up to sign would give \(\rho^{j-k}=\pm1\) modulo a prime dividing \(q'\) for \(0<|j-k|<n\). Apply the sign inequality to each rotation and orient it to be positive. The resulting \(n\) vectors form a **strict coordinatewise chain ordered by their last path coordinate**. In fact those last coordinates are the distinct \(q|x_j|\). Subtract any two oriented physical rotations. The difference has norm at most \(2\sqrt n\) and its final physical coordinate has magnitude at least \(1/q\). Applying the same inequality to the difference gives strict ordering in every path coordinate.

**Integral words.** The public squared cap \(B_*=\min(n,1+a^2)\) covers the first minimum by unimodularity, Minkowski's cube bound and \(1-aX\in B\). Every nonzero integral \(x\in I'\) through this cap also passes the common-sign and connected-support test on every rotation. To see this, \(I'\cap R=B\) since \(B\) and \(\bar B\) are coprime. On a rotation with \(x_{n-1}\ne0\) the sign inequality applies directly. Otherwise put \(w_{-1}=0\). The recurrence reduces to \(w_j=aw_{j-1}+x_j\). If every \(|x_j|<a\), the first nonzero \(w_j\) and all subsequent entries through \(n-2\) have the same strict sign, by integrality. If some \(|x_j|\ge a\), the cap leaves a coefficient of magnitude \(a\) and at most one further coefficient of magnitude one. A lone coefficient of magnitude \(a\) cannot vanish at \(\rho\). The binomial relation at \(\rho\), together with \(a\equiv\rho^{-1}\bmod q\) and the order \(2n\), forces a signed rotation of \(1-aX\). With its last physical coefficient zero this is a single occupied path site. Consequently the simultaneous sign and interval test retains the entire nonzero ball through \(B_*\). The strict chain assertion above concerns the nonintegral sector.
