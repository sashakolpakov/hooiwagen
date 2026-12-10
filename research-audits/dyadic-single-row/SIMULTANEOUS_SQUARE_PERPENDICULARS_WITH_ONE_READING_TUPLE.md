# Simultaneous square-norm perpendiculars from one tuple of readings

Let \(L\) be a positive integral unimodular lattice of ordinary dimension \(N\). Write \(q(x)=\|x\|^2\), \(L^\#=L\), and \(\beta\) for the original input length. Given \(N\) independent integral vectors of length at most \(12N\), there is a deterministic \(N^{O(k+1)}\operatorname{poly}(\beta)\) construction for \(1\le k\) and \(256(k+1)\le N\). It produces a menu of rational orthonormal \(k\)-frames. For every \(0\ne x\in L\) with \(q(x)\le N\), some frame is perpendicular to \(x\). Every unit vector produced has a positive denominator at most \(N^{32}\) in \(L\). Its primitive integral numerator has integer square norm. Minkowski's bound gives \(\mu(L)\le N\).

Each frame gives an **actual integral unimodular neighbor** in the original metric, a codimension-\(k\) ordinary section, and groups of at most \(N^{32k}\) elements for checking the original lattice. If even one neighbor in the menu has ordinary indecomposable blocks of rank \(O(\log^2 N)\), the original minimum and a word attaining it are computable in strict quasipolynomial time for \(k=O(\log N)\). This sufficient condition can be tested. Without it the perpendicular coverage and the finite-index statements still hold on every input.

For the fixed-rank marked unimodular problem the independent short vectors can be acquired and verified within the existing bounded-error quantum \(2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)\) preparation. Subsequent frame and congruence computations are ordinary. Recognition of the ordinary indecomposable blocks uses the ordinary orthogonal decomposition algorithm; a supplied verified small-rank orthogonal decomposition suffices as well. The one-direction construction, the earlier bank for a common perpendicular to several *given* directions, and the packet algorithms supply the underlying short-basis, four-dimensional and finite-index ingredients. Here the constructed directions are mutually perpendicular and occur together in one neighbor. [Short-basis preparation](SOURCE_PRESERVING_ROOT_BANK.md#a-polynomial-bank-spanning-each-perpendicular) · [One ordinary square perpendicular](UNIMODULAR_NEIGHBORS_ALONG_A_SUPPLIED_FIELD_LINE.md#an-ordinary-perpendicular-line-and-the-remaining-residue-condition) · [Short rational roots from four-dimensional spaces](SOURCE_PRESERVING_ROOT_BANK.md) · [Ordinary orthogonal decomposition](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L255-L259)

## Constructing all directions on a single trial

Take \(d=256(k+1)\) of the independent short integral vectors \(b_1,\ldots,b_d\). Enumerate the integer rows \(a\) in the box \(\|a\|_\infty\le\lceil12N^{3/2}\rceil\). For a covered word \(x\), the row \(a_i=\langle x,b_i\rangle\) occurs. All \(k\) directions on a trial will belong to the rational kernel of that single row, in these frame coordinates.

Suppose \(\ell<k\) directions have been chosen, with physical numerators \(z_j\in L\) and denominators \(s_j>0\) such that \(\|z_j\|=s_j\le N^{32}\). Append the \(\ell\) exact integer rows \((\langle z_j,b_i\rangle)_{i\le d}\) to \(a\). Their combined rank is \(h\le k\). Every row has ordinary Euclidean coefficient length at most \(N^{35}\) for sufficiently large \(N\), by Cauchy–Schwarz and \(d\le N\). The integral kernel in \(\mathbb Z^d\) has rank \(m=d-h\) and covolume at most \(N^{35h}\). Indeed its covolume equals that of the primitive row saturation, bounded by the product of the lengths of any \(h\) independent rows. This includes the zero-row case.

The nonzero Euclidean successive minima of the kernel are at least one. Minkowski's second theorem, using the cube of side \(2/\sqrt m\) in the unit ball, therefore gives
\[
 \lambda_4^{\,m-3}\le\prod_{i=1}^m\lambda_i
             \le (2\sqrt m)^m N^{35h}.
\]
Here \(m\ge d-k\), so \(35h/(m-3)<1\), and \((2\sqrt m)^{m/(m-3)}\le N^2\). Four rationally independent integral kernel vectors have coefficient sup-norm at most \(N^3\). Scan this box in dimension \(d\), retaining the first four independent kernel vectors. The physical images \(v_1,\ldots,v_4\) are independent, each of length at most \(12dN^4\le N^6\). Their four-by-four integral Gram \(H\) has entries at most \(N^{12}\) in magnitude.

The indefinite rational form \(c^tHc-s^2\) in five variables is isotropic by Meyer's theorem. Positivity of \(H\) forces \(s\ne0\). Cassels's small-zero bound gives an integral zero with
\[
       \max(\|c\|_\infty,|s|)\le [3(1+16N^{12})]^2\le N^{28}
\]
for sufficiently large \(N\). Scan the five-dimensional box, make \(s>0\), and append \(e=(\sum_i c_i v_i)/s\). This is a rational unit perpendicular to all earlier directions. Its physical numerator has length \(s\) by the exact norm identity. Dividing numerator and denominator by their common content is optional. If the integral numerator has content \(a\), integrality implies \(a^2\mid s^2\), hence \(a\mid s\). Thus the primitive numerator also has square norm. The same \(N^{32}\) invariant holds at every step. [Meyer and the explicit five-variable Cassels bound](SOURCE_PRESERVING_ROOT_BANK.md#four-dimensional-calculation)

There are \((2\lceil12N^{3/2}\rceil+1)^d\) reading rows. On each row the next unit requires at most \((2N^3+1)^d\) candidate coefficient vectors, a fixed-dimensional \(N^{O(1)}\) scan, and polynomial matrix work. Choose one successful unit at each step; the uniform estimate applies to every previous choice. Thus the work per row is \(kN^{O(d+1)}\operatorname{poly}(\beta)\), with no product of \(k\) branching costs. The physical vectors are formed directly in the original short frame. Its original binary input length enters with a fixed polynomial exponent. Absolute small dimensions can use ordinary fixed-dimensional search. The quantitative assertion concerns \(d\le N\), which holds eventually for \(k=O(\log N)\).

## Adjoining several rational units

Put \(W=\operatorname{span}_{\mathbb Q}(e_i)\), \(U=\bigoplus_i\mathbb Ze_i\), \(A=L\cap W\) and \(B=L\cap W^\perp\). Compute
\[
  C=\{v\in L:\langle v,e_i\rangle\in\mathbb Z\ \text{for all }i\},
       \qquad E=C+U .
\]
All are ordinary lattices computed by HNF, duals and saturated rational linear kernels in the original coordinates. The finite pairing
\[
             L/C\ \times\ U/(U\cap L)\longrightarrow\mathbb Q/\mathbb Z
\]
is perfect. The two annihilators are zero by the definition of \(C\) and by \(L^\#=L\); the two injections into the respective finite character groups imply equality of orders. The common order \(I\) is at most \(\prod_i s_i\le N^{32k}\), because \(s_i e_i\in L\). Since \(U\) is integral, \(U\cap C=U\cap L\). The lattice \(E\) is integral and has covolume \([L:C]/[E:C]=1\). Also \(C=L\cap E\), and
\[
        [L:C]=[E:C]=I,\qquad E=U\perp E',\qquad B\subset E'=E\cap W^\perp .
\]
Indeed subtracting \(\sum_i\langle z,e_i\rangle e_i\) is an integral projection on \(E\). The finite group \(E'/B\) embeds in \(E/C\), so its order is at most \(I\). More precisely \([E':B]=\operatorname{covol}(A)\), since \(E'\) is unimodular and primitive perpendicular sections \(A,B\) of a unimodular \(L\) have equal Gram determinants. For the latter identity, projection onto \(W\) gives \(A^\#\), and \(L/(A\oplus B)\) projects bijectively both onto \(A^\#/A\) and, on the other side, onto \(B^\#/B\).

The section \(A\) need not be contained in \(U\). For example in \(\mathbb Z^3\) use \((3,4,0)/5,(-4,3,0)/5\). Here \(A=\mathbb Z^2\), \(B=\mathbb Ze_3\), \(I=5\), and \(E=U\perp B\). Adjoining the units through \(C\) avoids any assumption of a simultaneous direct product of cyclic line discriminants. The resulting neighbors and perpendicular sections need not carry the original field mark.

## Exact optimization from a usable neighbor

Let \(F=\bigperp_{i=1}^t F_i\) be integral, let \(C_1\subset F\) have finite quotient \(G\), and take a rational shift \(v\) in its real span. HNF supplies each image \(G_i\) of \(F_i\) and fibers over \(a\in G_i\), which are translates of \(K_i=F_i\cap C_1\). For every such fiber solve exact CVP in \(K_i\) against \(-\operatorname{pr}_{F_i}v\), after subtracting the representative. Record a minimizing word and its squared cost in the physical shifted metric. Joining the tables by addition in \(G\) and minimization of the sum of costs gives the minimum on \(v+C_1\). A zero-syndrome nonzero alternative at \(v=0\) uses SVP in \(K_i\). One additional flag and predecessor pointers retain the least nonzero word. The local exact CVP/SVP work is \(2^{O(b)}\) times a polynomial bit factor per entry for \(b=\max_i\operatorname{rank} F_i\). The joins take \(O(t|G|^2)\) arithmetic operations. This prices one optimum even if a local fiber has many ties. [Earlier packet CVP and nonzero flag](THETA_FORWARD_ON_PRIME_MODIFICATIONS_OF_SMALL_PACKETS.md)

Taking \(F=E'\), \(C_1=B\), \(v=0\) solves the perpendicular search when the blocks of \(E'\) are affordable. There is also a forward test independent of which word the branch retained. Enumerate the \(I\) representatives \(v\) of \(L/C\) with \(0\) representing \(C\). Use the same algorithm with \(F=E,\ C_1=C,\ G=E/C\) on every \(v+C\). Only the zero representative can give the zero physical word. Together the cosets are exactly \(L\); the best verified nonzero result is its true minimum. The total additional cost on this neighbor is
\[
      O\bigl(t I^2\,2^{O(b)}+t I^3\bigr)\operatorname{poly}(N,\beta).
\]
In particular one successful small-block neighbor suffices even when no original first was perpendicular to its unit frame. Acquiring or verifying the decomposition and the HNF inclusions is part of the procedure. The complete candidate menu, its bounded-error decomposition calls with amplified joint success probability, and this final optimization all fit \(2^{O_r(\log^2(2N))}\operatorname{poly}(\beta)\) for the stated \(k,b\). Solving just a measured set of small-block perpendicular sections also suffices under a separate promise that one of them contains a first.

## A limitation at linear minimum

Write \(J=[E':B]\), and order the ranks of the \(t\) ordinary indecomposable components of \(E'\) as \(b_1\le\cdots\le b_t\). Each component is integral unimodular. With \(h=\lfloor\log_2 J\rfloor+1\), if \(h\le t\), take a shortest vector in each of the first \(h\) components. Two of the \(2^h\) subset sums agree in \(E'/B\). Their nonzero difference belongs to \(B\subset L\); orthogonality and the unimodular Minkowski bound give
\[
               \mu(L)\le\sum_{i\le h}b_i\le h(N-k)/t .
\]
Thus \(\mu(L)\ge cN\) implies \(t=O_c(1+k\log N)\), also when \(h>t\). At least one component has rank \(\Omega_c(N/(1+k\log N))\) for \(k=O(\log N)\). The construction guarantees simultaneous square perpendiculars on such inputs; the small-block algorithm does not furnish their unrestricted minimum.

There is also a lower bound on the residue computation itself. The rank-\(k\) section \(A\) has minimum at least \(\mu(L)\), and its squared determinant scale is \(J^{2/k}\). Minkowski thus gives
\[
                       [E':B]=J\ge\bigl(\mu(L)/k\bigr)^{k/2}.
\]
On a linear-minimum family at \(k=\Theta(\log N)\), this group already has \(\exp(\Omega(\log^2 N))\) elements. For \(\log N\ll k\le N^{1-\epsilon}\) with fixed \(\epsilon>0\), enumerating every residue would exceed strict quasipolynomial time for any rational unit frame of that size. The estimate leaves open a computation that handles the group without enumerating its elements.
