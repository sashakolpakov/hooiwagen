# Linear and semidefinite lifts of marked quadratic profiles

Alexander Kolpakov

There are explicit free rank-two dyadic modules of degree \(n\) for which an exact linear extended formulation of the Hermitian profiles in one entire physical ball requires \(2^{\Omega(\sqrt n)}\) inequalities. An exact semidefinite lift requires a positive semidefinite matrix of order \(2^{\Omega(n^{1/13})}\). A second construction gives the same bounds for simultaneously minimizing positive marked quadratic forms near one fixed physical Gram, when the sought vector must lie outside one specified marked line.

Write \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\), and use squared coefficient norm \(q_0\). For \(x,y\in R\) keep the actual quadratic Hermitian profile
\[
       H(x,y)=(x\bar x,\ x\bar y,\ y\bar y).
\]
It is invariant under simultaneous multiplication by every signed power of \(X\). A real linear objective on this profile gives a marked quadratic form. All coefficient readings below are in the standard signed power basis.

## A face of the full physical ball

For any \(s\ge3\), take an odd prime \(s\le p<2s\), and define \(a_i=2pi+(i^2\bmod p)\) for \(0\le i<s\), using residues in \([0,p)\). Choose the smallest dyadic \(n>2\max_i a_i\). Thus \(n=\Theta(s^2)\). All positive differences \(a_i-a_j\), \(i>j\), are distinct. Indeed equality of two differences first gives equality of the index differences since the discrepancy from the residue terms is strictly smaller than \(2p\). Reducing the equality modulo \(p\) then gives equality of the index sums modulo \(p\), which determines both indices. All differences are less than \(n/2\), so a negative difference cannot interfere with a positive coefficient reading. Put \(S=\{a_i\}\).

Consider the convex hull \(P\) of \(H(x,y)\) for **all** nonzero integral words satisfying
\[
               q_0(x)+(s+1)q_0(y)\le 2s+1.
\]
The valid bound \(q_0(y)\le1\) exposes a face at equality. There \(y\) is a signed root, and \(z=x\bar y\) has the same coefficient norm as \(x\). The following linear objective on \(H\) is nonnegative on that face:
\[
 q_0(x)-\sum_{j\in S} z_j
     =\sum_{j\in S}z_j(z_j-1)+\sum_{j\notin S}z_j^2.
\]
Its zero set is precisely \(z=\sum_i b_i X^{a_i}\) with \(b_i\in\{0,1\}\). Every such word satisfies the cap with \(y=1\). A face of a face of a polytope is a face, so these profiles define a face of \(P\).

On this face the coefficient of \(x\bar x=z\bar z\) at \(a_i-a_j\), \(i>j\), is \(b_ib_j\). The \(a_i\) coefficient of \(x\bar y\) gives \(b_i=b_i^2\). The face therefore projects exactly onto the correlation polytope \(\operatorname{CORR}_s=\operatorname{conv}\{bb^\top:b\in\{0,1\}^s\}\). In fact the retained coordinates determine the whole profile linearly, up to the fixed \(y\bar y=1\).

Taking a face by adding equalities and applying a projection preserves an extended formulation's size under the usual convention that equalities are free. The correlation polytope has linear extension complexity \(2^{\Omega(s)}\) and positive semidefinite rank at least \(2^{\Omega(s^{2/13})}\). These give the stated bounds on \(P\), including formulations with unrestricted auxiliary variables. [Fiorini, Massar, Pokutta, Tiwary and de Wolf](https://doi.org/10.1145/2716307) · [Lee, Raghavendra and Steurer, Theorem 1.1](https://www.dsteurer.org/paper/sdpsize.pdf#page=5)

## Positive objectives for the shortest vector outside a fixed line

On the same module let \(g=\sum_{j\in S}X^j\), \(\lambda=s^2+1\), and use the physical Gram
\[
          Q_*(x,y)=q_0(x)-\langle x,gy\rangle+\lambda q_0(y).
\]
Twisted convolution by \(g\) has operator norm at most \(s\), since its summands are signed isometries. Completing the square gives
\[
 Q_*(x,y)=q_0(x-gy/2)+\lambda q_0(y)-q_0(gy)/4
       \ \ge\  (\lambda-s^2/4)q_0(y).
\]
The formula proves positive definiteness, including the restriction \(Q_*(x,0)=q_0(x)\). Multiplying by 2 makes the ordinary Gram integral.

Among words outside the known marked line \(y=0\), the minimum is \(\lambda\). Every \(y\) with \(q_0(y)\ge2\) costs strictly more. For a signed root \(y\), \(Q_*-\lambda=q_0(x)-\sum_{j\in S}(x\bar y)_j\). Its zero set is the binary family above. Consequently the convex hull of the profiles of the **actual shortest words outside the line** projects onto \(\operatorname{CORR}_s\). The ordinary last successive minimum squared also equals \(\lambda\), because the signed axes of the known line and the words \((0,X^j)\) span the whole real space. The first homogeneous shell is the signed axes on \(y=0\), at squared length 1.

The lower bound also applies to a single extended formulation that returns the correct **attained minimum value** outside the line for *every* positive marked objective in any open neighborhood of \(Q_*\). Only the objective may change. To see this, write \(F\) for the binary profile face and \(P'\) for the formulation's projected feasible set in actual profile coordinates. For any direction \(D\), the one-sided derivative of the true minimum at \(Q_*\) is \(\min_{h\in F}D(h)\). Indeed \(Q_*\) takes integral values, and a relative change at most \(\epsilon<1/(2\lambda+1)\) keeps every former nonwinner above every former winner. All linear directions are allowed after a small enough rescaling.

If \(h'\) minimizes \(Q_*\) on \(P'\), comparison at \(Q_*+\delta D\) for \(\delta\downarrow0\) shows \(D(h')\ge\min_F D\) for every \(D\). Thus \(h'\in F\). Conversely every vertex \(h_b\) is the unique physical optimum throughout an open set of nearby objectives. For example, on \(F\) the linear score \(\sum_i(1-2b_i)(x\bar y)_{a_i}\) selects exactly \(b\). Add a sufficiently small multiple of this score to \(Q_*\), retaining the strict gap and uniqueness on an open set. Any attaining projected optimizer there must equal \(h_b\), by varying the objective in both signs of every direction and comparing to the linear function defined by \(h_b\). Hence every vertex lifts, and the face of \(P'\) exposed by \(Q_*\) equals \(F\). This proves both size bounds for simultaneous positive objectives, including an attaining semidefinite formulation. The initial Gram, cap, sites and exposing scores have polynomial bit size. The positive perturbation for any rational direction of polynomial bit size can be chosen at polynomial bit precision from the operator norm and the displayed gap.

The scope here is exact simultaneous optimization over the full capped profile hull or outside the specified line. The fixed input's own homogeneous minimum is already known. A method tailored to that minimum can discard the exhibited face. Exact Euclidean last-successive-minimum hardness on free rank-two dyadic modules was proved by Liu, Feng and Pan. The formulation-size conclusion uses the explicitly identified physical face and is unconditional. [Liu, Feng and Pan, Theorem 1.2 and §5](https://arxiv.org/html/2608.23828v2#S5) · [Earlier last-successive-minimum comparison](../lee-local-density/SATURATED_SPAN_AFFINE_LIFT.md)
