# Improvement trials and the iteration of canonical integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 27 — 10 December \(2026.*^{*}\) This chapter assembles the preceding construction of a flag-vanishing form and the rank-two pullback theorem into an improvement procedure. It proves the conditional progress probabilities, the bound on the number of iterations, and a simultaneous bound on all written heights. The rank-two oracle is an explicit dependency: its construction by induction along the field tower, in primary Section 23, is not proved here.

The procedure returns either an improved positive integral form or a saturated submodule of a certified degree. Every completed output is checked. Termination and expected cost require the stated Gaussian sampling and correct rank-two oracle contracts. No probability of sampling an original shortest vector is assumed.

## 1. Actual modules, degrees and the input

Let \(E\) be the totally real dyadic cyclotomic field of degree \(N\), with ring of integers \(O\) and normalized trace \(\operatorname{tr}=\operatorname{Tr}_{E/Q}/N\). Its distinguished integral basis \(\theta _{1},\ldots ,\theta _{N}\) has trace Gram matrix \(\operatorname{diag}(1,2,\ldots ,2)\), and \(|\theta _{a,v}|\le 2\) at every real embedding \(v\). The normalized trace dual \(O^{\sharp}\) satisfies \(2O^{\sharp} \subset O\). The ordinary dual of \(O^{\sharp} \Sigma\) identifies with \(\Sigma ^{\vee}=\operatorname{Hom}_{O}(\Sigma ,O)\), by \(\xi  \to  \operatorname{tr}\) composed with \(\xi\).

Let \(U\) be an actual torsion-free \(O\)-module of native rank \(\delta \ge 2\) with a written positive \(E\)-valued metric. Fix integers

\begin{align*}
 & 0<g<\delta ,       4\le m=2j\le D,       t_{g}=g(\delta -g), \\
 & \Sigma =L_{m \omega _{g}}(U),       \Sigma '=L_{j \omega _{g}}(U).
\end{align*}

Write \(T,T'\) for their tensor metrics and \(R=\operatorname{rank}_{O} \Sigma\). These are the actual Weyl lattices acquired in the earlier chapters, including their coefficient ideals and saturated associated quotients. At each embedding \(P_{v}\) denotes the complex unit flag powers in \(\Sigma _{v} \otimes C\). In particular \(P_{v}\) contains real flag powers. The representation is irreducible, and the compact unitary group acts transitively on \(P_{v}\).

A majorized integral form is a triple \((\phi ,G,s)\), where \(\phi\) is a symmetric \(O\)-valued form, positive at every embedding, \(G\) is a positive \(E\)-valued metric, \(s>0\) is rational, and

\begin{align*}
 & \operatorname{Tr}(G_{v}^{-1}\phi _{v})\le 1,       \sup _{p \in  P_{v}} G_{v}(p,\overline{p})\le s. \tag{1}
\end{align*}

The trace in the first inequality is the matrix trace at one embedding, not the normalized field trace. Positivity implies \(\phi \le G\). Averaging \(p \otimes  \overline{p}\) over the unitary orbit gives \(T_{v}^{-1}/R\); hence the second inequality implies \(\operatorname{Tr}(T_{v}^{-1}G_{v})\le Rs\) and therefore

\begin{align*}
 & G_{v}\le Rs T_{v}. \tag{2}
\end{align*}

For a saturated rank-one module \(Y=c y\), its degree is

\begin{align*}
 & \operatorname{deg}_{H} Y=-(1/N)\log  \operatorname{Nm}(c)-(1/(2N))\sum _{v} \log  H_{v}(y,y). \tag{3}
\end{align*}

Scaling a squared metric by a positive scalar a changes degree by \(-(1/2)\log a\). Comparisons of degrees below will be implemented by rational norm products, not floating-point logarithms.

The input includes a majorized form on \(\Sigma\) and majorized forms \((\phi _{\alpha},G_{\alpha},s_{\alpha})\) on the component modules \(\Sigma _{\alpha}\) indexed by the nonempty even labels \(\alpha  \in  P_{j}\). The previously acquired positive weights \(w_{\alpha}\) obey the supplied bound

\begin{align*}
 & \sum _{\alpha  \in  P_{j}} w_{\alpha} \sqrt{s_{\alpha}}\le B_{\mathrm{sum}}, \tag{4}
\end{align*}

where \(B_{\mathrm{sum}}=\exp (\Omega _{\mathrm{sum}})\) is a written positive power of two. The construction needs (4), rather than an asymptotic estimate for these weights. The separate weight estimate used later in the canonical algorithm has the additional hypothesis \(m\ge 2^{\delta ^{2}}\).

## 2. The two oracle contracts and fixed parameters

An admitted Gaussian sampling instance on an ordinary integral lattice \((L,b)\) has a positive rational metric \(S\), a rational center, and \(\epsilon\) in \(\{1/4,1/8\}\), with

\begin{align*}
 & \operatorname{Tr}(S^{-1}b)\le 1/(4 \log (2/\epsilon )). \tag{5}
\end{align*}

For an instance of \(\beta '\) bits the sampling oracle returns an element of \(L^{\vee}\) of at most \((\beta ')^{c_{s}}\) bits. A Gaussian oracle has, conditionally on every preceding history, total variation distance at most \(\epsilon\) from the specified lattice Gaussian. The proved sampler supplies this contract in expected quasi-polynomial time in the ordinary rank and fixed polynomial dependence on \(\beta '\). The finite output bound is part of the contract; an ideal Gaussian itself has unbounded support.

For a power of two \(r\) and \(t \in  E\) put

\begin{align*}
 & g_{r,t}(z_{1},z_{2})=r(z_{1}-tz_{2})^{2}+z_{2}^{2}/r. \tag{6}
\end{align*}

This metric on \(O^{2}\) has determinant one at each place. A correct rank-two oracle, at a nonnegative \(\kappa\) specified by the rational number \(\exp (2\kappa )\), returns one of:

* an \(O\)-valued symmetric form \(h\) with \((1/3)g_{r,t}\le h\le a_{0} \exp (2\kappa )g_{r,t}\);
* a saturated rank-one submodule \(\ell\) of \(O^{2}\) with \(\operatorname{deg}_{g_{r,t}} \ell >\kappa\).

All comparisons hold at every embedding. The oracle may be randomized and depend on the complete history. Correctness means that every returned answer satisfies its alternative. Its construction and running time remain dependencies. As in primary Definition \(17.7, a_{0}\) is a fixed dyadic upper approximation to \(C_{a} \Theta _{0}(N)^{4}\), with \(\Theta _{0}(N)=17N \sqrt{\log (2N^{2})}\) and a fixed \(C_{a}\ge 6\) supplied by the later tower theorem. In particular \(a_{0}\) is polynomial in \(N\). The oracle is not required to return a shortest vector.

Choose a sufficiently large power of two \(\Theta\) from

\begin{align*}
 & \Delta =2^{\delta ^{2}} N \lceil \log _{2} D\rceil ,       \Theta  \in  [\Delta ^{C},4\Delta ^{C}], \\
 & r=\Theta ^{11},       \exp (2\kappa )=\Theta ^{4},       c_{Q}=22 \log  \Theta . \tag{7}
\end{align*}

The absolute constant \(C\) is chosen after the fixed constants of the two preceding chapters and the rank-two contract. It enforces all their parameter guards, as well as

\begin{align*}
 & \Theta \ge (2048/9)N^{2}, \\
 & \Theta \ge 128*2^{2t_{g}}*N^{2}*\log (80N n_{Z}), \\
 & \Theta ^{2}\ge 1728a_{0},       \Theta ^{18}\ge 384, \\
 & \sqrt{\Theta }\ge 100000N. \tag{8}
\end{align*}

Here \(n_{Z}\) is the finite norming-set bound from the quantitative tensor chapter; log \(n_{Z}=O(\delta ^{2} \log (\delta  m))\). No set of \(n_{Z}\) points is enumerated. Fixed rational upper bounds for the logarithms suffice in selecting \(\Theta\). These are polynomial guards in \(\Delta\), so one absolute \(C\) suffices, and

\begin{align*}
 & c_{Q}=O(\log (2N)+\delta ^{2}+\log  \log  D). \tag{9}
\end{align*}

The quantities \(\Theta ,r,\exp (2\kappa )\) and \(\exp (c_{Q})\) are powers of two. The logarithms \(\kappa\) and \(c_{Q}\) are notation for their rational exponentials.

## 3. A height reset for majorized forms

We first prove the height-reset operation used at the start and after every successful improvement. It is the operative construction of primary Lemma 17.4.

**Lemma \(1.*^{*}\) Let \((\Sigma ,T)\) have \(\beta _{\Sigma}\) bits, let \((\phi ,G,s)\) satisfy (1), and let \(s'\) be a power of two with \(s'\ge 4s\). One can compute a positive \(E\)-valued metric \(G'\) such that \((\phi ,G',s')\) satisfies (1), and the entire triple has at most

\begin{align*}
 & (\beta _{\Sigma}+|\log  s|+|\log  s'|+1)^{C} \tag{10}
\end{align*}

bits. The computation is polynomial in its written input. The output bound does not depend on the old denominators of \(G\).

**Proof.** Set \(G_{1}=G+sT\). Equation (2) gives \(sT\le G_{1}\le s(R+1)T\), while the flag bound is at most \(2s\). Rational definiteness algorithms give a power-of-two lower bound \(\tau _{0}=2^{-\operatorname{poly}(\beta _{\Sigma})}\) for all eigenvalues of the matrices \(T_{v}\) in the written \(E\)-basis. Choose a power of two \(\epsilon\) with

\begin{align*}
 & s \tau _{0}/8<RN \epsilon \le s \tau _{0}/4.
\end{align*}

Round the \(\theta\)-coordinates of the symmetric entries of \(G_{1}\) to nearest multiples of \(\epsilon\), using the same rounded entry on the two sides of the diagonal. Call the result \(G_{2}\). Each entry changes by at most \(N \epsilon\) at every embedding. Thus

\begin{align*}
 & -(s/4)T\le G_{2}-G_{1}\le (s/4)T, \\
 & (3/4)G_{1}\le G_{2}\le (5/4)G_{1}.
\end{align*}

Put \(G'=(4/3)G_{2}\). Then \(G\le G_{1}\le G'\le (5/3)G_{1}\), so its trace bound is at most one and its flag bound is at most \((10/3)s\le s'\). Its coordinates lie in the fixed grid \((4\epsilon /3)Z\). Their magnitudes are at most \(C sR|T|\), and

\begin{align*}
 & sR|T|/\epsilon \le 8R^{2}N|T|/\tau _{0}.
\end{align*}

This proves the height bound for \(G'\). Finally \(\phi\) is \(O\)-valued on the actual module and satisfies \(\phi \le G'\le (5/3)s(R+1)T\). The group of \(O\)-valued symmetric forms is a written rational lattice, computed from the coefficient ideals of \(\Sigma\). A bound on all embeddings in this fixed lattice gives the same polynomial height bound for \(\phi\). Integrality is essential to this last inference: magnitude alone would not bound denominators of an arbitrary rational form. This proves (10). □

The least power of two \(s'\ge 4s\) satisfies \(s'<8s\). Thus an initial reset increases the logarithm of the bound by less than log \(8<3\). In every later use we reset to a prescribed dyadic \(s'\), rather than repeatedly multiplying uncontrolled rational denominators.

## 4. The fixed preparation of one improvement step

Suppose the current bound \(s\) is a power of two and define

\begin{align*}
 & B=\exp (\Omega )=\Theta ^{-22}s.
\end{align*}

Assume (4) with \(B\) in place of \(B_{\mathrm{sum}}\). Choose a power of two \(L\) with \(\sqrt{\Theta  B}\le L\le 4\sqrt{\Theta  B}\), and put

\begin{align*}
 & \lambda =L^{2},       k=r\Theta ,       I=kL.
\end{align*}

The preceding flag-completion chapter constructs \(q, \chi\) and \(G\), with no rank-two call, such that

\begin{align*}
 & q \text{ is } \text{ symmetric } \text{ and } O-\text{ valued },       \chi  \in  \Sigma ^{\vee}, \\
 & K=q+\chi ^{2}/k^{2}>0,       K\ge (\lambda /(16R))T, \\
 & \operatorname{Tr}(G_{v}^{-1}K_{v})\le 1,       \Vert G_{v}\Vert _{P}\le \Theta  \lambda , \tag{11} \\
 & q(p,p)=0 \text{ for } \text{ every } flag \mathrm{power} \text{ over } E, \\
 & \Vert \chi _{v}\Vert _{P}\le 5I/4,       |\chi _{v}(p)|\ge 3I/4 \text{ for } \text{ real } p \in  P_{v}.
\end{align*}

Every saturated rank-one module of positive \(K\)-degree is a flag line: all its nonempty component equations \(R_{\alpha}(y \otimes  y)=0\) hold. The notation \(R_{\alpha}\) here denotes the component map, not the rank \(R\).

That chapter supplies an actual construction with exact acceptance tests, expected at most \(2(1+|P_{j}|)\) Gaussian calls, and expected at most two random-sign trials in each of its prescribed low-rank rounds. Its simultaneous height bounds apply to the complete preparation, not merely to one correction. We use this proved construction once per improvement step; \(q,\chi ,G\) remain fixed throughout the trials of that step.

Let \(\Gamma =\ker  \chi\) and \(\Phi '=128N G\). Linear algebra over \(E\) gives the unique \(u\) with \(\chi (u)=1\) that is \(\Phi '\)-orthogonal to \(\Gamma\). The lower bound on \(\chi\) at real flags and the minimizing property of \(u\) give

\begin{align*}
 & \Phi '_{v}(u,u)\le  (16/9)*128N\Theta  \lambda /I^{2} \\
 & =(2048/9)N/(\Theta  r^{2})\le 1/(N r^{2}). \tag{12}
\end{align*}

Set

\begin{align*}
 & \Phi =\Phi '+(256N-\Phi '(u,u))\chi ^{2}, \\
 & D[\xi ] \mathrm{proportional} \text{ to } \exp (-\pi  \Vert \xi \Vert _{\Phi ^{-1}}^{2}), \\
 & \xi  \in  \Sigma ^{\vee}. \tag{13}
\end{align*}

Thus \(\Phi =\Phi '\) on \(\Gamma , u\) remains orthogonal to \(\Gamma\), and \(\Phi _{v}(u,u)=256N\). The distinguished squared scalar width is \(256N\); its width is \(16\sqrt{N}\).

The form \(Q=q+\chi ^{2}\) is \(O\)-valued and positive, since \(k\ge 1\) and \(Q\ge K\). Moreover \(Q\le K+\chi ^{2}, \Phi \ge \Phi '\), and \(\Phi _{v}^{-1}(\chi ,\chi )=1/(256N)\), so

\begin{align*}
 & \sum _{v} \operatorname{Tr}(\Phi _{v}^{-1}Q_{v})\le 1/128+1/256=3/256<1/64. \tag{14}
\end{align*}

On the ordinary lattice \(O^{\sharp} \Sigma , b=4\operatorname{tr}(Q)\) is integral and positive: \(4(O^{\sharp})^{2} \subset  O\) and \(\operatorname{tr}(O) \subset Z\). Its trace against \(\operatorname{tr}(\Phi )\) is at most \(3/64<1/16\), which satisfies (5) at \(\epsilon =1/8\). Every trial therefore uses a valid, fixed sampling instance of ordinary rank \(NR\). No arbitrarily small error is requested at this fixed width.

For analysis, define the additional fixed quantities

\begin{align*}
 & \kappa '=\kappa -(1/2)\log (3/2), \\
 & (k')^{2}=(2/9)r\Theta ^{4}, \\
 & U''=3r\Theta ^{2} \lambda , \\
 & H'=q+2\chi ^{2}/(k')^{2}. \tag{15}
\end{align*}

Only \((k')^{2}\) occurs in the algorithmic forms; a rational square root is unnecessary. We have \(\kappa '\ge 0, 0<k'\le k, H'\ge K\), and

\begin{align*}
 & (k')^{2}=I^{2} \exp (2\kappa ')/U''.
\end{align*}

Whether \(H'\) has a positive-degree line is used only to prove progress. The algorithm does not decide this alternative in advance.

## 5. Shear-invariant events and the tail test

For \(\xi\) put \(t=\xi (u), \xi ^{\circ}=\xi-t\chi\), and \(f=(\xi ,\chi ):\Sigma  \to  O^{2}\). Then

\begin{align*}
 & g_{r,t} \text{ composed } \text{ with } f = r(\xi ^{\circ})^{2}+\chi ^{2}/r. \tag{16}
\end{align*}

Adding a \(\chi\) with a in \(O\) to \(\xi\) leaves \(\xi ^{\circ}\) and \(\xi\) restricted to \(\Gamma\) unchanged. It replaces \(t\) by \(t+a\); the integral shear \((z_{1},z_{2})\to (z_{1}+az_{2},z_{2})\) is an isometry of the two resulting rank-two lattices. Consequently every event determined by \(\xi ^{\circ}\), the degrees of their saturated lines, and \(\xi\) restricted to \(\Gamma\) is invariant under this replacement.

After sampling, we reduce every \(\theta\)-coordinate of \(t\) to (\(-1/2,1/2\)] by this integral shear. The reduced \(\xi\) need not have law \(D\). Nevertheless, for each invariant event its conditional probability differs from its probability under the ideal law \(D\) by at most \(1/8\). This follows directly from the conditional total-variation contract before the shear. We will use a single such error bound for each union of invariant bad events; no independence between tests is claimed.

The exact tail test is

\begin{align*}
 & -\Theta  L T'\le \iota _{0}(\xi ^{\circ})\le \Theta  L T'. \tag{17}
\end{align*}

The quantitative tensor norm theorem implies \(\Vert \xi ^{\circ}_{v}\Vert _{P}\le \Theta  L\) whenever (17) holds. It also supplies finite sets \(Z_{v}\), of total size at most \(Nn_{Z}\), such that the operator norm squared of \(\iota _{0}\) is bounded by \(2^{2t_{g}}\) times the largest squared evaluation on \(Z_{v}\).

For \(z \in  Z_{v}\) set \(z^{\circ}=z-\chi (z)u\). This is its \(\Phi '\)-orthogonal projection to \(\Gamma _{v} \otimes C\). Hence

\begin{align*}
 & \Phi _{v}(z^{\circ},\overline{z}^{\circ})\le \Phi '_{v}(z,\overline{z})\le 128N\Theta  \lambda , \\
 & \xi _{v}^{\circ}(z)=\xi _{v}(z^{\circ}).
\end{align*}

The Gaussian functional tail proved in the rounding chapter bounds the probability that \(|\xi _{v}(z^{\circ})|^{2}\) exceeds \(xN \Phi _{v}(z^{\circ},\overline{z}^{\circ})\) by \(5\exp (-x)\). At \(x=\log (80Nn_{Z})\), a union bound and (8) give

\begin{align*}
 & \Pr _{D}[(17) \text{ fails }]\le 1/16. \tag{18}
\end{align*}

The finite sets are an analytic norm certificate. The algorithm tests the two positive-semidefinite matrix inequalities in (17), and does not enumerate them.

## 6. Dyadic rounding and verification of a rank-two answer

Round the reduced \(\theta\)-coordinates of \(t\) to nearest multiples of \(1/(16N r)\), obtaining \(\widetilde{t}\). At every embedding, \(|r(t_{v}-\widetilde{t}_{v})|\le 1/16\). In the real coordinates \(y_{1}=\sqrt{r}(z_{1}-t_{v} z_{2}), y_{2}=z_{2}/\sqrt{r}\), write \(x=r(t_{v}-\widetilde{t}_{v})\). Then

\begin{align*}
 & g=y_{1}^{2}+y_{2}^{2},       \widetilde{g}=(y_{1}+xy_{2})^{2}+y_{2}^{2}, \\
 & |\widetilde{g}-g|\le (|x|+x^{2})g\le (17/256)g<(1/8)g.
\end{align*}

In particular the convenient weaker bounds are

\begin{align*}
 & (2/3)g\le \widetilde{g}\le (3/2)g. \tag{19}
\end{align*}

Call the rank-two oracle on \((O^{2},\widetilde{g})\) and \(\kappa\). Check its answer before using it. For a form, test symmetry, \(O\)-integrality, and both inequalities of the form alternative. For a line, test rank one, inclusion in \(O^{2}\), saturation, and its strict degree inequality. Rational trace-form definiteness, ideal/HNF arithmetic and norm products make all these tests exact. For example \(\exp (-2N \operatorname{deg} \ell )\) is a rational product of an ideal norm squared and the field norm of its rank-one Gram entry; comparison with \(\exp (2\kappa )=\Theta ^{4}\) is therefore rational.

If an answer fails a test, discard the trial. This guarantees sound outputs even for incorrect oracle answers. No termination or bounded processing time for arbitrarily long malformed answers is inferred. For the resource theorem we use the stipulated correct oracle with its standard written encoding, and charge its call cost separately.

The rounded coordinates lie in [-1,1], their denominator divides \(16N r\), and

\begin{align*}
 & \widetilde{g} \text{ has } \text{ matrix } \begin{bmatrix}r&-r\widetilde{t}\\-r\widetilde{t}&r\widetilde{t}^{2}+1/r\end{bmatrix}.
\end{align*}

Its entries belong to \((16N r)^{-2}O\) and have bounded embedding size \(O(rN^{2})\). Their entire encoding has \(O(N \log (2N r))\) bits; the two ideals \(O\) require \(O(N^{2})\) bits. Since log \(r=c_{Q}/2\), each oracle query has

\begin{align*}
 & O(N(N+c_{Q})) \text{ bits }, \tag{20}
\end{align*}

independent of the original metric height and of the trial number. The additional parameter \(\exp (2\kappa )=\Theta ^{4}\) has \(O(c_{Q})\) bits.

## 7. The complete trial and soundness of its outputs

At the beginning of the improvement step set \(J=\Sigma _{E}\). Store \(J\) by the HNF basis of the attained lattice \(\Sigma  \cap  J\). Repeat the following trial.

1. Sample on (13) with \(\epsilon =1/8\) and perform the exact integral shear reduction of \(t\).
2. If (17) fails, end this trial without changing \(J\).
3. Round \(t\) as in Section 6, call the rank-two oracle, and check its answer. If it fails, end the trial without changing \(J\).
4. On a form answer \(h\), construct the pullback form and majorant below, reset its height by Lemma 1 to the bound \(\Theta ^{-2}s\), and return it.
5. On a line answer \(\ell\), write \(\ell _{E}=E(z_{\ell},1)\), replace \(J\) by \(J \cap  \ker (\xi -z_{\ell} \chi )\), and continue if \(\dim _{E} J\ge 2\). If its dimension is at most one, test \(Y=\Sigma  \cap  J\). Return its underlying saturated rank-\(g\) module \(W\) only if \(Y\) has rank one, \(2\operatorname{deg}_{T} Y\ge \Omega\), and every \(R_{\alpha}(y \otimes  y)=0\). If these tests fail, reset \(J=\Sigma _{E}\) and begin another trial.

The number \(z_{\ell}\) exists: the saturated horizontal line \(O(1,0)\) has degree \(-(1/2)\log r<0\) even for \(\widetilde{g}\), whereas an accepted line has degree greater than \(\kappa \ge 0\).

For the form branch put \(a=(3/2)a_{0}\Theta ^{4}\). Equations (19) and the checked inequalities give \((2/9)g\le h\le ag\). Since \(k^{2}=r^{2}\Theta ^{2}\) and \(2r\Theta ^{2}\ge 9\),

\begin{align*}
 & \chi ^{2}/k^{2}\le (2/9)\chi ^{2}/r\le (2/9)g \text{ composed } \text{ with } f\le h \text{ composed } \text{ with } f.
\end{align*}

The upper bound in (16) on unit flags is

\begin{align*}
 & r(\Theta  L)^{2}+(5I/4)^{2}/r=(41/16)r\Theta ^{2}\lambda \le U''.
\end{align*}

The preceding pullback theorem consequently makes

\begin{align*}
 & \phi _{\mathrm{new}}=q+h \text{ composed } \text{ with } f, \\
 & G_{\mathrm{new}}=3G+3ar(\xi ^{\circ})^{2}+(3a/r)\chi ^{2}, \\
 & s_{\mathrm{new}}=3\Theta  \lambda +3aU'' \tag{21}
\end{align*}

a positive integral majorized form. In particular all \(O\)-integrality is preserved on the actual \(\Sigma\). Using \(\lambda \le 16\Theta  B\) and \(r=\Theta ^{11}\),

\begin{align*}
 & s_{\mathrm{new}}=3\Theta  \lambda +(27/2)a_{0}\Theta ^{17}\lambda \\
 & \le 48\Theta ^{2}B+216a_{0}\Theta ^{18}B \\
 & \le (1/4)\Theta ^{20}B=(1/4)\Theta ^{-2}s. \tag{22}
\end{align*}

The last step is precisely the two middle guards of (8). Lemma 1 is therefore applicable with \(s'=\Theta ^{-2}s\).

For the line branch the acquired flag equations recognize \(y\) as a flag power over \(E\). The actual lattice recognition theorem supplies a saturated \(W \subset  U\) of rank \(g\) with

\begin{align*}
 & Y=(\bigwedge^{g} W)^{\otimes  m},       \operatorname{deg}_{T} Y=m \operatorname{deg} W. \tag{23}
\end{align*}

This is equality of actual modules, not merely their \(E\)-spans. Therefore every returned section satisfies \(2m \operatorname{deg} W\ge \Omega\). These soundness assertions require no probabilistic assumption on either oracle; every use of an answer follows the indicated exact tests.

## 8. Progress when H' has no positive-degree line

Suppose that no saturated rank-one module of \(\Sigma\) has positive \(H'\)-degree. The exceptional-line theorem of the preceding chapter applies with \(k'\) from (15). Define

\begin{align*}
 & s_{0}^{2}=\max _{v} \Phi '_{v}(u,u)+256N/(k')^{2}, \\
 & B_{0}=\max \{1,\sqrt{N}*r*s_{0}\}.
\end{align*}

The square root here encloses \(N\) alone: the factor is \(\sqrt{N}\) times \(r\) times \(s_{0}\). For the ideal law \(D\) that theorem gives

\begin{align*}
 & \Pr [\text{ there } \text{ is } a g_{r,t}-\text{ line } \text{ of } \mathrm{degree} \text{ at } \text{ least } \kappa '] \\
 & \le (3/2)[2^{11/2}B_{0} \exp (-2\kappa ')]^{N}. \tag{24}
\end{align*}

By \((12), \sqrt{N}r \sqrt{\max _{v} \Phi '_{v}(u,u)}\le 1\). Also

\begin{align*}
 & \sqrt{N}r*(16\sqrt{N}/k')=24\sqrt{2}N\Theta ^{7/2}.
\end{align*}

Thus \(B_{0}\le 1+24\sqrt{2}N\Theta ^{7/2}\), and

\begin{align*}
 & \exp (-2\kappa ')B_{0} \\
 & \le (3/2)\Theta ^{-4}+36\sqrt{2}N\Theta ^{-1/2} \\
 & \le (3/2)\Theta ^{-4}+51N\Theta ^{-1/2}.
\end{align*}

The last guard of (8) makes \(2^{11/2}\) times this quantity less than \(1/12\). Hence (24) is at most \((3/2)(1/12)^{N}\le 1/8\). This proof sums over lines only analytically; no line list is computed.

If the exceptional event does not occur, an accepted line for \(\widetilde{g}\) is impossible. Indeed (19) implies

\begin{align*}
 & \operatorname{deg}_{\widetilde{g}} \ell \le \operatorname{deg}_{g} \ell +(1/2)\log (3/2),
\end{align*}

so degree greater than \(\kappa\) would imply \(\operatorname{deg}_{g} \ell >\kappa '\). A correct rank-two answer must then be a form. The union of the exceptional event and the failure of (17) is shear-invariant. By (18) and one conditional total-variation allowance, every trial returns a form with conditional probability at least

\begin{align*}
 & 1-1/8-1/16-1/8=11/16\ge 1/2. \tag{25}
\end{align*}

This holds after any history, including previous rank-two answers. It bounds the expected number of trials in this case by two.

## 9. Progress when a positive-degree H'-line exists

Fix a saturated line \(Y_{0}=c y_{0}\) of positive \(H'\)-degree. It is used only in the proof and is not supplied to the algorithm. Since \(H'\ge K\), its \(K\)-degree is positive too. The completion theorem implies the flag equations for \(y_{0}\), hence \(q\) vanishes on this line. Every real localization is spanned by a real unit flag. There \(2\chi ^{2}\ge (9/8)I^{2}T\ge I^{2}T\), so

\begin{align*}
 & H' \mathrm{restricted} \text{ to } Y_{0} \ge  (I/k')^{2} T \\
 & = U''\exp (-2\kappa ')T.
\end{align*}

Degree scaling yields

\begin{align*}
 & 2\operatorname{deg}_{T} Y_{0}>\log (U''\exp (-2\kappa '))\ge \Omega , \tag{26}
\end{align*}

because \(U''\exp (-2\kappa ')=(9/2)r\Theta ^{-2}\lambda \ge B\).

Every accepted line \(\ell\) has \(\operatorname{deg}_{g} \ell >\kappa '\). If \(f(Y_{0})\) were not contained in \(\ell\), the pullback line inequality from the preceding chapter would give

\begin{align*}
 & \operatorname{deg}_{T} Y_{0}+\operatorname{deg}_{g} \ell \le (1/2)\log  U'',
\end{align*}

contradicting (26). Thus every accepted equation \(\xi -z_{\ell} \chi\) annihilates \(Y_{0}\). The space \(J\) always contains \(Y_{0}\). If \(\dim  J\le 1\), its attained lattice is exactly \(Y_{0}\) and all return tests pass. In this case the reset of \(J\) can never occur.

We include the anti-concentration argument needed for an actual dimension decrease. For an ordinary integral \((L,b)\) and positive \(S\) with \(\operatorname{Tr}(S^{-1}b)\le 1/16\), the centered dual Gaussian satisfies

\begin{align*}
 & \Pr [\xi (e)=0]\le 3/4 \tag{27}
\end{align*}

for every nonzero real \(e\). Rescale \(e\) so \(S(e,e)=1\). The zero indicator is at most \(\exp (-\pi  \xi (e)^{2})\). Its expectation is the quotient of the centered dual masses for \(S^{-1}+e e^{t}\) and \(S^{-1}\). The inverse of the first form is

\begin{align*}
 & S'=S-(1/2)S(e,.)^{2}\ge S/2,       \det  S'=(\det  S)/2.
\end{align*}

Thus \(\operatorname{Tr}((S')^{-1}b)\le 1/8\). The previously proved Gaussian mass lemma gives \(\rho _{S'}(L)\le 1.01\). Poisson summation bounds the expectation by \(1.01/\sqrt{2}<3/4\), proving (27). No integrality of \(e\) and no conditioning on the tail test have been used.

Before every unfinished trial \(\dim  J\ge 2\), whereas \(\ker  \chi\) has codimension one. Choose a nonzero \(e \in  J \cap  \Gamma _{E}\) as a deterministic function of the history. Apply (27) to \(L=O^{\sharp} \Sigma , b=4\operatorname{tr}(Q), S=\operatorname{tr}(\Phi )\), using (14). The field equality \(\xi (e)=0\) implies the ordinary equality \(\operatorname{tr}(\xi (e))=0\). Its probability under \(D\) is at most \(3/4\).

If \(\xi (e)\) is nonzero and the tail test passes, a correct oracle either returns a form, completing the step, or a line whose equation is nonzero on \(e\) and therefore strictly decreases \(\dim  J\). Both bad events are shear-invariant. Their union, followed by the conditional TV bound, gives a probability at least

\begin{align*}
 & 1-3/4-1/16-1/8=1/16 \tag{28}
\end{align*}

of returning an output or decreasing dimension. Independence of \(\xi (e)\), the tail test, and the chosen oracle answer is neither needed nor asserted.

**Theorem 2 (one improvement step).** Every output is a reset majorized form of bound \(\Theta ^{-2}s\), or a saturated \(W\) of rank \(g\) with \(2m \operatorname{deg} W\ge \Omega\). Under the Gaussian and correct rank-two contracts, conditionally on the history at entry to the step, the expected number of trials is at most \(16R\), and the step terminates with probability one.

**Proof.** Soundness was proved in Section 7. In the first case (25) gives the bound two. In the second case \(J\) never loses \(Y_{0}\) and never resets. There are at most \(R-1\) strict decreases before a section is returned; a form can terminate sooner. The conditional probability of an output or a decrease is at least \(1/16\) at every unfinished trial. The expected waiting time for each such progress event is at most 16, by the product bound on conditional failure probabilities. At most \(R\) such events suffice, giving \(16R\). The same geometric tail argument gives almost-sure termination. This proof allows all calls to adapt to the preceding history. □

## 10. Iterating the improvement

Keep the component majorants and \(B_{\mathrm{sum}}\) in (4) fixed. Reset the initial majorized form on \(\Sigma\) by Lemma 1, choosing the least power of two \(s\ge 4s_{\mathrm{in}}\). While

\begin{align*}
 & s>\Theta ^{22} B_{\mathrm{sum}}, \tag{29}
\end{align*}

execute an improvement step. Return any section it produces; otherwise replace the current majorant by the returned reset one. When (29) fails, return the current majorized form.

Every called step has \(B=\Theta ^{-22}s>B_{\mathrm{sum}}\), so the weighted input condition is valid. A returned section satisfies \(2m \operatorname{deg} W\ge \Omega >\Omega _{\mathrm{sum}}\). A final form satisfies

\begin{align*}
 & s\le \Theta ^{22} B_{\mathrm{sum}},       \log  s\le \Omega _{\mathrm{sum}}+c_{Q}. \tag{30}
\end{align*}

Let \(\Omega _{\mathrm{in}}=\log  s_{\mathrm{in}}\). Initially log \(s<\Omega _{\mathrm{in}}+3\). Every completed form step subtracts 2log \(\Theta \ge 1\) from this number. Before the \(k\)-th step, log \(s>\Omega _{\mathrm{sum}}+c_{Q}\ge \Omega _{\mathrm{sum}}+3\). Consequently \(k-1<\Omega _{\mathrm{in}}-\Omega _{\mathrm{sum}}\) whenever this step is reached. The following convenient bound covers all cases:

\begin{align*}
 & \text{ number } \text{ of } \mathrm{improvement} \text{ steps } \le 2+\max \{0,\Omega _{\mathrm{in}}-\Omega _{\mathrm{sum}}\}. \tag{31}
\end{align*}

This is a deterministic bound on the number of steps reached in any execution, even if an oracle prevents one of them from terminating. The implementation compares powers of two and subtracts their binary exponents. It does not scan the numerical value of \(s\) or \(B_{\mathrm{sum}}\).

**Theorem 3 (conditional improvement procedure).** Given the actual modules and majorants of Section 1, the procedure returns a majorized form obeying (30), computed by Lemma 1, or a saturated rank-\(g\) section with \(2m \operatorname{deg} W\ge \Omega _{\mathrm{sum}}\). Every returned output is sound. With Gaussian sampling and a correct rank-two oracle it terminates almost surely, uses at most (31) improvement steps, and has conditional expected trial count at most \(16R\) per step. Its rank-two calls obey (20), with \(r\) and \(\kappa\) depending only on \(N,\delta ,D\) and the fixed oracle constant.

This proves the improvement interface of primary Proposition 17.9. It does not construct the rank-two oracle, the subsequent canonical-filtration routine, or the final Find/Approx algorithms.

## 11. Heights, rejected trials and the total cost

Let \(\beta\) include the original module and metric, every supplied majorant, the component data, and the written scalar bounds. Put

\begin{align*}
 & L_{\mathrm{size}}=(1+2D)^{C_{0} \delta ^{2}}, \\
 & X=N L_{\mathrm{size}} (\beta +1), \\
 & D_{G}=\max (NR, \max _{\alpha} N \operatorname{rank}_{O} \Sigma _{\alpha}).
\end{align*}

The constant \(C_{0}\) is large enough for the actual representation lattices, all component maps, and the finite norm certificates acquired in the preceding chapters. Their acquisition has polynomial cost in \(L_{\mathrm{size}} \beta\). All polynomial exponents below are absolute, apart from the fixed sampler output exponent \(c_{s}\).

First, the current powers of two have uniformly bounded logarithms. They start below \(8s_{\mathrm{in}}\), decrease by \(\Theta ^{2}\), and, if a form step crosses the stopping threshold, the new value is still greater than \(\Theta ^{20} B_{\mathrm{sum}}\). An input already below threshold needs only its initial reset. Thus |log \(s|\) throughout is bounded by the original logarithmic data and \(O(\log  \Theta )\). The same holds for \(B,\lambda ,k,I\) and all scalar scales. Their numerical iteration counts in the preparation are those already charged in the flag-completion chapter; binary length is not substituted for an actual number of summands or rounds.

Second, Lemma 1 bounds every majorized form passed between improvement steps using the fixed \((\Sigma ,T)\) and these logarithmic bounds. The component majorants remain the originally supplied ones. Hence the preparation theorem is always invoked on \(X^{C}\) bits, with one fixed exponent. Its random-sign loop and filtered rounding families already have simultaneous height bounds. Applying a fresh polynomial bound recursively to the previous output height is unnecessary and would not suffice.

Third, within a trial loop \(Q\) and \(\Phi\) remain fixed. By the sampler contract every accepted or rejected sampling answer has \(X^{C}\) bits. Computing \(t\), its integral shear and \(\xi ^{\circ}\) uses only polynomial-time field arithmetic on these fixed inputs. A correct form answer \(h\) has bounded embedding norm because \(h\le a_{0}\Theta ^{4}g_{\operatorname{tilde}}\), and belongs to the actual lattice of \(O\)-valued forms; hence its coefficients have polynomial height. A correct line answer has degree greater than \(\kappa \ge 0\), so its canonical HNF basis has polynomial height in the bounded query metric. This is the operative bounded-degree submodule estimate of primary Lemma \(C.6(c)\). Computing \(z_{\ell}\) preserves a polynomial height bound.

Only \(\Sigma  \cap  J\) passes between trials. Before a reset, retain a maximal independent set of its defining field equations. There are at most \(R\) of them, each already bounded in height. Compute the attained kernel from these rows in the original fixed basis. Integer kernel and HNF minor bounds give an \(X^{C}\)-bit basis, as in primary Lemma \(C.6(e)\). This simultaneously bounds every intermediate \(J\); it does not iterate an uncontrolled height exponent. The returned \(W\) is computed from this attained flag line by the already priced exact recognition procedure.

All degree and definiteness comparisons are exact. In a pseudo-basis \(W=\sum  b_{i} f_{i}\),

\begin{align*}
 & \exp (-2N \operatorname{deg}_{H} W)=\operatorname{Nm}(\prod _{i} b_{i})^{2} \operatorname{Nm}(\det (H(f_{i},f_{l}))). \tag{32}
\end{align*}

For the comparisons here the other exponential is a written rational power of two, so integer/rational product comparison decides the inequalities. Positive-semidefinite inequalities over \(E\) are equivalent to those of the rational normalized-trace matrix. Neither the progress proof nor the implementation relies on a numerical tolerance around zero.

For a quantitative expected-cost statement, let \(T_{\mathrm{prep}}(X)\) be the proved cost of the Chapter 25 preparation on this uniform size bound. Its explicit estimate is

\begin{align*}
 & T_{\mathrm{prep}}(X)\le (i_{0} n_{s}+1+|P_{j}|)X^{C} \\
 & +(1+|P_{j}|)2^{O(\log ^{2}(2D_{G}))}X^{C},
\end{align*}

where \(n_{s}\) is its computed number of random-sign functionals in each low-rank approximation and \(i_{0}\) its computed number of such rounds. These numerical quantities are bounded by \(X^{C}\) and charged as displayed; they are not replaced by their bit lengths. Let

\begin{align*}
 & T_{\mathrm{samp}}(X)=2^{O(\log ^{2}(2D_{G}))}X^{C}
\end{align*}

include ordinary sampling and its preprocessing, and let \(T_{2}\) be a conditional expected bound for the rank-two oracle on the inputs (20), if such a bound is supplied. With \(B_{\mathrm{steps}}=2+\max (0,\Omega _{\mathrm{in}}-\Omega _{\mathrm{sum}})\), the full expected cost is at most

\begin{align*}
 & B_{\mathrm{steps}} [ T_{\mathrm{prep}}(X)+16R(T_{\mathrm{samp}}(X)+X^{C}+T_{2}) ]+X^{C}. \tag{33}
\end{align*}

The \(X^{C}\) term per trial includes all rejected answers, matrix tests, field arithmetic and attained intersections. Without a supplied \(T_{2}\), the valid statement is the expected number of rank-two calls and the bound on work outside them, not an unconditional end-to-end running time. Conditional cost bounds for each oracle call suffice: summing over histories and using the conditional trial bounds proves (33), with no independence hypothesis. The final \(X^{C}\) includes input resets and the case of zero improvement steps.

For fixed \(\delta\) and quasi-polynomial \(D\), the preparation and outside-oracle factors are quasi-polynomial in \(N\) with a fixed polynomial dependence on the original \(\beta\). For growing rank the displayed factors must be retained. [Chapter 30](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md) supplies the tower induction and the actual cost \(T_{2}\).

A deterministic clock at a fixed multiple of the bound in (33), when that bound is available, returns a recognized failure on timeout with the corresponding Markov bound. It never accepts an unchecked output. One may similarly cap the number of trials using its proved expectation; this does not bound the duration of an unpriced oracle call. Repetition with fresh internal randomness is justified by the same conditional contracts. There is no uncharged successful-branch probability or Gaussian normalizer in this argument.

## 12. Source correspondence and use in Approx

The primary source is [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), fixed at commit 487d55985d80f85f6b749248c513ec43eae38336. This chapter expands Sections 22.1–22.5, especially Construction 22.10, Lemmas 22.12–22.15, Proposition 22.11 and Construction 22.16. The height reset is the full proof of Lemma 17.4; the exact arithmetic and simultaneous trial-height bounds use Lemmas \(C.4–C.6\) and the operative loop argument of Appendix \(D.3\).

The immediate proved manuscript dependencies are [Flag-vanishing forms and low-rank completion](FLAG_VANISHING_FORMS_AND_LOW_RANK_COMPLETION.md) and [Rank-two pullbacks and exceptional Gaussian probabilities](RANK_TWO_PULLBACK_AND_GAUSSIAN_PROBABILITY.md). Their exact contracts are restated where used. The ordinary Gaussian sampling and anti-concentration facts come from the earlier [Gaussian rounding chapter](GAUSSIAN_ROUNDING_AND_INTEGRAL_FORMS.md).

[Chapter 30](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md) constructs the rank-two oracle over \(E\) by induction through the lower field and proves its conditional cost and height bounds (primary Section 23). [Chapter 29](TWO_STAGE_APPROXIMATION_AND_CANONICAL_POLYGON.md) uses the improvement procedure in Approx, and [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) uses Approx in Find. Selecting a shortest word from a separate coefficient bank requires its own coverage argument.

This manuscript was prepared by full static source reads and analytical proof checking. No mathematical program, numerical experiment, test, build or repository edit was used. A separate full author receipt records the source hashes, complete readback, constants, probability cases, exact tests, height resets and explicit dependencies. Independent full-read review has been completed; the frozen draft and review identities are recorded in the publication checkpoint.
