# Independent quartic unit rows on one minimum, and the separate energy requirement

Analytical note, 9 December 2026. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution. This is a catalogue-coverage statement and a chosen-catalogue example, not an exact-SVP algorithm.

## 1. Source, acquired inputs and prior credit

Let \(n\ge4\) be dyadic, let \(L\) have fixed ring rank \(r\), ordinary rank \(D=rn\), rational positive Gram \(q(x)=\langle x,x\rangle\), and isometric integral mark \(J\) with irreducible polynomial \(X^n+1\). Put \(\eta=J^{n/4}\), \(E=\mathbb Q(\zeta_8)\), \(O=\mathbb Z[\eta]\), and \(t=D/4\). Write \(\mu=\min_{0\ne x\in L}q(x)\). The ordinary metric dual is \(L^\#\), and
\[
 f_y(x)=\sum_{i=0}^3\langle x,\eta^iy\rangle\eta^i\in O
 \quad(x\in L,\ y\in L^\#).                                      \tag{1}
\]
This map is \(O\)-linear in \(x\), conjugate \(E\)-linear in \(y\), and its constant coefficient is the ordinary pairing. Thus \(y\mapsto f_y\) identifies the rational dual with the \(E\)-linear dual, with conjugated scalar convention.

Use the already priced acquisition of an ordinary integral dual basis \(v_1,\ldots,v_D\), a valid cap \(B\ge\mu\), and an integer \(R\ge1\) such that \(\sqrt B\,\|v_j\|\le R\), with \(R=D^{O_r(1)}\). Use also its polynomial-size catalogue \(\mathcal Y_0\subset L^\#\) of surjective \(O\)-linear readings. Every minimum \(w\) primitive on its quartic line, meaning \(Ow=L\cap Ew\), has some \(y\in\mathcal Y_0\) with \(f_y(w)=1\). At least one primitive minimum exists: the quartic saturation argument replaces an imprimitive minimum by \(w/(1-\eta)\), still a minimum, with saturated \(O\)-line.

These acquired inputs and their fixed-original-height costs are operative prior results in [quartic unit-reading catalogue](../dyadic-single-row/QUARTIC_UNIT_READING.md), current SHA-256 f04df0b82849b86de19c7aa5fa33a7b17569954ebb5d191049746eaa647a8b0d. The bounded-minor/adjugate acquisition mechanism is prior in [deterministic sparse-window catalogue](DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md), current SHA-256 a0619dbd9283303e94a47aed92faa568256c9f6c751ba623df78cb4188bd75c4. The present composition adds independent unit rows on the same unknown minimum; it does not claim novelty for minor enumeration or the original unit catalogue.

## 2. An input-only sparse augmentation

Set \(C=24R^4\). Enumerate every ordinary coefficient vector \(c\in\mathbb Z^D\) supported on at most five positions and with \(\|c\|_\infty\le C\), and form \(z_c=\sum_jc_jv_j\). Include the zero vector. Form all \(y+z_c\), \(y\in\mathcal Y_0\), and retain those whose actual map (1) has image \(O\), using integer normal form on the written source. Call the resulting catalogue \(\mathcal Y\). Repetitions may be removed. Its size is at most
\[
 P_0\sum_{j=0}^{\min(5,D)}\binom Dj(2C+1)^j
       =(DR)^{O(1)}P_0,\qquad P_0=|\mathcal Y_0|.                 \tag{2}
\]
All rows, rejected rows and normal-form tests are charged. After the prior acquisition, the construction is deterministic and polynomial in numerical \(D,R,P_0\) and original written height with a fixed exponent. Every row has polynomial original height; no minimum, unknown matrix entry or supplied successful support is used.

Fix any primitive minimum \(w\), solely for the coverage proof. Let \(V\) be the integral \(4\)-by-\(D\) matrix \(V_{ij}=\langle v_j,\eta^{-i}w\rangle\). Its entries have magnitude at most \(R\). The signed inverse rotations of \(w\) are a basis of the saturated ordinary lattice \(Ow\), so extension of integer functionals gives \(V\mathbb Z^D=\mathbb Z^4\). Choose four pivot columns \(p_1,\ldots,p_4\) forming a nonsingular matrix \(A\), and set \(\delta=|\det A|\). For every nonpivot \(j\), define
\[
 c^{(j)}=\delta e_j-\operatorname{sgn}(\det A)
           \sum_{i=1}^4(\operatorname{adj}(A)V_j)_i e_{p_i}.
                                                                    \tag{3}
\]
Then \(Vc^{(j)}=0\), because \(A\operatorname{adj}(A)=(\det A)I\). Hadamard gives \(\delta\le16R^4\); each adjugate entry is at most \(6R^3\), so every other coefficient in (3) is at most \(24R^4\). Each vector has support at most five and therefore appears in the acquired enumeration. Its own nonpivot coordinate is \(\delta\), so the \(D-4\) vectors are independent and span \(\ker_{\mathbb Q}V\).

Choose a covered \(y\in\mathcal Y_0\) with \(f_y(w)=1\). All \(y+z_{c^{(j)}}\), and \(y\) itself, also take value \(1\) on this same \(w\), and hence survive the surjectivity filter. Their differences span the rational annihilator of \(Ew\). That annihilator is an \(E\)-subspace of codimension one; adjoining \(y\) gives the entire \(E\)-dual. Consequently **the acquired catalogue contains \(t=D/4\) \(E\)-independent unit rows on every primitive minimum**. When \(D=4\), the original single unit row already suffices and the empty kernel causes no exception.

## 3. Paid subset coverage, and the remaining completion inequality

For any \(1\le k\le t\), enumerate all \(k\)-subsets of \(\mathcal Y\), or sample such a subset uniformly. For each primitive minimum, at least \(\binom tk\) subsets consist of independent rows taking value \(1\) on that same word. Thus the hit probability is at least
\[
 \frac{\binom tk}{\binom Pk}\ge\frac1{\binom Pk}\ge P^{-k},
 \qquad P=|\mathcal Y|.                                           \tag{4}
\]
For \(k=O(\log D)\), the entire support search and inverse hit probability are quasipolynomial. Independent repetitions give the usual additional \(\log(1/\varepsilon)\) factor. This success event means independent same-word unit readings; it does not mean successful energy completion. Initial acquisition error is separately amplified under its prior contract.

For each named subset, compute its actual joint \(O\)-reading map, consistency of the target \((1,\ldots,1)\), an original integral affine preimage and the exact ordinary kernel. Dependent and empty branches are rejected at their charged polynomial normal-form cost. A successful independent branch has ordinary fiber dimension \(D-4k\). Its continuous closest point \(t_{\mathcal S}\) and rational energy are computed in the original Gram. If it contains \(w\), orthogonal projection gives \(q(w-t_{\mathcal S})=\mu-q(t_{\mathcal S})\).

To invoke an original-mark arbitrary-target list operation with squared first-filtration scale \(s\) and completion factor \(\gamma\), the still-needed useful branch is
\[
             \mu-q(t_{\mathcal S})\le s/\gamma^2.                 \tag{5}
\]
The catalogue theorem supplies no such inequality. The target list must be run in the original marked lattice under the [marked arbitrary-target list contract](../dyadic-single-row/HN_DECODING_INDEX.md), SHA256 c501663870d9d6ffd23a772945ac16dac7018543ccda59388e3d194ea770f9cd, retaining its fixed-rank, success/amplification and original-height premises; all branches must be charged. There is no claim of a cheap exact CVP solver in the growing-rank ordinary affine kernel.

## 4. Independent coverage does not imply an energy gain

Here is a deliberately chosen catalogue, **not the catalogue constructed in Section 2**. Let \(n\ge16\) be dyadic, \(t=n/4\), \(R_n=\mathbb Z[\zeta_{2n}]\), and take its coefficient metric. Over \(O=\mathbb Z[\zeta_{2n}^{t}]\), write \(R_n=\bigoplus_{l=0}^{t-1}Oe_l\), \(e_l=\zeta_{2n}^l\). These \(O\)-summands are orthogonal and have the quartic coefficient metric. This is a source of ring rank one over \(R_n\), not a growing-rank source in disguise. Its minima are exactly \(\eta^ae_l\), \(0\le a<8\), \(0\le l<t\), and \(\mu=1\).

For each \(l\), let \(v_1,\ldots,v_{t-1}\) be all other coordinate units, and let \(v_t=-\sum_{i<t}v_i\). Set \(M=t\). For every pair \((l,a)\), include the \(t\) rows \(y_{l,a,i}=\eta^a(e_l+Mv_i)\). This catalogue has \(8t^2\) rows, polynomial height, and row squared norm at most \(1+M^2(t-1)\). Every row defines a surjective reading because its \(e_l\)-coefficient is a unit.

For a fixed minimum \(w=\eta^ae_l\), precisely its own \(t\) rows take value \(1\): another center has coefficient \(0\) or \(\pm M\) at \(e_l\), and another phase at the same center gives a nontrivial eighth root. Its own rows span the entire \(E\)-dual, since \(\sum_i v_i=0\), their sum is \(tw\), and the remaining coordinates are recovered by differences. Thus this is polynomial-size full independent coverage on every minimum.

Nevertheless, take any \(k\le t/2\) correct rows, and let \(V_{\mathcal S}\) have their \(v_i\) as columns. If \(v_t\) is absent, \(V_{\mathcal S}^*V_{\mathcal S}=I\). If it is present, the other diagonal entries are \(1\), its diagonal is \(t-1\), and its off-diagonal entries are \(-1\). The Schur complement of \(V_{\mathcal S}^*V_{\mathcal S}-I/2\) is
\[
             t-\tfrac32-2(k-1)=t-2k+\tfrac12>0.
\]
Hence \(V_{\mathcal S}^*V_{\mathcal S}\succeq I/2\). Removing the common unit phase, the real Gram of the selected normals is \(\mathbf1\mathbf1^{\mathsf T}+M^2V_{\mathcal S}^*V_{\mathcal S}\). The other three quartic coefficient components have target zero. The exact continuous center therefore satisfies
\[
 q(t_{\mathcal S})=
 \mathbf1^{\mathsf T}(\mathbf1\mathbf1^{\mathsf T}
             +M^2V_{\mathcal S}^*V_{\mathcal S})^{-1}\mathbf1
 \le\frac{2k}{M^2},\qquad
 1-q(t_{\mathcal S})\ge1-\frac1t.                                \tag{6}
\]
In particular logarithmically many independent covered rows need not reach any fixed residual threshold less than \(1\) as \(t\) grows. The standard coordinate catalogue on this easy source succeeds with one row; the example excludes only an inference from unit coverage, independence and polynomial height alone. It does not obstruct a better input-dependent catalogue, a special selection theorem for Section 2, or another tensor construction.

On this coefficient source, use the standard ordinary dual basis and enlarge the permissible bound to R>=D. For every row with i<t, the one-coordinate correction -eta^a M v_i has magnitude M=t<=D<=24R^4, so it is admitted by the sparse augmentation and leaves eta^a e_l. Thus even augmenting this chosen catalogue can repair the example; it is not a counterexample to the acquired bank.

Author scope check: the positive result is deterministic acquired independent-row coverage, with a separately priced sparse-subset/RANSAC option. The quantitative example concerns another explicit valid catalogue. Neither result supplies or rules out the energy inequality (5) on arbitrary input.

Full analytical coverage through (6), Sections 1--4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
