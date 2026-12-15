# An integral form vanishing on flags, with a positive low-rank completion

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 25 — 10 December 2026.** We seek an integral symmetric form \(q\) that vanishes on every flag power. Such a form cannot itself give a positive length on those vectors. We construct an integral functional \(\chi\) at the same time, so that adding the scaled square \(\chi^2/k^2\) makes \(q\) positive definite. The new metric has two further properties. Its majorant on flags avoids a factor equal to the dimension of the flag representation, apart from the logarithmic dependence specified below. And every rank-one submodule of positive degree is a flag line.

The input consists of majorants on the component lattices. The construction uses the dual-Gaussian sampler from the rounding chapter, classical random signs, and exact arithmetic. The rank-two oracle and the probabilistic theorem about rank-one submodules in Section 22.7 of the primary paper enter only in the subsequent improvement step.

## 1. Actual modules, forms and previously proved interfaces

Let \(E\) be the totally real dyadic cyclotomic field of degree \(N\), let \(O\) be its ring of integers, and let \(U\) be an \(O\)-lattice of native rank \(\delta\ge2\) with positive \(E\)-valued metric. Fix

\[
0<g<\delta,\qquad 4\le m=2j\le D,\qquad t=g(\delta-g),\qquad e_*=4t+8.
\]

Write \(\Sigma=L_{m\omega_g}(U)\) and \(\Sigma'=L_{j\omega_g}(U)\), with metrics \(T,T'\), and set \(R=\operatorname{rank}_O\Sigma\). The nonzero exterior product \(u_1\wedge\cdots\wedge u_g\) records a \(g\)-dimensional subspace. A *flag power* is a scalar multiple of \((u_1\wedge\cdots\wedge u_g)^{\otimes m}\). The sets \(P_v,P'_v\) consist of complex unit flag powers in the respective representations. We extend forms complex bilinearly and use \(T_v(z,\bar z)\) for the squared norm. The operator norm \(\|F\|_v\) of a real symmetric form is the least \(a\) such that \(-aT_v\le F_v\le aT_v\).

The preceding algebraic and quantitative chapters construct the following objects on the given lattices. The space \(S\) of symmetric forms on \(\Sigma_E\) has components indexed by the even-size partitions \(\alpha\) in \(A_m^+\), ordered by increasing size. The component lattices \(\Sigma_\alpha\), equivariant maps \(R_\alpha\), and component maps \(F\mapsto[F]_\alpha\) give the decomposition

\[
F=\sum_\alpha\iota_\alpha([F]_\alpha),\qquad \iota_\alpha(u)=u R_\alpha.
\]

The \(O\)-valued correction maps \(\vartheta_\alpha\) satisfy

\[
\vartheta_\alpha(u)-2\iota_\alpha(u)\in S_{>\alpha},\quad \vartheta_\alpha(\Sigma_\alpha^\vee)\ \text{takes values in }O\text{ on }\Sigma.\tag{1}
\]

Here \(\Sigma_\alpha^\vee=\operatorname{Hom}_O(\Sigma_\alpha,O)\). Define

\[
S_e=\{F:[F]_\alpha=0\ \text{whenever }|\alpha|<e\},\qquad \operatorname{pr}_* F=\sum_{|\alpha|<e_*}\iota_\alpha([F]_\alpha).\tag{2}
\]

Thus \(\ker\operatorname{pr}_*=S_{e_*}\). The empty partition is the only label below size two. The flag-power theorem identifies \(S_2\) with the space of forms vanishing on every flag power, over \(E\) and at all complexified places. It also says that a nonzero \(y\) is a flag vector if \(R_\alpha(y\otimes y)=0\) for every nonempty even \(\alpha\). The odd components of \(y\otimes y\) vanish automatically.

The quantitative chapter bounds the cardinality of every norming set used below by the same \(n_Z\), with \(\log n_Z=O(\delta^2\log(2\delta m))\). We may take

\[
D_{\max}=(1+2m)^{\delta(\delta-1)/2},\qquad n_Z=2^{e_*+3}D_{\max}^3.
\]

The algorithm uses only this cardinality bound. For every place \(v\) there are at most \(n_Z\) pairs of complex \(T\)-unit vectors such that, for every \(F\),

\[
\|\operatorname{pr}_* F\|_v\le c_*\max_{(z,z')}|F_v(z,z')|,\qquad c_*=2^{3t+3e_*}.\tag{3}
\]

In particular \(\|\operatorname{pr}_* F\|_v\le c_*\|F\|_v\). There is also a set \(Z_v\subseteq P_v\) of at most \(n_Z\) flags with

\[
\|u\|_{P_v}\le\|\iota_0(u)\|'_v\le 2^t\max_{z\in Z_v}|u(z)|.\tag{4}
\]

where \(\iota_0(u)=uR'_{\varnothing}\) and \(R'_{\varnothing}:\Sigma'_E\otimes\Sigma'_E\to\Sigma_E\) is the normalized Cartan projection. The module \(\Sigma\) is the saturated symmetric submodule of \(\Sigma'\otimes\Sigma'\), and

\[
P_v=\{p'\otimes p':p'\in P'_v\},\qquad \iota_0(u)(p',p')=u(p'\otimes p').\tag{5}
\]

A *majorized form* on a module with metric \(T\) and flags \(P\) consists of a symmetric positive definite \(O\)-valued form \(\phi\), a positive \(E\)-valued metric \(G\), and a positive rational bound \(s\). At every place these data satisfy

\[
\operatorname{Tr}(G_v^{-1}\phi_v)\le 1,\qquad \sup_{p\in P_v}G_v(p,\bar p)\le s.\tag{6}
\]

We also call \((G,s)\) a majorant for a positive metric \(K\) when (6) holds with \(K\) in place of \(\phi\). This allows a nonintegral \(K\). The underlying ordinary metric uses the normalized trace \(\operatorname{Tr}_{E/\mathbb Q}/N\).

We will use two already proved rounding algorithms. Set

\[
\Theta_0(N,n_Z)=17N\sqrt{\ln(2Nn_Z)}.
\]

First, suppose a majorized form has bound \(s\) and an injective linear map \(\iota\) satisfies a finite norming inequality with coefficient \(\epsilon\). One can round any given center \(c\) to a functional \(\chi\) in the dual module with

\[
\pm\iota(\chi-c)\le \rho A,\qquad \rho\ge\Theta_0\epsilon\sqrt{s}.\tag{7}
\]

This takes at most two Gaussian calls in expectation, conditionally on every preceding history. Second, consider an interval \(B\) in the lattice filtration. Component majorants with bounds \(s_\alpha\) and rational radii \(\rho_\alpha\ge\Theta_0\epsilon_\alpha\sqrt{s_\alpha}\) permit rounding \(F_*\) to an \(O\)-valued form \(F\) with

\[
F-F_*-X\ \text{lies in the components after } B,\qquad \|X\|_v\le 2\sum_{\alpha\in B}\rho_\alpha.\tag{8}
\]

Both \(F\) and \(X\) start in the first component of \(B\). This uses \(|B|\) accepted roundings and at most \(2|B|\) Gaussian calls in expectation. The simultaneous height theorem bounds every accepted functional, center and partial sum polynomially in the entire original input to this call, with an absolute exponent.

## 2. Parameters and the statement to be constructed

For every nonempty even label put

\[
w_\alpha=\begin{cases}\epsilon_\alpha,&|\alpha|<e_*,\\
(3j)^t\epsilon_\alpha,&|\alpha|\ge e_*.\end{cases}
\]

Here the \(\epsilon_\alpha\) are the powers of two constructed in the quantitative chapter. Let \(P_j\) denote the set of nonempty even labels. The input gives a majorized form \((\phi,G_\Sigma,s)\) on \(\Sigma\) and a majorized form \((\phi_\alpha,G_\alpha,s_\alpha)\) on each \(\Sigma_\alpha\) for \(\alpha\in P_j\). The bound \(s\) is a power of two. Choose a power of two \(\Theta\) and set

\[
E_\Omega=\Theta^{-22}s.
\]

The input hypothesis is the actual weighted bound

\[
\sum_{\alpha\in P_j}w_\alpha\sqrt{s_\alpha}\le E_\Omega.\tag{9}
\]

The notation \(E_\Omega=e^\Omega\) stands for this rational number. The algorithm uses (9) as its input hypothesis for every even \(m\ge4\). The separate asymptotic weight theorem assumes \(m\ge2^{\delta^2}\). Thus (9) itself suffices in this chapter.

The parameter \(\Theta\) depends only on \(N,\delta,D\). It can be chosen as a sufficiently large power of

\[
\Delta=2^{\delta^2}N\lceil\log_2 D\rceil,\tag{10}
\]

rounded upward to a power of two. This differs from the primary paper's \(2^{\delta^2}N\log D\) by fixed factors only. The following bounds suffice here. Put \(\epsilon=2^{-7}/c_*\), take \(n_s\) to be the least power of two at least \(\Theta^{1/4}\), and choose the least integer \(i_0\ge1\) with

\[
2^{-i_0}(2c_*+3/32)\le\frac1{16R}.\tag{11}
\]

We require

\[
\begin{aligned} \sqrt{\Theta}&\ge\max(128,\Theta_0), & \Theta^{3/2}&\ge 4\cdot 2^t\Theta_0,\\
6i_0 n_s^2+1&\le\Theta, & \frac{n_s}{2^{2t+6}}&\ge\ln(8Nn_Z n_s),\\
\frac{\epsilon^2 n_s}{32}&\ge\ln(16Nn_Z). \end{aligned}\tag{12}
\]

Each logarithm on the right can be replaced by a larger integer binary-length bound, and square roots can be compared by squaring. These tests therefore use integer and rational arithmetic. The least \(i_0\) satisfying (11) is \(O(\delta^2+\log R)\). Also \(R\le(m+1)^t\le(3j)^t\) and \(\log n_Z=O(\delta^2\log(2\delta m))\). Consequently \(\Theta=\Delta^C\), rounded upward to a power of two, satisfies all the bounds for sufficiently large absolute \(C\), uniformly for every \(g\) and \(m\le D\). Indeed \(n_s\) has order \(\Theta^{1/4}\), while the other factors in the last two tests of (12) are fixed powers of \(\Delta\) or logarithms of \(\Theta\). In the majorant bound, \(n_s^2\) has order \(\Theta^{1/2}\).

Choose a dyadic rational \(L\) and set the remaining parameters by

\[
\sqrt{\Theta E_\Omega}\le L\le4\sqrt{\Theta E_\Omega},\qquad \lambda=L^2,\quad r=\Theta^{11},\quad k=r\Theta,\quad I=kL.\tag{13}
\]

These numbers are rational, and \(\Theta E_\Omega\le\lambda\le16\Theta E_\Omega\). Here \(r\) and \(k\) are scalars.

**Theorem 1 (integral flag-vanishing form).** From the stated input one constructs an \(O\)-valued symmetric form \(q\) on \(\Sigma\), a functional \(\chi\in\Sigma^\vee\), and a positive \(E\)-valued metric \(G\), such that

\[
\begin{aligned}
K=q+\frac{\chi^2}{k^2}&>0, & K&\ge\frac{\lambda}{16R}T,\\
\operatorname{Tr}(G_v^{-1}K_v)&\le1, & \|G_v\|_{P_v}&\le\Theta\lambda .
\end{aligned}\tag{14}
\]

Moreover \(q\) vanishes at every flag power over \(E\),

\[
\|\chi_v\|_{P_v}\le 5I/4,\qquad |\chi_v(p)|\ge 3I/4\quad\text{for every real }p\in P_v,\tag{15}
\]

and every saturated rank-one submodule \(\mathfrak c y_0\) of positive degree for \(K\) satisfies

\[
R_\alpha(y_0\otimes y_0)=0\qquad(\alpha\in P_j).\tag{16}
\]

Thus every such positive-degree line is a flag line. The algorithm certifies every output by exact tests. With the proved sampler it uses at most \(2(1+|P_j|)\) Gaussian calls in expectation, together with at most \(2i_0\) classical sign trials in expectation. Section 8 gives the arithmetic and height bounds. The construction uses no rank-two oracle.

We construct the functional in Sections 3 and 6. Sections 4 and 5 construct the positive completion and prove its majorant bound (14).

## 3. A square which agrees with a metric on flag powers

Let \(\psi_0\) be the restriction to \(\Sigma_E\) of the functional \(x\otimes y\mapsto T'(x,y)\). For a functional \(\psi\) satisfying the first inequality below, define \(T'_\psi\) and \(Q_\psi\) by

\[
\begin{gathered}
\pm\iota_0(\psi-\psi_0)\le T'/4,\\
T'_\psi=T'+\iota_0(\psi-\psi_0),\qquad Q_\psi=(T'_\psi\otimes T'_\psi)|_{\Sigma}.
\end{gathered}\tag{17}
\]

**Lemma 2.** These forms satisfy

\[
\begin{aligned} \tfrac9{16}T&\le Q_\psi\le\tfrac{25}{16}T, & Q_\psi-\psi^2&\in S_2,\\
|\psi(p)|&\le\tfrac54\quad(p\in P_v), & |\psi(p)|&\ge\tfrac34\quad(p\in P_v\text{ real}). \end{aligned}\tag{18}
\]

**Proof.** The hypothesis gives \(\tfrac34T'\le T'_\psi\le\tfrac54T'\). Diagonalize the positive operator relative to \(T'\). Its tensor square lies between \(9/16\) and \(25/16\) times \(T'\otimes T'\). Restriction gives the first bound. For \(p=p'\otimes p'\in P_v\), (5) gives

\[
T'_\psi(p',p')=T'(p',p')+(\psi-\psi_0)(p)=\psi(p).
\]

Therefore \(Q_\psi(p,p)=\psi(p)^2\), proving membership in \(S_2\). For a real symmetric positive form \(A\), \(|A(z,z)|\le A(z,\bar z)\), so \(|\psi(p)|\le5/4\). If \(p\) is real, compare \(p'\otimes p'\) with its conjugate. The equality gives \(\bar p'=\pm p'\), so \(p'\) is real or \(i\) times a real vector. Thus \(|T'_\psi(p',p')|=T'_\psi(p',\bar p')\ge3/4\), giving the lower bound on real flags. □

We will round \(\lambda(Q_\psi-\psi^2)\) to obtain \(q\), while keeping the square term \(\chi^2/k^2\) exact. A full-rank approximation to \(\lambda T\) would give a majorant of size at least \(\lambda R\). The next lemma removes that dimension factor modulo the high components.

## 4. Classical low-rank approximation modulo the high components

**Lemma 3.** Let \(b>0\) be rational and let \(B\) be a given symmetric \(E\)-form with \(0\le B\le bT\) at every place. One can compute functionals \(f_1,\ldots,f_{n_s}\) on \(\Sigma_E\) such that

\[
A=\frac1{n_s}\sum_i f_i^2,\qquad \|A_v\|_{P_v}\le n_s b,\qquad \|\operatorname{pr}_*(B-A)\|_v\le b/32.\tag{19}
\]

Each independent classical sign trial succeeds with probability at least one half. The output bit lengths are polynomial in the encoding length of \((\Sigma,T)\), in the given \(b\), and in the fixed parameters, independently of the bit length of \(B\). Work per trial is also polynomial in the input length of \(B\). The algorithm uses neither a Gaussian nor a rank-two oracle.

**Proof (algorithm and rounding).** Diagonalize \(B\) over \(E\) as

\[
B=\sum_{l\le R} h_l u_l^2,
\]

with totally positive \(h_l\) and with zero summands permitted. Exact semidefinite elimination gives this decomposition. A nonzero pivot is positive at every embedding, and a zero diagonal of a positive semidefinite form has zero row. For independent uniform signs \(s_{il}\in\{-1,1\}\), form at each place

\[
\widehat f_{i,v}=\sum_l s_{il}\sqrt{h_{l,v}}\,u_{l,v}.
\]

Use the positive real square roots for this approximation. For a complex \(T\)-unit vector \(z\), Cauchy–Schwarz gives \(|\widehat f_{i,v}(z)|^2\le R B_v(z,\bar z)\le Rb\).

Let \(e_a\) be the given \(E\)-basis, and let \(\tau_0>0\) be a rational lower bound for the least eigenvalue of every \(T_v\) in this basis. The encoding lemmas compute such a bound with polynomial bit length. In the fixed integral basis \(\theta_j\) of \(E\), round the family of values \(\widehat f_{i,v}(e_a)\) to one element \(f_i(e_a)\in2^{-\ell}O\), with

\[
|f_{i,v}(e_a)-\widehat f_{i,v}(e_a)|\le 2^{1-\ell}N,\qquad 2^{1-\ell}N\le \frac{\epsilon}{3R}\sqrt{b\tau_0}.\tag{20}
\]

Choose the least \(\ell\ge0\) satisfying the second inequality. For the first, express the family of real embeddings in the \(\theta\) basis and round its real coefficients with certified precision. Each \(|\theta_{j,v}|\le2\), and the rounded coefficients specify the same element of \(E\) at all places.

For a \(T\)-unit vector \(z\), the sum of the absolute basis coordinates is at most \(\sqrt{R/\tau_0}\). Hence

\[
\begin{aligned}|(f_i-\widehat f_i)(z)|&\le\frac{\epsilon}{3}\sqrt{\frac bR},\\
|f_i(z)f_i(z')-\widehat f_i(z)\widehat f_i(z')|&\le\epsilon b. \end{aligned}\tag{21}
\]

for unit \(z,z'\). Expanding the product bounds its error by \((2\epsilon/3)b+(\epsilon^2/(9R))b\le\epsilon b\). The values \(\widehat f_i(e_a)\) have absolute value at most \(\sqrt{RbT(e_a,e_a)}\), so (20) gives the output-height bound independently of the denominators or diagonalization of \(B\).

Let \(\rho_0\) be a power of two with \(n_s b/4<\rho_0^2\le n_s b\). Compute \(A\) and accept exactly when

\[
\begin{aligned}
\|\operatorname{pr}_*(B-A)\|_v&\le b/32 &&\text{at every }v,\\
\pm\iota_0(f_i)&\le\rho_0 T' &&\text{for every }i.
\end{aligned}\tag{22}
\]

These are inequalities between given \(E\)-forms, so the arithmetic of the preceding chapters decides them exactly. The norming points in (3) and (4) are needed only for the proof. The second test and (4) give \(\|A_v\|_{P_v}\le\rho_0^2\le n_s b\).

**Moment bounds.** Write \(Y=\sum_l s_l c_l\) with real coefficients and variance \(d^2\). In the expansion of an even moment, a repeated even power of a Rademacher sign has expectation one, while the corresponding Gaussian even moment is at least one. The odd powers have expectation zero in both expansions. Hence

\[
\mathbb E|Y|^{2a}\le(2a-1)!!\,d^{2a}\le a!(2d^2)^a.
\]

For complex \(Y=\widehat f_i(z)\), the variances of its real and imaginary parts add to \(B_v(z,\bar z)\le b\). Apply the triangle inequality in \(L^a\) to their squares. With \(Y'=\widehat f_i(z')\), Cauchy–Schwarz gives

\[
\mathbb E|Y|^{2a}\le a!(2b)^a,\qquad \mathbb E|YY'|^a\le a!(2b)^a,\qquad \mathbb E\exp\!\left(\frac{|Y|^2}{4b}\right)\le 2.\tag{23}
\]

Let \(X\) be the real or imaginary part of either \(YY'\) or \(-YY'\). For \(0\le\mu\le1/(4b)\), the power series and (23) give

\[
\mathbb E\exp(\mu X)\le\exp(\mu\,\mathbb E X+8b^2\mu^2).\tag{24}
\]

Indeed, the absolute contribution of terms of order at least two is at most \(\sum_{a\ge2}(2b\mu)^a\le8b^2\mu^2\). Here \(Y\) and \(Y'\) can be dependent. The next estimate uses independence across rows \(i\).

**Probability of acceptance.** The mean of \(\widehat f_i(z)\widehat f_i(z')\) is \(B_v(z,z')\). Apply Markov's inequality to (23) and to the product over \(i\) of (24), with \(\mu=\epsilon/(16b)\). For all the norming points, the probability of a failure is at most

\[
2Nn_Z n_s\exp\!\left(-\frac{n_s}{2^{2t+6}}\right)+4Nn_Z\exp\!\left(-\frac{\epsilon^2 n_s}{32}\right).\tag{25}
\]

On the complementary event, both bounds below hold simultaneously.

\[
\begin{aligned} |\widehat f_i(z)|^2&\le 2^{-2t-4}n_s b &&(z\in Z_v),\\
\left|\frac{1}{n_s}\sum_i \widehat f_i(z)\widehat f_i(z')-B_v(z,z')\right| &\le \sqrt{2}\,\epsilon b &&((z,z')\in Z_v^{(2)}). \end{aligned}
\]

Bound each real and imaginary deviation in the second event by \(\epsilon b\) and count both signs. This gives the factor four in (25). The bounds (12) make each summand there at most one quarter. Since \(\epsilon\le2^{-t-2}\), (21) implies

\[
|f_i(z)|\le 2^{-t-1}\sqrt{n_s b}\qquad(z\in Z_v).
\]

Equation (4) then gives \(\pm\iota_0(f_i)\le\sqrt{n_s b}\,T'/2<\rho_0T'\). For the paired tests, (21) gives \(|(A-B)(z,z')|\le3\epsilon b\), and (3) gives \(\|\operatorname{pr}_*(A-B)\|\le3c_*\epsilon b\le b/32\). Both tests pass on this event. Each fresh trial therefore succeeds with probability at least one half, conditionally on any earlier choices that determined \(B\). Failed trials discard their data. □

## 5. Completing prescribed low components by an integral high part

We first treat an arbitrary form \(\Psi\). Section 6 will take \(\Psi\) to be a square.

**Proposition 4.** Let \(\lambda>0\) be rational. Suppose \(F\) is \(O\)-valued and symmetric, and \(\Psi,K_0\) are given symmetric \(E\)-forms with

\[
F+\Psi-K_0\in S_{e_*},\qquad \frac{\lambda}{2}T\le K_0\le 2\lambda T.
\]

Put \(\lambda_0=\lambda/(16R)\). For every \(\alpha\) with \(|\alpha|\ge e_*\), suppose we have a component majorant and a rational radius \(\rho_\alpha\ge\sqrt{\Theta}\,\epsilon_\alpha\sqrt{s_\alpha}\), with

\[
2\sum_{|\alpha|\ge e_*}\rho_\alpha\le \lambda_0.\tag{26}
\]

One can construct an \(O\)-valued form \(F'\in F+S_{e_*}\) and a metric \(G\) such that

\[
\begin{aligned}
K=F'+\Psi&\ge\lambda_0T, & K-K_0&\in S_{e_*},\\
\operatorname{Tr}(G_v^{-1}K_v)&\le1, & \|G_v\|_{P_v}&\le\Theta\lambda .
\end{aligned}\tag{27}
\]

**Proof (low-rank approximation).** Reserve \(3\lambda_0T\) from \(K_0\) for the correction at the end. Set \(K_1=K_0-3\lambda_0T\) and \(b=3\lambda\). The hypotheses give \((\lambda/4)T\le K_1\le2\lambda T\). Starting with \(W_0=0\), apply Lemma 3 at each step \(0\le i<i_0\) to the form \(B_i\), and retain its projected error \(W_{i+1}\) as follows.

\[
B_i=K_1+2W_i,\qquad A_i=\frac1{n_s}\sum_l f_{il}^2,\qquad W_{i+1}=\operatorname{pr}_*(B_i-A_i).\tag{28}
\]

By induction, \(\|W_i\|_v\le3\lambda/32\). Indeed the bound at step \(i\) places \(B_i\) between \(\lambda T/16\) and \((35/16)\lambda T\), hence between \(0\) and \(bT\). Lemma 3 then bounds \(W_{i+1}\) by \(b/32=3\lambda/32\). Each \(W_i\) lies in the image of \(\operatorname{pr}_*\). Expanding the recurrence gives

\[
W_i=(2^i-1)\operatorname{pr}_*K_1-\sum_{i'<i}2^{i-1-i'}\operatorname{pr}_*A_{i'}.\tag{29}
\]

Let

\[
K_*=\sum_{i<i_0}2^{-i-1}A_i,\qquad W_*=\operatorname{pr}_*(K_1-K_*).
\]

Equation (29) gives \(W_*=2^{-i_0}(\operatorname{pr}_*K_1+W_{i_0})\). By (3), \(\|\operatorname{pr}_*K_1\|\le2c_*\lambda\), so (11) gives \(\|W_*\|\le\lambda_0\). The definition of \(W_*\) also gives

\[
K_*+W_*-K_1\in S_{e_*}.\tag{30}
\]

**Integral high-component correction.** Define

\[
F_*=K_*+W_*+3\lambda_0 T-\Psi-F.
\]

By (30) and the hypothesis, \(F_*\in S_{e_*}\). Apply (8) to the final interval of high-size labels, using \(\sqrt{\Theta}\ge\Theta_0\). As this interval ends the filtration, (8) and (26) produce an \(O\)-valued \(F''\in S_{e_*}\) with

\[
\|F''-F_*\|_v\le\lambda_0.
\]

If the interval is empty, \(S_{e_*}=0\) and \(F_*=F''=0\). In either case set \(F'=F+F''\) and write

\[
K=F'+\Psi=K_*+K_2,\qquad K_2=W_*+3\lambda_0 T+(F''-F_*).
\]

Both errors in \(K_2\) have norm at most \(\lambda_0\). The reserved term therefore gives \(\lambda_0T\le K_2\le5\lambda_0T\). Since \(K_*\) is a sum of squares, \(K\ge\lambda_0T>0\). The original congruence \(F+\Psi-K_0\in S_{e_*}\) is preserved by adding \(F''\), so \(K-K_0\in S_{e_*}\).

**A majorant with a small flag bound.** Put

\[
G=2i_0 n_s K_*+2R K_2.\tag{31}
\]

The rank of \(K_*\) is at most \(i_0 n_s\). If \(A\ge0\) has rank \(d\) and \(H\ge cA\) is positive definite with \(c>0\), the nonzero eigenvalues of \(H^{-1/2}AH^{-1/2}\) are at most \(1/c\). Thus \(\operatorname{Tr}(H^{-1}A)\le d/c\). Apply this bound to the two terms \(K_*,K_2\) separately, with \(H=G\) in (31). Each contributes at most one half to the trace of \(G^{-1}K\). Also \(\|K_*\|_P\le n_s b\), since the positive weights \(2^{-i-1}\) sum to less than one. Hence

\[
\|G\|_P\le 2i_0 n_s^2 b+10R\lambda_0\le(6i_0 n_s^2+1)\lambda\le\Theta\lambda.\tag{32}
\]

Formula (31) constructs \(G\) from explicit matrices over \(E\). □

## 6. Construction of \(\chi\) and \(q\)

To prove the first assertions of Theorem 1, use \(s=\Theta^{22}E_\Omega\) and \(I=k\sqrt\lambda\). Equations (12) and (13) give

\[
\frac{I}{4\sqrt{s}}\ge\frac{\Theta^{3/2}}4\ge 2^t\Theta_0.
\]

Apply (7) on \(\Sigma\) with center \(I\psi_0\), map \(\iota_0\), comparison metric \(T'\), and radius \(I/4\). Here (4) supplies the finite norming inequality. The output \(\chi\in\Sigma^\vee\) satisfies

\[
\pm\iota_0(\chi-I\psi_0)\le IT'/4.
\]

Set \(\psi=\chi/I\). Lemma 2 now gives (15).

For each \(\alpha\in P_j\), choose a power of two \(\rho_\alpha\) between \(\sqrt{\Theta}\,\epsilon_\alpha\sqrt{s_\alpha}\) and four times that number, using comparisons of rational squares. By (9), the definition of \(w_\alpha\), and \(\lambda\ge\Theta E_\Omega\),

\[
\begin{aligned} 2\sum_{|\alpha|<e_*}\rho_\alpha&\le 8\sqrt{\Theta}\,E_\Omega\le\lambda/16,\\
2\sum_{|\alpha|\ge e_*}\rho_\alpha&\le 8\sqrt{\Theta}\,(3j)^{-t}E_\Omega\\
&\le \frac{\lambda}{16(3j)^t}\le\frac{\lambda}{16R}=\lambda_0. \end{aligned}\tag{33}
\]

The two estimates use \(\sqrt{\Theta}\ge128\). Each low-label radius is at most \(\lambda/32\), and each high-label radius is at most \(\lambda_0\). Also \(\rho_\alpha\ge\Theta_0\epsilon_\alpha\sqrt{s_\alpha}\), as required by (8).

The form \(\lambda(Q_\psi-\psi^2)\) belongs to \(S_2\). The nonempty labels of size below \(e_*\) form an interval beginning with the first nonempty even label, the partition \((2)\). Applying (8) to this interval returns an \(O\)-valued \(F\in S_2\) and a symmetric error \(X\) with

\[
\|X\|_v\le\lambda/16,\qquad F-\lambda(Q_\psi-\psi^2)-X\in S_{e_*}.\tag{34}
\]

Set

\[
\Psi=\lambda\psi^2=\chi^2/k^2,\qquad K_0=\lambda Q_\psi+X.
\]

Then \(F+\Psi-K_0\in S_{e_*}\), while (18) and (34) give

\[
\frac{\lambda}{2}T\le K_0\le\frac{13\lambda}{8}T\le 2\lambda T.
\]

The high-label data satisfy Proposition 4 by (33). Apply the proposition and take \(q=F'\). Since \(q\in F+S_{e_*}\subseteq S_2\), it is \(O\)-valued, symmetric, and vanishes on every flag power. Equation (27) gives (14) with \(K=q+\chi^2/k^2\).

The vanishing of \(q\) on flags makes its square correction essential for positive definiteness. The metric \(K\) retains the rational denominator \(k^2\). The integral form \(q+\chi^2=K+(1-k^{-2})\chi^2\) is positive definite as well, since \(k\ge1\).

## 7. Why every positive-degree line is a flag line

Let \(\mathfrak c y_0\) be a saturated rank-one submodule of \(\Sigma\) of positive degree for \(K\), where \(\mathfrak c\) is its coefficient ideal. In the normalized-trace convention its degree is

\[
\deg_K(\mathfrak c y_0)=-\frac1N\ln\operatorname{Nm}(\mathfrak c)-\frac1{2N}\sum_v\ln K_v(y_0,y_0).
\]

Thus positive degree is equivalent to

\[
\operatorname{Nm}(\mathfrak c)^2\prod_v K_v(y_0,y_0)<1.\tag{35}
\]

Suppose a nonempty component of \(y_0\otimes y_0\) is nonzero. Take the last such label \(\alpha\) in the ordered tensor filtration. Odd components vanish by symmetry, so \(\alpha\in P_j\). Put \(z=R_\alpha(y_0\otimes y_0)\). Keeping the coefficient ideals in the lattice filtration gives

\[
\mathfrak c^2 z\subseteq\Sigma_\alpha.\tag{36}
\]

Indeed, \(\mathfrak c^2(y_0\otimes y_0)\) belongs to the tensor-square lattice and has no components after \(\alpha\). Applying its associated quotient map gives (36).

Integrality and positivity of \(\phi_\alpha\) imply that \(a=\phi_\alpha(z,z)\) is a nonzero totally positive element of \(\mathfrak c^{-4}\). We will show \(a_v\le K_v(y_0,y_0)^2\) at every place and then use the norm of the ideal \((a)\mathfrak c^4\).

Fix \(v\) and set \(u=\phi_{\alpha,v}(\,\cdot\,,z)\). Suppressing \(v\) in the local forms, apply the component estimate, Cauchy–Schwarz for \(\phi_\alpha\), and \(\phi_\alpha\le G_\alpha\) to get

\[
\begin{aligned} \phi_\alpha(z,z)&=\iota_\alpha(u)(y_0,y_0)\\
&\le\epsilon_\alpha\|u\|_{P_\alpha}T(y_0,y_0)\\
&\le\epsilon_\alpha\sqrt{s_\alpha}\sqrt{\phi_\alpha(z,z)}\,T(y_0,y_0). \end{aligned}
\]

Divide by the positive square root of \(a_v\) and use \(\rho_\alpha\ge\epsilon_\alpha\sqrt{s_\alpha}\) to get

\[
\sqrt{a_v}\le\rho_\alpha T_v(y_0,y_0).\tag{37}
\]

For \(|\alpha|\ge e_*\), (33) and \(K\ge\lambda_0T\) bound the right side by \(K_v(y_0,y_0)\). For \(|\alpha|<e_*\), maximality of \(\alpha\) means that all components of size at least \(e_*\) vanish on \(y_0\otimes y_0\). Every form in \(S_{e_*}\), in particular \(K-K_0\), therefore vanishes at \((y_0,y_0)\). Hence

\[
K_v(y_0,y_0)=K_{0,v}(y_0,y_0)\ge\frac{\lambda}{2}T_v(y_0,y_0)\ge\rho_\alpha T_v(y_0,y_0).
\]

This proves \(a_v\le K_v(y_0,y_0)^2\) in both cases. The integral ideal \((a)\mathfrak c^4\) has norm at least one, so \(|\operatorname{Nm}_{E/\mathbb Q}(a)|\ge\operatorname{Nm}(\mathfrak c)^{-4}\). But (35) gives

\[
|\operatorname{Nm}(a)|\le\prod_v K_v(y_0,y_0)^2<\operatorname{Nm}(\mathfrak c)^{-4},
\]

a contradiction. Thus (16) holds, and the flag-power recognition theorem identifies the given line as a flag line. This implication assumes a positive-degree line. Its existence and acquisition are separate questions. □

## 8. Success probabilities, actual heights and cost

Rounding \(\chi\) uses one accepted Gaussian rounding. The low and high intervals partition \(P_j\), so together they use \(|P_j|\) more accepted roundings. At the admitted width the preceding sampler is within the stated total-variation error, giving conditional success probability at least one half on every call. The expected number of Gaussian calls is therefore at most \(2(1+|P_j|)\). Exact membership and form-inequality tests certify every returned functional and correction. The sampler supplies the termination and expected-cost bounds.

Each of the \(i_0\) calls to Lemma 3 uses fresh classical signs, polynomial-precision approximations, and exact tests. The conditional expected number of trials per call is at most two, including when the calls are chosen adaptively as in (28).

The height argument uses (29) for the whole loop. Lemma 3 places every \(f_{il}(e_a)\) on the grid \(2^{-\ell}O\), where \(\ell\) depends on \(T,b,\epsilon\). It bounds the absolute values at every embedding independently of \(B_i\). Hence the bit length of each \(A_i\) is polynomial in the fixed input data. Equation (29) expresses each \(W_i\) using \(\operatorname{pr}_*K_1\) and the bounded \(A_{i'}\), with integer coefficients of at most \(i_0\) bits. The map \(\operatorname{pr}_*\) is fixed throughout. This bounds the bit lengths of all \(W_i,B_i,K_*,W_*,F_*\) simultaneously by a polynomial in the data at the start of the loop.

The preceding rounding chapter bounds the height of \(\chi\) and gives simultaneous height bounds for each of the two intervals of labels. Combining these with the bound for the loop gives one absolute polynomial exponent for the total output height in the complete input and numerical representation-size parameters. Rejected Gaussian outputs obey the finite sampler's output-size bound. Failed sign trials use the same bounded grid and discard it. The cost of diagonalizing \(B_i\) is polynomial in its bounded input height.

Let \(\beta\) be the original encoding length, including the supplied majorants and scalar bounds. Take \(L_{\mathrm{size}}=(1+2D)^{C_0\delta^2}\) large enough to bound the constructed compact representation spaces, maps and component dimensions, and put

\[
D_G=\max\bigl(NR,\max_\alpha N\operatorname{rank}_O\Sigma_\alpha\bigr).
\]

The tensor chapters construct the spaces and maps in time and output size \((L_{\mathrm{size}}\beta)^C\), with absolute exponents. Exact diagonalization, field arithmetic, simultaneous embedding approximation, membership, and positive semidefiniteness tests take polynomial time in their input sizes. With the proved ordinary quantum sampler, the expected cost is at most

\[
(i_0 n_s+1+|P_j|)(L_{\mathrm{size}}\beta)^C+(1+|P_j|)\,2^{O(\log^2(2D_G))}(L_{\mathrm{size}}\beta)^C.\tag{38}
\]

Enlarging \(C\) absorbs the polynomially many matrix operations per sign trial. The exponent of \(\beta\) is absolute, independent of \(\delta,D\) and the number of components. The count includes the numerical parameters \(n_s,i_0\), which determine the number of trials and summands. For fixed native rank \(\delta\) and \(D\) at most quasipolynomial in \(N\), the cost is quasipolynomial in \(N\) with fixed polynomial dependence on \(\beta\). Formula (38) gives the dependence for growing \(\delta\).

A deterministic time cutoff at a fixed multiple of the proved expectation gives recognized failure with the corresponding Markov bound. Every completed output retains its exact certificate.

## 9. Relation to the subsequent improvement step

The construction produces \(q,\chi,G\), proves positivity and the flag bound, and identifies every positive-degree rank-one submodule as a flag line. These conclusions give primary Proposition 22.6 through Lemmas 22.17–22.18 and Proposition 22.19.

No call to a rank-two oracle occurs. Primary Lemma 22.9, which bounds the probability that a sampled rank-two lattice has a large-degree line, is not a premise of any proof here. Nor have we used the later trial that either pulls back a rank-two integral form or intersects the kernels of equations supplied by rank-two lines. Those operations are needed to turn this construction into an improvement algorithm; this chapter does not claim their outcomes or their progress probability.

The later sampling step sets \(\Phi'=2^7 N G\). The local trace bound (14) gives \(\sum_v\operatorname{Tr}((\Phi'_v)^{-1}K_v)\le2^{-7}\), and the distinguished squared scalar width is \(2^8N\). Thus the factors in that step are \(128N\) and \(256N\). The separate rounding sampler used for (7) has scale \(2^6NG=64NG\) and uses the normalized-trace factor \(N\).

The identity \(q=0\) on flag powers alone cannot identify an original shortest word. Applying the flag-line conclusion requires the later algorithm to acquire a positive-degree line. The component majorants and their bound (9) are inputs here. The improvement iteration and the recovery of an original word come later.

## 10. Sources and author audit

The primary source is Sections 22.2–22.3 and 22.6 of [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The full operative passage is the local extracted text at lines 8209–8454; the parameter and input definitions are at 7813–7910. This chapter also uses the already proved primary Proposition 21.13 interfaces and the whole-family height argument of Appendix D, Lemma D.3 and its loop application.

The immediate manuscript predecessors are [Quantitative flag-tensor norms and finite orbit bounds](QUANTITATIVE_FLAG_TENSOR_NORMS.md) and [Gaussian rounding and the construction of integral forms](GAUSSIAN_ROUNDING_AND_INTEGRAL_FORMS.md). The published [canonical-filtration foundations and sampling chapter](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md) states the ordinary quantum sampling interface used by the latter.
