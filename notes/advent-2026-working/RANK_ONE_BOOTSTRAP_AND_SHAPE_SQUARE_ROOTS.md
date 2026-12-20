# Powering, rounded square roots, and initial integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 24 — 10 December \(2026.*^{*}\) This chapter composes the preceding integral rounding algorithm with the acquired tensor maps. It gives an unconditional construction of a small integral form on every rank-one real cyclotomic lattice, and the general square-root operation on actual flag lattices. [Chapter 27](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) uses these operations in the improvement iteration.

Throughout, \(E\) is the totally real dyadic field of degree \(N, O\) its ring of integers, and metrics use the normalized trace \(\operatorname{tr}=\operatorname{Tr}_{E/Q}/N\). All lattices and fractional ideals are written. A shape \(\nu\) has at most \(\delta\) rows, \(l\) columns and flag lattice \(L_{\nu}(U)\), with natural tensor metric \(T_{\nu}\). The actual lattices, their compact bases, and the normalized maps \(R_{\alpha}\) and integral comparison maps were constructed in the preceding algebraic chapter.

## 1. A rank-one integral form at its determinant scale

For a rank-one \(O\)-lattice \((L,h)\), recall that

\begin{align*}
 & \operatorname{deg} L=-(1/N)\ln  \operatorname{Norm}(a)-(1/(2N))\sum _{v} \ln  h_{v}(e,e)
\end{align*}

when \(L=a e\). Its ordinary Euclidean covolume is \(2^{(N-1)/2} \exp (-N \operatorname{deg} L)\). The \(O\)-dual with its dual metric has degree \(-\operatorname{deg} L\) and therefore covolume \(2^{(N-1)/2} \exp (N \operatorname{deg} L)\). The discriminant factor appears with the same sign in both ordinary covolumes; the \(O\)-dual is not the ordinary \(Z\)-dual.

Put \(\Theta _{0}(N)=17N \sqrt{\ln (2N^{2})}\), and \(c_{\phi}=2\ln  \Theta _{0}(N)+12\).

**Theorem \(1.*^{*}\) Given any positive rank-one lattice \((L,h)\) whose metric is defined over \(E\), an algorithm constructs a positive \(O\)-valued symmetric form \(\phi\) and a positive rational \(s\) satisfying

\begin{align*}
 & \phi \le s h,          \ln  s\le 2\operatorname{deg} L+c_{\phi}. \tag{1}
\end{align*}

It uses at most \(2\log _{2} N\) Gaussian sampling calls in expectation, plus expected polynomial classical work in \(N\) and the original written input. Including the previously proved sampling circuit gives expected cost \(2^{O(\log ^{2}(2N))}\operatorname{poly}(\beta )\), with an absolute exponent on the original height. In native rank one, \((\phi ,s h,s)\) is majorized on every set of \(h\)-unit vectors.

**Proof.** Write \(N=2^{J}\). Form

\begin{align*}
 & L^{i}=L \otimes ^{2^{J-i}},    h_{i}=h \otimes ^{2^{J-i}}, \\
 & 0\le i\le J. \tag{2}
\end{align*}

These are unary lattices, of ordinary rank \(N\), and \(\operatorname{deg} L^{i}=2^{J-i}\operatorname{deg} L\). In particular \(L^{J}=L\), while \(L^{i+1} \otimes  L^{i+1}=L^{i}\) as actual modules with metric. The largest tensor exponent is the numerical field degree \(N\), not an uncharged binary parameter.

First apply the ordinary LLL basis algorithm to the written \(O\)-dual of \(L^{0}\), viewed as an ordinary rank-\(N\) Euclidean lattice. The standard first-vector LLL bound, obtained by multiplying the successive Gram–Schmidt inequalities, gives a nonzero \(\psi\) with

\begin{align*}
 & \Vert \psi \Vert ^{2}\le 2^{N+1} \exp (2\operatorname{deg} L^{0}). \tag{3}
\end{align*}

The loose constant in (3) includes the factor \(2^{(N-1)/2}\) in the covolume above. This use of LLL is its usual deterministic polynomial-bit reduction algorithm, not an exact shortest-vector call.

The map \(\psi :L^{0}\to O\) is \(E\)-linear and nonzero, so its value is nonzero at every embedding on a field basis vector. Thus \(\phi _{0}=\psi\) squared is integral and positive at every place. Since the largest local squared norm is at most \(N\) times its mean, one can compute a rational upper bound \(s_{0}\) with

\begin{align*}
 & \phi _{0}\le s_{0} h_{0}, \\
 & s_{0}\le N 2^{N+3} \exp (2\operatorname{deg} L^{0}). \tag{4}
\end{align*}

For example, compute certified intervals for the local ratios \(\phi _{0},v/h_{0},v\) and choose a dyadic upper bound within factor four of their maximum. These are positive algebraic numbers with polynomial bit height; no exact transcendental exponentiation in (4) is needed by the algorithm.

Suppose \(\phi _{i}\le s_{i} h_{i}\) has been acquired. The space of forms on \(L^{i+1}\) has a single component \(\Sigma _{\alpha}=L^{i}\). Multiplication identifies its dual with forms on \(L^{i+1}\); take \(\iota\) to be this map and \(\vartheta =2\iota\). There is only one norming vector per real place, \(\epsilon _{\alpha}=1\), and \((\phi _{i},s_{i} h_{i},s_{i})\) is majorized because the relative trace is one-dimensional.

Apply the integral square-root step with a dyadic rational upper approximant \(\rho _{i}\) between \(\Theta _{0}(N)\sqrt{s_{i}}\) and \(4\Theta _{0}(N)\sqrt{s_{i}}\), and \(X_{i}=16\rho _{i}\). A power of two in this interval can be found by interval arithmetic, so the chosen rational encoding has polynomial bit length in the logarithmic magnitude, rather than an arbitrary denominator. The use of \(\Theta _{0}(N)\) is valid because it is at least \(\Theta _{0}(N,1)\). It returns \(\phi _{i+1}\) with

\begin{align*}
 & \phi _{i+1}\le s_{i+1} h_{i+1}, \\
 & s_{i+1}=20\rho _{i}\le 80\Theta _{0}(N)\sqrt{s_{i}}. \tag{5}
\end{align*}

There is one accepted rounding at each of the \(J\) stages. Its expected number of proposals is at most two, conditionally on all previous stages.

Iterating the logarithmic inequality in (5) gives

\begin{align*}
 & \ln  s_{J}\le 2^{-J}\ln  s_{0}+2\ln (80\Theta _{0}(N)). \tag{6}
\end{align*}

Since \(2^{J}=N\) and \(\operatorname{deg} L^{0}=N \operatorname{deg} L, (4)\) implies

\begin{align*}
 & 2^{-J}\ln  s_{0}\le 2\operatorname{deg} L+\ln (N2^{N+3})/N \\
 & \le 2\operatorname{deg} L+2.8.
\end{align*}

The elementary bound \(2\ln  80<8.8\) makes the total additive constant in (6) less than \(12+2\ln  \Theta _{0}(N)\), proving (1). This includes \(N=1\): then \(J=0\) and (4) already suffices.

For completeness, all data in (2) have polynomial bit length in \(N\) and \(\beta\). Ideal powering uses exact multiplication and HNF; the numerical exponents are at most \(N\). Integrality gives the lower bound \(\ln  s_{i}\ge 2\operatorname{deg} L^{i}\): if \(L^{i}=a e\), then \(a^{2} \phi _{i}(e,e)\) is a nonzero integral ideal and has norm at least one, and multiplying \(\phi _{i}\le s_{i} h_{i}\) over all places proves the claim. Together with (4)–(6), this bounds \(|\ln  s_{i}|\) by a polynomial in \(N\) and \(\beta\). Every accepted integral \(\phi _{i}\) has bounded local norm relative to the original written \(h_{i}\). Integrality puts its coefficient in a fixed fractional ideal, so the common-denominator and archimedean-coordinate argument from the rounding chapter bounds its bit length polynomially in the same original parameters. This direct bound, applied to each \(\phi _{i}\), prevents any iteration of polynomial height exponents. Each sampling instance has ordinary rank \(N\) and polynomial original height. The sampling theorem and \(J\) stages give the stated cost. □

The construction takes no algebraic square root of \(\psi\) or \(\phi _{i}\). It rounds an approximate half-sized form in the tensor-square component. This is why an arbitrary ideal class causes no root-extraction or principalization condition in Theorem 1.

## 2. The component data for a general shape

Let \(U\) have native rank \(\delta\), and let \(\nu\) have \(l\ge 1\) columns. The acquired weak Weyl filtration of \(L_{\nu} \otimes  L_{\nu}\) has labels \(\alpha  \in  A(\nu ,\nu )\) and shapes \(\lambda (\alpha )\). Its properties proved in the algebraic chapter are

\begin{align*}
 & \lambda (\alpha )\le 2\nu ,    \lambda (\alpha )_{1}\le 2l; \\
 & R_{\alpha} R_{\alpha}^{*}=\Pi _{\alpha} \operatorname{Id}, \\
 & \Pi _{\alpha}\le \Pi (\alpha ); \tag{7}
\end{align*}

the integral comparison maps, with their actual finite-index images, define a filtered space of forms as in the rounding chapter. Multiplicities are included in the label set.

Write \(d_{\nu}=\dim _{E} V_{\nu}\) and \(d_{\alpha}=\dim _{E} V_{\lambda}(\alpha )\). For a unit highest vector \(p_{\lambda}\), put \(\sigma _{\alpha}=R_{\alpha}^{*}p_{\lambda}\), viewed as a matrix on \(V_{\nu} \otimes  V_{\nu}\). Its squared Frobenius norm is \(\Pi _{\alpha}\). Rank is at most \(d_{\nu}\), so its nuclear norm, the sum of its singular values, satisfies

\begin{align*}
 & \Vert \sigma _{\alpha}\Vert _{1}\le \sqrt{d_{\nu} \Pi (\alpha )}. \tag{8}
\end{align*}

The common finite-orbit lemma of the quantitative tensor chapter turns (8) into the norming bound needed for the filtered space, with

\begin{align*}
 & \epsilon _{\alpha}=d_{\alpha} d_{\nu}^{-1/2} \Pi (\alpha )^{1/2}. \tag{9}
\end{align*}

There are norming sets of size at most 4 times the largest squared representation dimension. The dimension formula therefore permits the common choice

\begin{align*}
 & m_{Z}=4(1+2l)^{\delta ^{2}}. \tag{10}
\end{align*}

These finite sets prove the bound; they are not part of the algorithm's output or enumeration. The integral maps and compact matrices are computed by the earlier basis and filtration constructions. In particular (9) does not assert that an orthogonal rational projection preserves an integral lattice.

## 3. A uniform bound for the Pieri products

We record the estimate that prevents the constants in (9) from growing exponentially in the number of ambient tensor coordinates:

\begin{align*}
 & \ln  \Pi (\alpha )\le \delta ^{2} \ln (1+l). \tag{11}
\end{align*}

If \(l>\delta\), the first Pieri product bound gives \(\Pi (\alpha )\le D(\nu )\), where \(D(\nu )=\dim  V_{\nu}\) times \(\prod _{j=1}^{\delta -1} j\)!, equivalently \(\prod _{a<b}(\nu _{a}-\nu _{b}+b-a)\). The dimension estimate from the algebraic chapter yields \(D(\nu )\le (2l)^{\delta ^{2}/2}\le (1+l)^{\delta ^{2}}\).

If \(l\le \delta\), the logarithmic Pieri bound and \(\min (c_{i},\delta -c_{i})\le \delta /2\) give

\begin{align*}
 & \ln  \Pi (\alpha )\le (1/2)(1+\ln  \delta )\delta  l.
\end{align*}

The function \(l/\ln (1+l)\) increases for \(l>0\), while \(1+\ln  \delta \le 2\ln (1+\delta )\). Combining them proves (11) also in this case. Columns of full height contribute zero to the displayed minimum and cause no exception. When \(\delta =1\) all the products in question are empty, so (11) holds directly.

Every tensor constituent has positive dimension. Thus

\begin{align*}
 & |A(\nu ,\nu )|\le d_{\nu}^{2}\le (1+l)^{\delta ^{2}}, \\
 & d_{\nu}\le (1+l)^{\delta ^{2}/2}. \tag{12}
\end{align*}

This deliberately loose first bound follows just by summing the constituent dimensions of \(V_{\nu} \otimes  V_{\nu}\); it needs no sharper multiplicity estimate. Equations (9), (11), and the dimension bound for at most \(2l\) columns also give

\begin{align*}
 & \epsilon _{\alpha}\le (1+l)^{2\delta ^{2}}. \tag{13}
\end{align*}

All exponents here concern numerical \(l\). They are not polynomial-in-\(\log (l)\) bounds.

## 4. A square-root operation on an actual flag lattice

**Theorem \(2.*^{*}\) Suppose one majorized form on each \(L_{\lambda}(\alpha )(U)\) is supplied, each with bound \(s_{\alpha}\le \exp (\Omega )\). Then an algorithm constructs a majorized form \((F,sT_{\nu},s)\) on \(L_{\nu}(U)\) such that

\begin{align*}
 & (3/5)sT_{\nu}\le d_{\nu} F\le sT_{\nu}, \\
 & \ln  s\le (1/2)\Omega +\ln  \Theta _{0}(N)+C_{z} \delta ^{2} \ln (1+l) \tag{14}
\end{align*}

for an absolute constant \(C_{z}\). All component shapes are acquired, satisfy (7), and have at most \(2l\) columns. The classical work and written sampling data have polynomial complexity in the actual compact dimensions and the input height. Only the rounding sampler is quantum.

**Proof.** Choose dyadic rational upper approximants \(\rho _{\alpha}\) within a fixed factor, say four, of

\begin{align*}
 & \Theta _{0}(N,m_{Z}) \epsilon _{\alpha} \sqrt{s_{\alpha}},
\end{align*}

and a dyadic rational \(X\) within a fixed factor of \(16\sum _{\alpha} \rho _{\alpha}\). Powers of two obtained by certified interval arithmetic give such choices with bit length controlled by their logarithmic magnitudes and the written input. The rounding theorem constructs an integral \(F\) satisfying \((3/4)XT_{\nu}\le F\le (5/4)XT_{\nu}\). Set \(s=(5/4)X d_{\nu}\). This is majorized and gives the first line of (14).

A fixed-factor upper bound gives

\begin{align*}
 & s\le C |A(\nu ,\nu )| d_{\nu} \Theta _{0}(N,m_{Z}) \\
 & \max _{\alpha} \epsilon _{\alpha} \exp (\Omega /2). \tag{15}
\end{align*}

The logarithms of the first three algebraic factors in (15) are \(O(\delta ^{2} \ln (1+l))\) by (12)–(13). Finally,

\begin{align*}
 & \Theta _{0}(N,m_{Z})^{2}/\Theta _{0}(N)^{2} \\
 & =\ln (2\operatorname{Nm}_{Z})/\ln (2N^{2})\le 1+2\ln  m_{Z}.
\end{align*}

Equation (10) shows that the logarithm of this ratio is also absorbed by \(C_{z} \delta ^{2} \ln (1+l)\). This proves (14).

For the cost, the maps and the actual component modules are the compact constructions of the algebraic chapter, with dimensions \((1+2l)^{O(\delta ^{2})}\). Rounding uses one accepted sample per component and at most twice that many proposals in expectation. Its simultaneous height theorem applies to the entire component family, so the exponent on the original input bit length is absolute. A recognized-failure hard cutoff may be imposed as in that chapter. The theorem does not require expanding the full tensor powers into \(\delta ^{2|\nu |}\) coordinates. □

The stronger lower constant \(3/5\) in (14) is valid for the exact construction here; replacing it by \(3/10\) leaves room for later rational slack conventions. Neither constant affects the logarithmic bound.

## 5. How these two constructions enter the next stage

The rank-one theorem handles powers of the determinant line: applying it to \((\wedge ^{\delta} U) \otimes ^{k}\) gives a majorized form with logarithmic bound at most \(2k \operatorname{deg} U+c_{\phi}\). The general square-root theorem transports available majorants from shapes at most \(2\nu\) back to \(\nu\) while approximately halving their logarithmic size. Both operations have an actual algorithm and an original-height bound.

[Chapter 27](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) coordinates these operations with the rectangular tensor equations: each successful improvement lowers a majorant or returns a saturated section of proved degree. Chapters 28–30 choose the shapes and bound the number and cost of calls. [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) recovers the exact canonical polygon.

## Sources and scope

This unit develops Proposition 19.7 and Proposition 21.14 of the [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The earlier manuscript units prove the actual flag lattices, normalized Pieri maps, finite-orbit norming lemma and integral rounding theorem used here. The ordinary LLL algorithm and its standard first-vector bound are an explicitly named classical algorithmic foundation; they are used only for the coarse initial form on a unary module, not for an exact shortest vector. The primary source's sharper label-count estimate is unnecessary for (14); the elementary tensor-dimension bound (12) already gives the same asymptotic result.
