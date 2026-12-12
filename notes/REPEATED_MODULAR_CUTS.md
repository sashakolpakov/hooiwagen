# Repeating a modular comparison on the original prime ideal

Use the [split-prime notation and bounded coefficient alphabet](MODULAR_SYMMETRY_SEARCH.md). A nonzero word \(g\bmod p\) has one evaluation at each of the \(n\) roots of \(X^n+1\). Words on the same modular projective ray differ by multiplication by a nonzero element of \(\mathbb F_p\). The search includes every scalar on each ray. It checks the original integer energy \(q\) and congruence \(f(\omega)=0\).

## A curve through known feasible words

Choose a root \(b\ne\omega\), and a directed tree on the \(n-1\) roots other than \(\omega\), directed away from \(b\). First take two words \(g,h\in P\) that vanish modulo \(p\) at \(\omega\) and nowhere else. For a tree edge \(v\to w\) form the two field elements

\[
 A_{vw}(g)=\frac{g(w)-g(b)}{g(v)},\qquad
 A_{vw}(h)=\frac{h(w)-h(b)}{h(v)}.
\]

They depend only on the respective rays. Starting with \(S_\omega=0,\ S_b=1\), put

\[
 S_w=1+\big((1-T)A_{vw}(g)+T A_{vw}(h)\big)S_v
 \qquad(T\in\mathbb F_p).
\]

At \(T=0,1\) these evaluations reproduce the two normalized inputs. For every \(T\) they satisfy the original prime check. Inverting the split Fourier transform gives coefficient polynomials \(C_i(T)\) of degree at most the tree depth. Search all words with residues \(zC(T)\), \(z\in\mathbb F_p\), at the requested energy. Distinct input rays give \(p\) distinct projective directions: at the first differing edge in tree order, the common parent value is a nonzero constant, so the new child value determines \(T\). This counts directions; their bounded integer representatives are what the search must find.

There is also a one-parameter curve through any supplied \(m<p\) nonzero residue anchors in \(P\), allowing additional vanishing evaluations. For a path beginning at \(\omega\), normalize each anchor by its first nonzero evaluation. At its interpolation node, for every successive pair of normalized values \(V,V'\), use slope \((V'-1)/V\) and offset one if \(V\ne0\); otherwise use slope zero and offset \(V'\). Interpolate slopes and offsets separately at \(m\) distinct field nodes and propagate from zero. The resulting degree bound is \((n-1)(m-1)\), and all anchor rays are retained. The fixed-order iteration statement below uses the two-anchor normalization with nonzero parent evaluations.

## Exact one-curve search

Let \(H=[-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\cap\mathbb Z\) with distinct residues modulo \(p\). Guess the first nonzero coordinate \(i\) of the output and its label \(v\in H\setminus\{0\}\). A candidate then has coordinates \(vC_j(T)/C_i(T)\). Require \(C_i(T)\ne0\). For each next bounded label \(y\), impose \(vC_j(T)-yC_i(T)=0\).

An identically zero equation imposes no restriction. For the first nonzero equation, take its gcd with \(T^p-T\) using modular exponentiation and discard factors dividing \(C_i\). Each following equation refines the domain by a polynomial gcd. A nonconstant surviving gcd has a root in \(\mathbb F_p\), since its factors were taken from \(T^p-T\). If all equations were identities, it suffices that \(C_i\) is nonzero somewhere in the field, tested by the same gcd. Enforce the energy while extending the prefix. When a coordinate ratio varies, at most \(|H|\deg C\) parameter values survive that coordinate. Their descendant sets for distinct prefixes are disjoint. Before the first varying ratio, at most one prefix survives per level for a fixed pivot label. Thus the total work is polynomial in \(n,\sqrt B,\deg C,\log p\), including singular cases. There is no scan of the field.

For \(n=4,p=41,\omega=3\), take \(g=(-1,0,0,-3)\) and \(h=(2,-5,0,2)\). These come from the standard input rows \(b_j=X^j-\operatorname{center}(\omega^j)\) as \(g=X^3 b_1\) and \(h=\operatorname{center}(2X(b_2-b_3))\). Their energies are 10 and 33. With the natural path on the roots \(3,27,38,14\), the curve gives \((-1,-1,2,1)\) at \(T=28\), scale 39. Its energy is seven. Its third coordinate is nonzero, whereas that coordinate vanishes throughout the modular linear span of the anchors. Exhaustive checks give seven for the native minimum and ten for the minimum among all nonzero integer lifts of that entire span. Ordinary LLL on this small input also finds seven. [Curve solver and exact checks](../code/experiments/modular_anchor_curve.py)

## Repeating a cut

On a fixed tree the slopes determine each ray with nonzero evaluations away from \(\omega\), by propagation from \(S_b=1\). A regular output from two anchors has precisely their interpolated slopes. Reusing it with the same tree stays in the original affine span of slopes. One search of this span covers every such repetition. A change of tree changes these coordinates.

For a path of \(k\) updates, start from a supplied anchor. At each update choose a supplied companion, a normalizing root, and a directed tree of depth at most two. The previous projective output is the other anchor. Each step introduces one field scalar. Intermediate rays need nonzero values at the normalization and parent roots used to form their ratios. Their integer lifts can have arbitrarily large energy.

Store each current root value separately as a rational function \(P_j/Q_j\) of the previous parameters, with both degrees at most \(D\). The next edge \(v\to w\) uses the ratio
\[
 \frac{(P_wQ_b-P_bQ_w)Q_v}{Q_wQ_bP_v}.
\]
Its degrees are at most \(3D\). Mixing with the known companion adds at most one degree. On a path of two edges the new evaluation is \(1+u_2+u_2u_1\). Clearing only these two denominators gives \(D_{\rm new}\le2(3D+1)\). Starting from degree zero gives \(D\le6^k\). This calculation keeps the denominators for different roots separate throughout the iteration. At the final inverse Fourier transform a product of at most \(n\) denominators suffices, and one more parameter supplies the output scale.

For \(k\le\log_2 n\) and \(B=n^{O(1)}\), the final degree bound \(n6^k+1\) is polynomial in \(n\). Expanding these polynomials in \(k+1\) variables and running the coefficient-prefix search costs
\[
                   n^{O(k+1)}\operatorname{poly}(S).
\]
This covers all regular trajectories through the chosen trees and companions. At singular parameters the formulas need not describe a trajectory. An identically vanishing required denominator makes that regular path empty. The candidate list may also contain extra words from basis selection. Test original membership, energy and nonzeroness for every output. An empty verified list excludes the entire path family. If the family covers a global minimum, the least verified energy is exact. These checks alone do not certify that every extra word arose on a path.

An input-computable menu of \(n^{O(1)}\) choices per level adds \(n^{O(k)}\) paths. All depth-two trees together can exceed this menu size. With \(k=O(\log^\ast n)\) the total work for the specified menus is \(n^{O(\log^\ast n)}\operatorname{poly}(S)\), including all their intermediate scalar choices. A uniform solver would need a way to choose menus of this size that reach a minimum on every input.

A [search using local agreement](AGREEMENT_WINDOW_SEARCH.md) covers every leaf assignment when there are at most two parents per update and the chosen starting words have small integral features. It also proves that the HNF rows alone cannot supply short-path coverage on most native primes.

## An instance requiring a change of tree

There are explicit polynomial menus on every input prime. The rows \(X^j-\operatorname{center}(\omega^j)\), for odd \(1\le j<n\), vanish at \(\omega\) and nowhere else modulo \(p\): raising to \(j\) permutes the \(2n\)-th roots. They supply regular anchors at polynomial bit cost, irrespective of their integer energy. For one possible menu choose a root \(b\), a second root \(v\) joined to \(b\), and a threshold among the integer residues of the roots. Attach each remaining vertex other than \(\omega\) to \(b\) or \(v\) according to which side of the threshold it occupies. These \(O(n^3)\) trees all have depth at most two and can use the numerical prime data. The iteration theorem gives a total runtime for this particular menu. It does not establish how often it reaches a minimum.

On the same input \(n=4,p=41,\omega=3\), start with the two ordinary HNF rows \(g=X-3,\ h=X^3+14\), of energies 10 and 197. Label the roots \(3,27,38,14\) by \(0,1,2,3\). For these **same two anchors**, every one of the six directed paths on \(1,2,3\) has minimum ten, including all field parameters and all scalar multiples. The original lattice has minimum seven.

Use path \(1\to2\to3\) first. At its parameter 18 the normalized evaluations are \((0,1,14,19)\). Pair that intermediate ray with the original \(h\), this time on \(1\to3\to2\). At parameter 22 the resulting evaluations in the original order are \((0,1,24,18)\). Scale by two and invert the Fourier transform to obtain \((1,1,-2,-1)\), of energy seven.

The least energy on the particular intermediate ray at 18 is 219. Over **all** regular intermediates on this first path from which the second reaches any global minimum, the least intermediate energy is 65. Imposing the incumbent energy ten at both stages would lose every successful trajectory for these two trees. The composed construction imposes the budget only on the final word.

The [replay](../code/experiments/modular_anchor_curve.py) checks the single-tree minima using polynomial gcds. It also tests exact two-step membership of a specified final word using univariate gcds. For a proposed word \(y\) with \(y(b)\ne0\), write \(W_v(T)\) for the intermediate evaluations and \(\beta_e\) for the fixed companion slopes on the second tree. Every edge gives the same second scalar \(U\) in
\[
 (y(w)-y(b)-\beta_e y(v))W_v(T)
       =U\,y(v)\big(W_w(T)-W_b(T)-\beta_e W_v(T)\big).
\]
On regular intermediates, if all left sides vanish then \(U=0\) suffices. Otherwise choose one nonzero left side, require its right-hand coefficient to be nonzero, and cross-multiply the other equations against it. The gcd with \(T^p-T\), excluding the required nonzero factors, decides the existence of a common field root. Identically zero cross-products place no restriction. Small exhaustive checks independently verify the final lists, the ambient minimum and the intermediate energies. The replay tests these finite cases. The total cost bound for arbitrary depth-two compositions follows from the rational degree calculation above.
