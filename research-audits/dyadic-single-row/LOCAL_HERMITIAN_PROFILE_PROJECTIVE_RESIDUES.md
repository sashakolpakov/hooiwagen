# Many projective branches share an exact local Hermitian profile

Alexander Kolpakov

This note tests a specific proposed filter for the projective-line search: retain a ramified projective branch whenever the original graph represents a supplied exact shortest scalar Hermitian profile locally in that branch. Even granting that profile, separate local representability leaves a set of size \(n^n\exp(-O(n))\) on the native high-minimum family. The dyadic witnesses lie in one orbit of marked integral local isometries. This is a local-to-global selection obstruction, not a lower bound against an algorithm using the full global Gram matrix.

## Statement and conventions

Let \(n\) tend to infinity through powers of two, let
\[
 R=\mathbb Z[\zeta],\quad \zeta^n=-1,\quad K=\mathbb Q(\zeta),
 \quad F=K^+,\quad \pi=1-\zeta,\quad Q=n^2.
\]
Choose \(H\) uniformly in \(R/QR\) subject to \(H\equiv1+2\zeta\pmod{4R}\), and choose an integral lift of \(H\). In the coefficient Euclidean metric put
\[
 L=\{(x,y)\in R^2:y-Hx\in QR\},\qquad
 q(x,y)=\operatorname{av}(x\bar x+y\bar y),\qquad
 \mu=\min_{0\ne w\in L}q(w),
\]
where \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). The written free graph coordinates are \((x,z)\mapsto(x,Hx+Qz)\). The mark is simultaneous multiplication by \(\zeta\).

Write \(\widehat R\) for the ring of integers in the **completed** dyadic field \(K_\pi\), and \(\widehat{\mathcal O}_F\) for its conjugation-fixed ring. Normalize \(v_\pi(\pi)=1\), so \(v_\pi(2)=n\). Conjugation extends to these completions. No literal global square root is assumed when a square root is constructed below.

With probability \(1-O(n^{-3/2})\), the following assertions hold simultaneously for every shortest word \(w=(x,Hx+Qz)\). Put
\[
 h=x\bar x+(Hx+Qz)\overline{(Hx+Qz)}\in F,
 \qquad
 \ell=1+\left\lceil n\log_2(\mu/Q)\right\rceil.
\]
Here \(h\) is the entire **scalar Hermitian value**, not just its trace or a modular truncation, and not the two-track rank-one covariance matrix.

1. There is a family \(\mathcal C_h\) of at least
   \[
       2^{\ell-20n}=n^n\exp(-O(n))
       \tag{1}
   \]
   distinct free projective lines in \((R/\pi^\ell R)^2\). Each has a dyadic integral representative of profile exactly \(h\), with the same local graph-coordinate content as \(w\) and that prescribed primitive direction. All these representatives are obtained from \(w\) by marked unitary automorphisms of \(\widehat L=L\otimes_R\widehat R\).
2. For every \(C\in\mathcal C_h\), the preimage \(L_C\subseteq L\) of \(C\) represents \(h\) at every finite place and every archimedean place. The solutions at different places need not come from one global integral word.
3. There are at most \(3^{2n}\) primitive projective directions arising from global words of profile exactly \(h\). Allowing a word to belong to a projective branch through its nontrivial local content, at most \(3^{2n}2^{10n}\) branches \(L_C\) globally represent \(h\).

The global branch count in item 3 is deliberately different from the count of primitive directions. A nonprimitive word can belong to several branches. It is also different from recovering a winning line by saturating a filtration output from a branch that contains no shortest word.

At cap \(B=\mu\), the line search uses precisely this depth \(\ell\) on the native semistable high-minimum event. An unknown-grade budget search can use a larger cap and depth. The conclusions also hold at any larger prescribed depth, with the displayed powers of \(2^\ell\). [Projective-line search and shallow-slope obstruction](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md)

## One input event controls every minimum

The existing native first-moment argument gives
\[
 \Pr\!\left[\mu\le\frac{nQ}{\pi_{\rm circ}e}\right]
       =O(n^{-3/2}).
       \tag{2}
\]
There is also a deterministic upper bound \(\mu\le2nQ\): the \((n+1)^{2n}\) integer points in \([0,n]^{2n}\) outnumber the \(Q^n=n^{2n}\) cosets of \(L\) in \(\mathbb Z^{2n}\). A difference of two equal-coset points is a nonzero graph word of grade at most \(2nQ\). Thus (2) implies \(\ell=n\log_2n+O(n)\). [Native minimum estimate](NATIVE_GRAPH_HALF_PROJECTIONS.md#the-minimum-of-the-native-graph)

We need a second event, at the larger cap \(2nQ\):
\[
 \Pr[\exists\,0\ne(x,y)\in L:\ q(x,y)\le2nQ,
                      \ x\in1024R]
       \le\exp(-\Omega(n)).
       \tag{3}
\]
If \(x\in QR\), then \(y\in QR\), and a nonzero word costs at least \(Q^2>2nQ\) for sufficiently large \(n\). Otherwise let \(d\) be the largest rational power of two dividing \(x\), and put
\[
 u_0=x/d\notin2R,\quad v_0=y/d,\quad b=Q/d.
\]
Because \(d\mid Q\), the graph condition gives \(v_0\in R\) and \(v_0=Hu_0\pmod{bR}\). At this level
\[
 \|u_0\|^2+\|v_0\|^2\le U_b=2nb^2/Q,
 \qquad \sqrt{n/2}\le b\le Q/1024.
\]
The lower bound on \(b\) follows from \(U_b\ge1\). In particular \(b>8\) eventually. For a fixed pair, write \(j=v_\pi(u_0)<n\). Its graph probability is either zero or \((4/b)^n2^j\le(8/b)^n\), as in the native valuation calculation. A Gaussian majorant bounds the number of integer pairs in the ball by
\[
 e^n\left(1+\sqrt{\pi_{\rm circ}U_b/n}\right)^{2n}.
\]
Consequently the expected number at this level is at most
\[
 \left[\frac{16e}{b}+32\pi_{\rm circ}e\frac bQ\right]^n
 \le\left[\frac{\pi_{\rm circ}e}{32}+o(1)\right]^n.
 \tag{4}
\]
The final base is less than \(0.27\) for sufficiently large \(n\). There are \(O(\log n)\) levels. Markov's inequality and their union bound prove (3), without conditioning on a chosen word or its profile.

Work henceforth outside both exceptional events bounded in (2) and (3). Every nonzero capped word has \(x\ne0\) and \(v_\pi(x)<10n\), since \((1024)=(\pi^{10n})\). In written local graph coordinates set
\[
 e_0=\min(v_\pi(x),v_\pi(z)),\qquad
 u=\pi^{-e_0}x,\qquad v=\pi^{-e_0}z,\qquad k=v_\pi(u).
\]
Then \((u,v)\in\widehat R^2\) is primitive and
\[
                  e_0+k<10n. \tag{5}
\]
This normalization is used only to label the direction. All norm-preserving maps below are applied to the original physical word \(w\), so its profile is never divided by a local scalar.

## Exact local isometries moving the primitive direction

The physical slope of \(w\) is
\[
             t=\frac{Hx+Qz}{x}=H+Qv/u.
\]
By (5), \(v_\pi(Qv/u)\ge2n\log_2n-10n\ge n\) for sufficiently large \(n\). Thus \(t-H\in2\widehat R\) and \(t\in1+2\widehat R\). Define \(N(t)=1+t\bar t\). Writing \(t=1+2b_0\) gives
\[
 N(t)=2(1+b_0+\bar b_0+2b_0\bar b_0).
\]
Conjugation acts trivially on the residue field \(\mathbb F_2\), so the factor in parentheses is a unit. It is fixed by conjugation. Therefore
\[
 N(t)/2\in\widehat{\mathcal O}_F^\times,
 \qquad v_\pi(N(t))=n. \tag{6}
\]

For arbitrary \(a\in\widehat R\), put \(t_a=t+Qa\). The same statements hold for \(t_a\), and
\[
 N(t_a)-N(t)=Q(a\bar t+\bar a t)+Q^2a\bar a
                         \in Q\widehat{\mathcal O}_F.
\]
It follows that
\[
       N(t)/N(t_a)\in1+(Q/2)\widehat{\mathcal O}_F
                           \subseteq1+8\widehat{\mathcal O}_F.
\]
Hensel's lemma supplies a unit \(c_a\in\widehat{\mathcal O}_F\) with
\[
                         c_a^2=N(t)/N(t_a). \tag{7}
\]
For example, apply the strong Hensel criterion to \(Z^2-N(t)/N(t_a)\) at \(Z=1\): the error has valuation strictly greater than twice the valuation of the derivative \(2\). This is a statement in the complete real dyadic field; it does not assert that \(c_a\) belongs to \(F\).

Set
\[
 M(t)=\begin{pmatrix}1&-\bar t\\t&1\end{pmatrix},
 \qquad W_a=c_aM(t_a)M(t)^{-1}.
\]
Since \(M(t)^*M(t)=N(t)I\), equations (6) and (7) give
\[
 W_a^*W_a=I,\qquad \det W_a=1,
 \qquad
 W_a-c_aI=
 \frac{c_aQ}{N(t)}
 \begin{pmatrix}\bar a t&-\bar a\\a&a\bar t\end{pmatrix}
                 \in(Q/2)M_2(\widehat R).
 \tag{8}
\]
In particular \(W_a\in\mathrm{GL}_2(\widehat R)\). It is linear over the completed field, and hence commutes with the scalar mark.

The graph lattice \(\widehat L\) is generated by \((1,H)\) and \((0,Q)\). The second generator is sent into \(Q\widehat R^2\subseteq\widehat L\). Also \(W_a(1,t)=c_a(1,t_a)\), so
\[
 W_a(1,H)-c_a(1,H)
      =c_aQa\,e_2+(H-t)(W_a-c_aI)e_2\in Q\widehat R^2.
 \tag{9}
\]
Here \(H-t\in2\widehat R\) cancels the factor \(1/2\) in (8). Thus \(W_a\widehat L\subseteq\widehat L\); determinant one makes the inclusion an equality. These are integral **local graph automorphisms**, not just ambient transformations taking one chosen vector into the graph.

Apply \(W_a\) to the original word:
\[
 W_aw=c_ax(1,t_a).
\]
Its native graph coordinates are
\[
                    c_a(x,z+ax)=c_a\pi^{e_0}(u,v+au). \tag{10}
\]
The pair \((u,v+au)\) is primitive, because the shear \((u,v)\mapsto(u,v+au)\) is unimodular over \(\widehat R\). The unit \(c_a\) preserves content. Equations (8) and (10) prove exact preservation of \(h\), preservation of the graph-coordinate content \(e_0\), and the claimed primitive direction.

## Counting residues and distinguishing the global questions

Two primitive columns over a local principal ring generate the same free projective line modulo \(\pi^\ell\) exactly when their determinant vanishes there. For the columns in (10), that determinant is
\[
              \det\big((u,v+au),(u,v+bu)\big)=(b-a)u^2.
\]
If \(\ell>2k\), equality of directions is therefore equivalent to
\(a=b\pmod{\pi^{\ell-2k}}\). Letting \(a\) range over representatives in \(\widehat R/\pi^{\ell-2k}\widehat R\) gives exactly
\[
                         |\mathcal C_h|=2^{\ell-2k}. \tag{11}
\]
The finite residue ring is the ordinary global quotient \(R/\pi^{\ell-2k}R\). Equations (5) and (11) imply (1). The construction gives compatible witnesses at every finite local precision; its use of an actual minimum proves existence of this large orbit and is not an input-only procedure for acquiring that minimum.

For a chosen \(C\), the dyadic word (10) lies in the completion of the global preimage \(L_C\) and has profile exactly \(h\). At every odd prime the quotient \(L/L_C\) vanishes after localization, because its index is a power of two. Thus the original word \(w\) supplies a solution there. It supplies the archimedean solutions as well. These separate witnesses establish all-place representability. They do not establish one integral global solution with the chosen dyadic direction.

Every global word of profile exactly \(h\) has grade exactly \(\mu\). Distinct shortest words have distinct residues modulo \(3L\): otherwise their nonzero difference has length at least \(3\sqrt\mu\), whereas its length is at most \(2\sqrt\mu\). Thus there are at most \(3^{2n}\) such words, and no more primitive directions of their saturated field lines.

For branch containment there is an extra content factor. If a shortest word has graph-coordinate content \(e<\ell\), a free projective line \(C\) contains its residue modulo \(\pi^\ell\) exactly when it agrees with the word's primitive direction through depth \(\ell-e\). In rank two this prefix has exactly \(2^e\) lifts to depth \(\ell\). On our input event \(e<10n\), while \(\ell>20n\) eventually. A union bound over the shortest words therefore gives
\[
 \#\{C:L_C\text{ represents }h\text{ globally}}
                         \le3^{2n}2^{10n}. \tag{12}
\]
The use of exact \(h\) in (12) matters: a finite truncation alone need not force grade \(\mu\).

## Operational scope and unsuccessful work

The rule under test is fixed: reject a projective branch only when the original scalar Hermitian equation with target \(h\) has no integral local solution at some place. Even with local content prescribed correctly, this rule retains every branch in (11). Listing its retained branches requires \(n^n\exp(-O(n))\) outputs on the stated input event. A uniform draw from the exhibited family contains a global word of profile \(h\) with probability at most \(n^{-n}\exp(O(n))\), by (12). The same bound holds for a uniform draw from the full set retained by this local-feasibility rule, since that set is at least as large.

This containment estimate does **not** bound accidental recovery by saturation after a canonical-filtration call. A branch can contain only a proper sublattice of a winning line and still return that line. The separate common-prefix argument for uniform projective trials gives \(2^{-\frac12 n\log_2n+O(n)}\) success for that readout. Uniform restriction to (11) loses at most an \(\exp(O(n))\) density factor, since the entire projective space has \(3\cdot2^{\ell-1}\) points and (11) has \(2^{\ell-2k}\). No corresponding claim is made for an arbitrary input-dependent biased sampler. [Uniform trials including saturation](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md#what-the-first-levels-reveal-on-graphs-with-high-minimum)

The transformations preserve the scalar Hermitian form over the dyadic completion and commute with the mark. They need not be global integral isometries, preserve a two-track covariance matrix, or preserve an arbitrarily weighted input-coordinate statistic. The theorem leaves open a selector that uses the joint global archimedean and finite information to choose one residue without materializing the locally feasible set. It also leaves open changing the search representation.

This is a theoretical audit on a probabilistically constructed native free family. It supplies no per-input certificate for a random draw, no new nonprincipal experiment, and no worst-case complexity conclusion for unrestricted SVP. The local action, probability estimate, and distinction between primitive directions and branch containment were checked independently across the collaborating research agents. No numerical experiments were used, and no published manuscript or release file was changed.
