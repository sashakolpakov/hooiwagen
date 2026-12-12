# Two shifted projective readings for translated native CVP

Let \(K=\mathbb Q(X)\), \(X=\zeta_{2n}\), with dyadic \(n\ge8\), and put \(F=\mathbb Q(X^2)\), \(R=\mathbb Z[X]\), \(\iota X=-X\), \(\sigma X=X^5\). Each \(\sigma\)-cycle of split roots has length \(D=n/2\). The physical problem is to find \(x\in P=(p,X-\omega)\) close to a written coefficient center \(c\in K\) in the squared coefficient norm \(q\). Fix a radius \(B\) with \(q(x-c)\le B\). The two observations concern **the same physical word** at two centers. This is a joint-coverage hypothesis on the supplier.

Use a \(p\)-integral observation center \(c'\) and \(w=1\) or \(X\). At each used root \(u\) the two input lists, each of width at most \(\ell\), seek the values at \(s=0,1\) of
\[
        h_s=M\left(\frac{(x-c'-sw)(u)}
                               {(\iota(x-c'-sw))(u)}\right).
\]
The unknown projective change \(M\in{\rm PGL}_2(\mathbb F_p)\) must be the same across the two shifts and all used sites of one cycle. It can change between cycles. Homogeneous readings are allowed. On a site where a shifted reduced column is \([0:0]\), any assigned symbol can be used for the degeneracy implication below. No nondegenerate interpolation uses such a site.

One can set \(c'=c\) when \(c\) is \(p\)-integral. For arbitrary rational coefficients and an input design that can request these views, remove their \(p\)-primary denominators explicitly. For \(c_i=a/(p^k d)\) with \(p\nmid d\), let \(u_i\equiv a d^{-1}\bmod p^k\) be centered and set \(c'_i=c_i-u_i/p^k\); take \(u_i=0\) for \(k=0\). This changes each observation coordinate by at most \(1/2\). Coverage is required at the resulting centers. In all cases set \(c_0\) to the coefficientwise nearest integer word to the **original** \(c\), and
\[
          z=x-c_0\in R,\qquad B'=2B+n/2.
\]
The triangle inequality gives \(q(z)\le(\sqrt B+\sqrt n/2)^2\le B'\). The original membership and CVP objective will be imposed on \(x=c_0+z\).

## An affine table with three shared unknowns

At one site put \(A=(x-c')(u)/w(u)\), \(C=(\iota(x-c'))(u)/(\iota w)(u)\). The ratio \(w(u)/(\iota w)(u)=\pm1\) is constant. Absorb it into the common calibration \(M'\), so that \(h_s=M'((A-s)/(C-s))\). When \(A\ne C\) this is a nonconstant Möbius function of \(s\); the two correct outputs are distinct. Let \(t=M'(1)\). Make \(t\) and the two observations finite by trying four common output transformations with distinct poles. Each nondegenerate matched site rules out at most three choices, counting \(t\); at least one choice retains a quarter of the sites simultaneously. Replace \(M',h_s,t\) by their post-transformed values in what follows. Finite \(h_s\) at \(s=0,1\) are distinct from \(t\).

The rational function \(v\mapsto 1/(M'(v)-t)\) has its unique pole at \(v=1\). Thus for some common \(\lambda\ne0,\mu\) the two values satisfy
\[
         F_s=\frac{1}{h_s-t}=\lambda\frac{C-s}{A-C}+\mu .
\]
Write \(H=h_0\), \(J=h_1\) and \(l=1/(F_0-F_1)\). Since \(l=(A-C)/\lambda\), we have \(A=lF_0+(\lambda-\mu)l\). Substitution gives the exact identity
\[
 A=\frac{J+c_1+c_2(H+J)+c_3 HJ}{J-H},
 \qquad (c_1,c_2,c_3)=(\theta t^2-t,-\theta t,\theta),
 \quad \theta=\lambda-\mu.
\]
Hence a chosen pair of distinct finite entries gives a **known affine reading** for \(z(u)\) with three free field parameters. Its known term is \((c'-c_0)(u)+w(u)J/(J-H)\), and its three coefficients are \(w(u)(1,H+J,HJ)/(J-H)\). The same parameters work at every genuine matching site of the cycle. Allowing all of \(\mathbb F_p^3\) keeps the genuine reading. Each local table comes from at most \(\ell^2\) symbol pairs. No calibration or special output value has to be found.

## Recovering the original affine section

Suppose one transformed cycle has at least \(\beta D\) **nondegenerate** sites with both observations correctly listed. Define
\[
      L=\lceil 8/\beta\rceil,\qquad
      T=\min\{t\ge1:p^{2t}>(1+4B')^{5n}\}.
\]
Assume \(L\le D\) and \(D(\beta/2)^4\ge T\). There are four distinct offsets in a cyclic interval of length \(L\) with at least \(T\) fully matched translates. Indeed the average number of matches per such interval is at least \(\beta L\). Discrete convexity of \(a\mapsto\binom a4\) and division by \(\binom L4\) give at least \(D(\beta/2)^4\) translates for some four-offset pattern. Shift the offsets so their minimum is zero. This argument permits the matches to lie on a proper subcycle.

Enumerate the offset patterns \(0=e_0<e_1<e_2<e_3<L\), the \(T\) candidate starts, and the symbol pairs at their four corners. At any start \(u\) the four evaluation values of \(z\) have the specified affine offset plus a common three-column matrix times \((c_1,c_2,c_3)^t\). Adjoin the leading coordinate 1 and choose one nonzero homogeneous row annihilating this affine image. Each start imposes one such linear equation modulo its distinct prime of \(K\) on five independent integral field slots. CRT gives exact index \(p^T\) for the resulting module \(\Lambda\subset R^5\), including when the local table has rank less than three. Physical sites shared by two translates need consistent true entries only on the winning trial.

On that trial,
\[
             h=(1,z,\sigma^{e_1}z,\sigma^{e_2}z,\sigma^{e_3}z)\in\Lambda,
             \qquad q(h)\le1+4B'.
\]
Compute the whole canonical filtration prefix \(W\) through normalized determinant \(S=\sqrt{1+4B'}\). It is proper since \(p^T>S^{5n}\). All its rational spaces are \(K\)-stable by invariance under scalar rotation. If the image of \(h\) in the quotient were nonzero, its first \(n\) root rotations there would be rationally independent and of lengths at most \(S\). Hadamard would give a quotient sublattice of normalized determinant at most \(S\), contradicting the filtration cutoff. This proves \(h\in W\), including when the first filtration term alone omits \(h\). [Canonical filtration algorithm, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

Choose a nonzero \(K\)-linear annihilator of \(W\). It gives an affine equation \(a+\sum_{j=0}^3 b_j\sigma^{e_j} z=0\). A nonzero constant alone excludes the trial. Otherwise the homogeneous direction has dimension at most \(e_3\) over \(\mathbb Q(i)=K^\sigma\). To see this, normalize a nonzero solution of the homogeneous equation to one by writing \(z=z_0v\). The new coefficients sum to zero. Express each \(\sigma^e v-v\) as a sum of shifts of \((\sigma-1)v\). The resulting operator has degree one less and nonzero leading coefficient; \(\sigma-1\) has a one-dimensional kernel over its fixed field. Induction gives the bound, with the order-zero case being scalar multiplication. Solve the affine rational system, intersect with \(R\) and \(c_0+z\in P\), and minimize the **original** \(q(c_0+z-c)\) there. For example, select a full-rank set of physical coordinate projections on its direction and enumerate the integral projected digits through \(\lfloor\sqrt{B'}\rfloor\), then reconstruct and verify the original word. The rational dimension is at most \(2(L-1)\).

There are at most \(8\binom{L-1}{3}\binom DT\ell^{8T}\) filtration calls for the two cycles and four output gauges. Wrong trials pay the same dimension-bounded verification cost. Finite-field and rational systems have polynomial written bit complexity per instance of linear algebra; the filtration confidence must cover all calls. For \(B=\operatorname{poly}(n)\), \(p\ge2^{n/4}\), inverse-polylogarithmic nondegenerate density, and \(\log(2\ell)=\operatorname{polylog}(n)\), the total cost is quasipolynomial for sufficiently large \(n\). Center denominators affect the bit cost of arithmetic, whereas \(T\) depends on the energy and dimension. If a global closest word is covered, taking the least verified original objective across the visited sections gives the global value and a witness. Producing the jointly covering tables on an arbitrary input remains open.

## Equal outputs supply a lower-field branch

If two correct outputs at the same site are equal, then \(A=C\). Otherwise \(s\mapsto h_s\) is a nonsingular projective map and separates the two shifts with no common zero. Thus equality gives a known local affine row on the small \(z\):
\[
   (\iota w)(u)\bigl(z(u)-(c'-c_0)(u)\bigr)
    =w(u)\bigl((\iota z)(u)-(\iota(c'-c_0))(u)\bigr).
\]
This remains valid when the reduction at one shift is indeterminate. Try starts whose two lists have an entry in common. At any \(T_0\) distinct starts with \(p^{2T_0}>(1+2B')^{3n}\), the same filtration argument in \(R^3\) for \((1,z,\iota z)\) gives an affine equation \(a+bz+d\iota z=0\). The direction of any consistent nonconstant equation is zero or a single \(F\)-line, since the quotient of any two nonzero solutions of the homogeneous equation is fixed by \(\iota\). This requires at most \(\binom{n}{T_0}\) calls. A resulting affine \(F\)-line still needs its original lower-dimensional CVP price. The bounded rational leaf in the nondegenerate branch is a stronger conclusion under its stated density condition.

## Why listing all exact centered phases would cost more

Fix a native prime in \([2^{n/4},2^{n/4+1})\), write \(m=n/2\), and use \(m-1\) even sites to form binary words \(b=\sum_{j=1}^{m-1}\epsilon_j X^{2j}\). Some syndrome \(s\) has at least \(2^{m-1}/p\) such words. Choose a rational integer \(a\equiv-s\pmod p\), put \(Q=4p+1\), and choose a center of the form
\[
          c=a+\frac12\sum_{j=1}^{m-1}X^{2j}
               +\frac{d+pX}{Q},\qquad 0\le d<2m.
\]
For large \(n\), both reserved digits \(d/Q,p/Q\) round to zero. Every \(x=a+b\) in the selected syndrome belongs to \(P\) and minimizes the distance even in the full integer coefficient lattice. Its displacement is \(h-(p/Q)X\) with \(h=b-\frac12\sum X^{2j}-d/Q\in F\). Distinct \(h\)'s give distinct exact phases \((h-(p/Q)X)/(h+(p/Q)X)\) by cross multiplication. They therefore give different centered \(F\)-lines.

Modulo \(p\) all those phases read one wherever \(h\) is a unit. For each \(b\), at most \(m\) of the \(2m\) trials for \(d\) cause any of the \(m\) split \(F\)-values of \(h\) to vanish, since \(Q\equiv1\pmod p\). Some single \(d\) therefore leaves at least \(2^{m-2}/p\) words regular at every upper site. **Exponentially many true CVP residual phases have the identical complete singleton table** at identity calibration, with polynomially many written center bits. They all lie in one affine physical \(F\)-flat. This distinguishes a price on a physical section from a list of every exact centered phase.

A direct smaller instance has \(n=32,p=257,\omega=11\) and \(c=\frac12\sum_{j=0}^{15}X^{2j}+(257/1025)X\). There are 255 native closest binary even words; 242 give unit denominators at all 32 roots, and 13 have two possible nonunit sites. The replay enumerates all \(2^{16}\) nearest ambient words. It also checks the two-shift affine table on seven scalar pairs over \(\mathbb F_{101}\), where the three-column rank is exactly three and adjoining the hidden affine readings preserves that rank. This checks the interpolation and the obstruction; no lattice filtration is run by this finite test. [Exact replay](../code/experiments/two_shift_affine_readings.py)
