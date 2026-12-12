# A multiplier that forces a zero conductor reading at the minimum

For the native coefficient metric, an integral multiplier can certify a single homogeneous section containing a shortest vector. Its certificate can be tested before learning the minimum energy or any of the lower-field readings. At a quadratic tower step the section is an ordinary ideal lattice over the half-degree field. The certificate has an intrinsic obstruction on inputs with large primal and fractional dual minima. [Finite replay](../code/experiments/native_annihilator_fold.py)

## The certificate

Use the notation of the [native syndrome cut](NATIVE_SYNDROME_SPECTRAL_CUT.md). Explicitly, let \(R=\mathbb Z[X]\) with \(X^n=-1\), \(K=\mathbb Q(X)\), \(Y=X^d\), \(F=\mathbb Q(Y)\), \(S=\mathbb Z[Y]\), and \(m=n/d\). Take \(n\) a power of two, \(d\ge2\) dividing \(n\), and the simple split prime ideal \(P=(p,X-\omega)\), where \(\omega\) has order \(2n\). Write \(q\) for squared coefficient length and \(\mu\) for the least such length of a nonzero word in \(P\).

Given any nonzero \(G\in R\), let \(c_k(f)\) be the constant \(X\)-slot of \(X^kGf\) for \(0\le k<d\). The \(c_k\) give all the slots of \(Gf\), up to permutation and multiplication by lower-field roots of unity. They have the same image ideal \(J=c_0(P)\), since \(X\) is a unit of \(R\). In particular \(GP\subseteq JR\). Both ideals are computed on the original integral lattice. The complementary LLL construction is one input source for \(G\).

Test a nonzero \(t\in R\) for
\[
                       tJR\subseteq GP .
\tag{1}
\]
HNF membership on generators of \(J\) suffices, since \(GP\) is an ideal. For every embedding \(\sigma:F\to\mathbb C\) put
\[
 M_\sigma^2=\max_{\rho|\sigma}|\rho(G)|^2,\qquad
 \alpha_\sigma^t=\frac1d\sum_{\rho|\sigma}|\rho(t/G)|^2,\qquad
 \kappa_t=\max_\sigma M_\sigma^2\alpha_\sigma^t .
\]
For every native minimum \(f\), at most \(\lfloor\kappa_t\rfloor\) of its readings are nonzero. Indeed (1) places every \(t c_k(f)/G\) in \(P\). Fourier orthogonality on the \(d\) extensions of each \(\sigma\) gives
\[
 \sum_k q(t c_k(f)/G)
 =\frac1m\sum_\sigma\alpha_\sigma^t \sum_k|\sigma c_k(f)|^2
 \le \kappa_t q(f).
\]
Each nonzero summand on the left costs at least \(\mu\). Taking \(q(f)=\mu\) proves the claim.

If \(\kappa_t<d\), some reading is zero. Multiplication by \(X^k\) puts that zero at \(c_0\) while preserving both \(P\) and \(q\). Hence **one predetermined section**, \(P\cap\ker c_0\), contains a minimum. More generally, if \(1\le r=\lfloor\kappa_t\rfloor<d\), the support on the circular list of \(d\) slots leaves at least \(\lceil d/r\rceil-1\) consecutive zeros. One can prescribe that entire zero interval by rotation. For \(r=1\) a single predetermined \(F\)-line suffices.

At the endpoint \(\kappa_t=d\), either the zero section contains a minimum up to rotation, or every reading of the chosen minimum is nonzero. In the latter case all \(d\) images have energy exactly \(\mu\), so the predetermined line \(P\cap(t/G)F\) contains a minimum. At \(d=2\) both branches are rank-one \(S\)-modules with the induced original metric. For larger \(d\), a single zero removes one \(F\)-dimension. Further work on the residual lattice must be charged.

There is a complete search for \(t\) at a fixed supplied \(G\). Since \(|\rho(t)|^2\le M_\sigma^2|\rho(t/G)|^2\), Parseval gives \(q(t)\le\kappa_t\). Enumerating squared coefficient length through \(d\) costs \(n^{O(d)}\), by writing each integral candidate as at most \(d\) signed monomials. This is quasipolynomial for polylogarithmic \(d\). The distortion comparisons take place in the real cyclotomic field of degree at most \(n\), so exact sign determination also covers equality. Strict interval certificates suffice on the displayed inputs. This bound concerns the multiplier search for each tried donor.

## A lower bound uniform over donors

Define \(\delta(P)=\min\{q(v):v\in P^{-1}\setminus R\}\). For every \(G,t\) satisfying (1),
\[
 \kappa_t\ \ge\ \frac{q(t)+(d-1)\min(\mu,\delta(P))}{d}.
\tag{2}
\]
Indeed, for \(\tau\in\operatorname{Gal}(K/F)\), the inclusion \(\tau(GP)\subseteq JR\) follows by conjugating \(GP\subseteq JR\). Thus \(v_\tau=t\tau(G)/G\) satisfies \(v_\tau\tau(P)\subseteq P\). For nonidentity \(\tau\), the ideals \(P\) and \(\tau(P)\) are coprime. An integral \(v_\tau\) therefore belongs to \(P\). A nonintegral \(v_\tau\) belongs to \((\tau P)^{-1}\), and Galois conjugation preserves the coefficient norm. The identity term is \(t\). Finally the average of \(q(v_\tau)\) over \(\tau\) equals
\[
 \frac1m\sum_\sigma \alpha_\sigma^t\,
          \frac1d\sum_{\rho|\sigma}|\rho(G)|^2 \ \le\ \kappa_t .
\]
This proves (2). In particular \(\kappa_t\le d\) requires \(\min(\mu,\delta(P))\le d+1\). The obstruction is specific to repairing every element of \(J\) with one multiplier in this metric.

## A test on one affine family of original words

Suppose an input computation supplies an affine lattice \(C\) containing a candidate minimum. Use HNF to compute \(C\cap P=x_0+M\), or certify that it is empty. For any subset of slots, test separate nonzero integral multipliers \(t_k\) for
\[
  t_k c_k(x_0)/G\in P,\qquad t_k c_k(M)/G\subseteq P .
\]
The second condition needs just the generators of \(M\). These checks use the joint native affine family before selecting any member. For \(Q_G(c)=m^{-1}\sum_\sigma |\sigma c|^2/M_\sigma^2\) we have \(q(t_k c/G)\le\kappa_{t_k}Q_G(c)\) and \(\sum_k Q_G(c_k(f))\le q(f)\). If every tested slot of a minimum in the family were nonzero, then
\[
         1\ \ge\ \sum_{k\ \mathrm{tested}}1/\kappa_{t_k}.
\]
A sum strictly above one forces a zero in a tested slot. Equality forces a zero or a minimum on one of the tested image lines. This argument can ignore all untested slots. A zero may be moved to the fixed original section when searching globally. To retain the affine restriction, rotate it with the word or branch on the tested zero positions.

An additive path graph can supply a containing affine lattice by taking integer spans of differences of attainable path outputs. The test is sound for the native words in that larger lattice. Coverage requires that the supplied families include a minimum and that the repair tests succeed on one such family. The existence of many independent switches at a corner alone supplies neither inequality.

At degree eight and prime 3217, two physical parity bits suffice on the odd sectors. The global repair with \(t=1\) fails there as a test on all of \(P\). Each odd sector repairs two readings, each with distortion below two, while the sector itself contains higher-energy words with all four readings nonzero. Three reduced sections and a fully charged fallback recover all 16 minima. [Local certificate and replay](NATIVE_LOCAL_REPAIR.md)

### Choosing a nonzero target from an affine offset

Write \(T_k f=t_k c_k(f)/G\). It suffices to know \(T_k M\subseteq P\). Choose a written offset \(r_k\in T_k x_0+P\), for instance \(T_k x_0\) itself. For every member of the family, \(T_k f-r_k\) is native. The no-search choice uses just an HNF lift of the source. Trying other translates can improve the metric bound, and computing them has to be paid for.

There is a rational test using the actual direction space of the affine family. Let \(z\) be the orthogonal projection of zero onto its real affine hull and let the columns of \(V\) be a rational basis of the direction space. Thus \(f=z+Vu\) and \(V^Tz=0\). Set \(A_k=T_k V\) and \(e_k=T_kz-r_k\), writing outputs as physical rational coordinates. For any nonnegative rational weights of sum one, form the symmetric matrix
\[
 D=\begin{pmatrix}V^TV&0\\0&q(z)\end{pmatrix}
      -\sum_k w_k [A_k\ e_k]^T[A_k\ e_k].
\]
Positive semidefiniteness is an exact rational test. It implies \(\sum_k w_k q(T_k f-r_k)\le q(f)\) throughout the affine family at every energy. If a minimum lies there, either \(T_kf=r_k\) at one positively weighted row, or all positively weighted repaired differences are shortest. In the second case it suffices to price one predetermined original affine line \(P\cap((t_k/G)F-r_k)\). In the first case the named equation can be intersected with the original source by HNF. A strict inequality on the source at the minimum removes the second case. These conclusions allow a nonnative affine origin for the images. They give an input test on the same branch where a nonzero target is needed.

At a named trial energy \(B=\mu\) the inequality need only hold on that sphere. For a simple sufficient test, stack the \(\sqrt{w_k}T_k\) into \(T\), stack the weighted offsets into \(r\), and let \(\kappa\) bound the squared operator norm of \(T\) on the direction space. Then
\[
        \big(\sqrt{\kappa(B-q(z))}+\|Tz-r\|\big)^2 < B
\]
forces one of the named equations on the minimizing word in the family. A negative radicand from \(B<q(z)\) certifies emptiness directly. None of these affine tests requires knowing the individual readings in the untested slots.

A named equation already constant on the affine hull gives no further dimension drop there. Check the rank after HNF intersection when counting progress on a sequence of these cuts.

## A finite quotient can force two readings to agree

There is a separate target selection test even when (1) fails. Set \(H=J\cap (GP:t)\), an \(S\)-subideal of \(J\), and \(D=[J:H]\). This index is computed by HNF. If
\[
                  d>2\kappa_t+D/(2m),
\]
every minimum has a zero reading or two different slots equal up to multiplication by a power of \(Y\). This costs one zero section and at most \(2m(d-1)\) homogeneous equality sections after rotation, independently of the number of candidate nonzero readings.

Indeed, otherwise the \(2md\) points \(y_{kj}=(t/G)Y^j c_k(f)\), for \(0\le j<2m\), are all distinct. Partition them by the class of \(Y^j c_k(f)\) in \(J/H\). Any two in a common part have a nonzero native difference of energy at least \(\mu\). In a part of size \(b\), the identity \(\sum_{i<j}q(y_i-y_j)=b\sum_i q(y_i)-q(\sum_i y_i)\) gives an energy sum of at least \((b-1)\mu/2\). The total is at least \((2md-D)\mu/2\), while the spectral inequality bounds it above by \(2m\kappa_t\mu\). This contradicts the displayed strict test. The equations \(c_0=Y^j c_h\), \(1\le h<d\), are proper because the slot map is invertible. On a restricted family one can substitute any certified upper bound on the number of classes occupied by these rotated readings.

For an axis quotient of order two and \(m\ge2\), the lower root \(i=Y^{m/2}\) acts trivially on that quotient. Thus \((1+i)t\) repairs the full axis, at distortion \(2\kappa_t\). In particular, local success with \(t=1\) on the binary example above is compatible with a global cut using a different multiplier.

## Verified inputs

At \(n=16,p=577,\omega=33,d=4\) the first complementary LLL row gives \(GP=JR\), certified by inclusion and the common lattice determinant \(577^4\). Of 31 unit and binomial patterns with positive constant coefficient, two pass. They are the signed rotations \(1-X^5\) and \(1+X^{11}\). Their distortion is below \(3.936706<4\). At the independently certified minimum of four, the earlier norm-only support bound is above \(5.034250\). The predetermined rank-12 section returns 48 shortest vectors in 343 exact enumeration nodes. Enumerating the full original lattice through the same cap takes 1,313 nodes and finds 96 shortest vectors. Each has two occupied slots, and its orbit meets the fixed section.

Two further degree-16 inputs use \(d=8\), giving a Gaussian lower ideal \(J=(j)\). Membership \(tj/G\in P\) checks (1) and supplies a physical upper bound. The first two complementary rows and 451 normalized signed patterns through energy three are tried before a full native check. At \(p=97,\omega=19\), the first donor fails the primitive row test. The second supplies \(t=1-X+X^3\) of distortion three and a physical word of energy three. The section retains 40 of 64 shortest words. At \(p=577,\omega=33\), both donors supply \(t=1-X^4\) with distortion below \(6.525710\) and a word of energy four. Each section retains 76 of 96 shortest words. In these two Gaussian cases the earlier norm bound agrees with the multiplier bound once evaluated at the upper energy from \(tj/G\). The replay uses python-flint 0.9.0. [Run the replay](../code/experiments/native_annihilator_fold.py)
