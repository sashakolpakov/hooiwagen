# Exact approximation criterion for jointly unit quartic rows

Analytical audit note, 9 December 2026. This isolates the remaining energy requirement for the actual sparse-five augmentation. It supplies neither a class-count obstruction nor a uniform approximation theorem. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS. No mathematical execution was used for this analytical audit.

## 1. Original metric and the actual row tuple

Let L have a rational positive Gram q, an isometric quartic action O=Z[eta], eta=zeta_8, and its E=Q(eta)-Hermitian form h(x,y)=sum_(j=0)^3 <x,eta^j y> eta^j, linear in x. Put H_x=h(x,x). Its two real values h_(x,+),h_(x,-) are positive for nonzero x and satisfy q(x)=(h_(x,+)+h_(x,-))/2. Supply actual integral dual rows y,y+z_1,...,y+z_k. For the coverage argument only, assume an original nonzero minimum w has unit reading on every row, so

    h(w,y)=1,   h(w,z_i)=0,   mu=q(w),   mu<=B.                (1)

No selfduality assumption is needed. Let Z=span_E{z_1,...,z_k}, use its actual rank, and let P_Z be the original orthogonal projection onto its real scalar extension. Because Z is E-stable, ordinary orthogonality to Z is equivalent to Hermitian orthogonality. Let t be the continuous original-metric center of these joint unit equations.

The setting and original completion interface are those of the published [quartic fiber note](QUARTIC_UNIT_FIBER_RADIUS_AND_COMPLEMENTARY_PAIRS.md), and of the published [independent-row augmentation](INDEPENDENT_QUARTIC_UNIT_ROW_CATALOGUES.md), SHA256 67cb2c7cdbb8dde3211f0aa228bb14421fd283aef1524d1a3e3b054123331790. The formulas here are proved directly, rather than importing an approximation guarantee from either note.

## 2. Exact two-place formula

Decompose y=w/H_w+u, so h(w,u)=0. Put v=(I-P_Z)u and y_Z=(I-P_Z)y. Since Z is perpendicular to w, y_Z=w/H_w+v and

    H_(y_Z)=H_w^(-1)+H_v,      t=y_Z/H_(y_Z).                  (2)

Indeed h(t,z_i)=0 and h(t,y)=1. The vector t belongs to the normal space span_E{y,Z}, so it is the unique least-norm point of the joint fiber. The inverse in (2) exists since h(w,y_Z)=1. These assertions remain valid for dependent z_i or Z=0.

Write h_+=h_(w,+), h_-=h_(w,-), and e_+,e_- for the nonnegative real values of H_v. At the two places the values of H_t are h_+/(1+h_+ e_+) and h_-/(1+h_- e_-). Therefore the ORIGINAL residual is exactly

    mu-q(t)=q(w-t)
      =(1/2) sum_(sign=+,-) h_sign^2 e_sign/(1+h_sign e_sign).
                                                                    (3)

Thus energy capture by a named jointly unit row tuple is a specific approximation problem: its zero-reading difference space must approximate the perpendicular part u of the base row. Independence alone does not bound either e_sign.

## 3. Explicit sufficient and necessary accuracies

For every delta>0, h_sign<=2mu<=2B in (3) gives the sufficient condition

    q((I-P_Z)u)<=delta/(4B^2)  ==>  mu-q(t)<=delta.           (4)

Conversely, if mu-q(t)<=delta, each nonnegative summand before averaging in (3) is at most 2delta. Whenever h_sign>2delta this implies

    e_sign<=2delta/[h_sign(h_sign-2delta)].                  (5)

There is a uniform comparison for an original minimum. Multiplication by the units 1+sqrt(2) and its inverse preserves L. Comparing their energies with mu gives h_sign>=c mu, where c=1-1/sqrt(2). If delta<=c mu/4, then (5) yields q((I-P_Z)u)<=4delta/(c^2 mu^2). The proof of (4) also permits B=mu as a theoretical sufficient bound, even though mu is not supplied. Thus the intrinsic squared approximation scale in this range is of order delta/mu^2; using the written B gives the conservative sufficient test (4). This is not an assertion that the acquired dictionary attains either scale.

## 4. What the sparse-five bank must still supply

In the actual augmentation, every row is y_0+sum_j c_j v_j, with y_0 in the acquired small-bias catalogue, v_j in its written full dual basis, at most five nonzero c_j, and the bounded coefficients specified in that construction. Any tuple of ell augmented rows has its normal E-span inside the span of at most ell base catalogue rows and 5ell dual columns. If a common base y is itself selected and all selected rows are jointly unit on w, their shifts from y are actual zero-reading vectors; (3)--(5) apply to their span Z. In every other case choose one actual selected row as y and subtract it from the others. Those actual differences, not an unrestricted larger coordinate span, define Z.

The original minor argument proves that enough correct differences span all of w's E-orthogonal complement. It does not quantify approximation of u by O(log D) of those differences. Conversely the separate bad-catalogue example does not disprove approximation by this actual augmentation; sparse shifts repair that example. Nor can the structural containment above be inserted into a class-blind counting argument for a bank acquired separately from each input.

Everything needed to compute t for a NAMED tuple is input data: y_Z is obtained directly from y,z_i in the original Gram, without w or u. Exact rational projection computes q(t), and the sufficient cap test B-q(t)<=delta can be checked directly; if the tuple really contains a minimum through B, it then meets the residual bound. Empty, dependent or over-cap tuples are treated by actual linear/normal-form tests. The unknown quantities u and H_w appear only in the exact coverage criterion, not as supplied algorithmic inputs. At polynomial catalogue size, enumerating O(log D)-sized tuples costs quasipolynomially many such polynomial-bit tests, with every failed branch charged and a fixed exponent on original written height. Obtaining an original word still requires the separate priced completion operation and a tuple meeting its radius; no such uniform tuple guarantee is proved here.

Full analytical coverage through (5), Sections 1--4. Working-copy reviews: all four FULL saved-copy analytical reviews PASS. Final repository-copy and exact README reviews: all four FULL analytical reviews PASS.
