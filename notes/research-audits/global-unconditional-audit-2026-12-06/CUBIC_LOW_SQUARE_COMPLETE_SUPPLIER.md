# Complete acquisition of cubic K-squares below corrected energy eight

The corrected integral cubic tensor module admits complete polynomial
acquisition of all K-squares of energy strictly below eight. The original
projective binary module and every membership condition are retained.
This is a fixed-cap supplier, not a global optimizer or an ordinary-six
capture theorem.

**Review status:** author, root, proof auditor and Socratic peer completed
full final repository-copy reviews through (8), all PASS.
The mathematical source is frozen; only this factual review record followed
the completed final reviews.
No mathematical program, experiment, verifier, build or replay was run.

## 1. Acquired source and target

Use the notation and hypotheses of
[the cubic tensor/anchor theorem](CUBIC_TENSOR_MODULE_AND_DYADIC_ANCHOR_TRANSFER.md).
Thus n>=4 is dyadic, K=Q(zeta_(2n)), R=O_K, and L is the ORIGINAL integral
selfdual projective Hermitian binary source in the canonical rank-four
quartic branch. Put S=Gamma_R^2 L and M=O3 S. The corrected Hermitian
metric H_tilde=2H_S on M is integral. Write q_tilde=av(H_tilde),
q_L(x)=av(H_L(x,x)), and i=zeta_(2n)^(n/2).
Write pi=1-zeta_(2n) and q0(a)=av(a bar(a)) for the coefficient metric.

The cubic etale algebra E, acquired resolvent order O3, calibration B_y, and positive
beta are acquired. For v in M put w=B_y(v) and

    gamma(v)=2 beta w bar(w) in O3^vee,
    H_tilde(v,v)=Tr_(E/K)(gamma(v)).                       (1)

Write d3=disc_R(O3), D3=N_K(d3), and C3=D3^(1/n). The actual canonical
[cubic-order theorem](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md)
gives the sufficient coarse bound

    C3 <= 32/96^(3/5) < 27/8.                             (2)

The task here is to list every NONZERO K-square v=z^2 in M with
q_tilde(v)<8. The word z initially belongs only to K L. This is not the
same as asking for every tensor of small norm or for all original words
of ordinary energy at most six.

## 2. A norm gap for every regular cubic reading

For any regular gamma in O3^vee, the order-module inclusion

    gamma O3 subset O3^vee

has finite positive integer index

    [O3^vee:gamma O3]=D3 |N_(E/Q)(gamma)| >= 1.             (3)

Indeed the covolume ratio between O3 and its relative trace dual is D3;
multiplication by gamma has absolute rational determinant |N(gamma)|.
This argument works for a nonmaximal or nonfree order and for every
etale splitting type. It does not require an invertible ideal or a global
monogenic presentation.

If w=B_y(v) is regular, all geometric components of gamma(v) are positive.
AM--GM on the 3n geometric components, with multiplicity, therefore gives

    q_tilde(v) >= 3 |N_(E/Q)(gamma(v))|^(1/(3n))
               >= 3 C3^(-1/3) > 2.                       (4)

Since M with H_tilde is integral, q_tilde(v) is an integer. Thus every
regular tensor has corrected energy at least three. In particular, an
integral norm-one tensor cannot have a regular cubic reading. In a cubic
FIELD every nonzero reading is regular, but (4) is not restricted to that
case.

## 3. Exact profiles of K-squares below eight

Let v=z^2 be a nonzero K-square in M. The published dyadic transfer gives

    x=(1-i)z in L,
    H_tilde(v,v)=h_x^2/2 in R,  h_x=H_L(x,x).             (5)

Expand the totally positive integral real profile in its actual integral
power basis:

    h_x=c+sum_(1<=j<n/2) a_j t_j,
    t_j=zeta^j+zeta^(-j),
    c=q_L(x) in Z_(>0),  a_j in Z.

Orthogonality of the power basis gives

    q_tilde(v)=c^2/2+sum_j a_j^2 in Z.                    (6)

Consequently c is even. If q_tilde(v)<8, then c=2. The complete
[trace-two profile theorem](TRACE_TWO_PROFILE_RIGIDITY.md)
now gives h_x=2 or h_x=2+epsilon t_j, epsilon in {1,-1}.
For the latter possibility,

    h_x^2/2=3+2 epsilon t_j+t_(2j)/2.

For 1<=j<n/2 the folded t_(2j) is either zero, when j=n/4, or a signed
member of the real integral power basis. Integrality therefore forces
j=n/4. Since t_(n/4)=sqrt(2), the entire list is

    h_x=2,               H_tilde(v,v)=2,                 q_tilde=2;
    h_x=2+epsilon sqrt2, H_tilde(v,v)=(1+epsilon sqrt2)^2,
                                                               q_tilde=3.
                                                               (7)

In the second row eta=1+epsilon sqrt2 is an R-unit. The tensor v/eta
belongs to M and has entire corrected Hermitian profile one. It need not
remain a K-square, and no such assertion is needed. Multiplication by
eta^-1 preserves regularity of its cubic reading. Thus (4) rules out a
regular reading in the second row as well as in the first row.

Every K-square under consideration is therefore NONREGULAR in E.

## 4. Finite original lines and a complete polynomial supplier

Let T=Jac(F,Hess(F))/36 be the acquired nonzero sextic from the canonical
quartic. Its rational coefficient line may be nonprincipal; choose any
nonzero rational representative for the following zero-locus calculation.
The calibrated cubic representation has geometric components proportional
to the three nonzero quadratic covectors q_i(z), whose product is a
nonzero multiple of T(z). Thus

    B_y(z^2) nonregular  <=>  T(z)=0.                     (8)

This identity is invariant under the rational chart and determinant
scalings. It follows either from the cyclic determinant used to acquire
y or from the spectral diagonal form. It holds for projective L; an
integral unitary determinant generator is unnecessary.

Factor the binary sextic over K and retain its K-rational projective
zeros, including a possible line at infinity. There are at most six.
For each such line ell acquire the exact rank-one module L_ell=L intersect
ell, with its inherited integral metric. Apply the complete recognition
algorithm in [SMALL_ENERGY](../../SMALL_ENERGY.md).
It covers arbitrary projective integral rank-one inputs: a nonzero word
of energy at most two exists precisely when L_ell is R-isometric to
((pi^s),q0), 0<=s<=n/2. A determinant test selects the possible s; the
ratio-ideal equality and one norm-prescribed
[Lenstra--Silverberg Theorem 1.3](https://arxiv.org/pdf/1706.07373) call
construct the isometry or correctly reject it.

After a successful isometry, list ALL coefficient vectors of energy at
most two in R: zero, signed coordinate units, and pairs of signed distinct
coordinate units. Test membership in (pi^s) and pull back. There are
O(n^2) proposals. This upgrades the prior's shortest-vector output to a
complete ball list without assuming any additional norm oracle.

For every resulting nonzero original x form

    z=x/(1-i),  v=z^2,

and retain exactly those with v in the ACTUAL M and q_tilde(v)<8.
Duplicate removal is exact. Every desired v occurs because (5)--(8)
place its x on a listed line with q_L(x)=2. Conversely every retained
v satisfies all defining conditions by direct original-coordinate tests.

This is a deterministic polynomial-time mathematical processor after
the already charged canonical source: fixed-degree factorization over K,
at most six exact line intersections, at most six norm-prescribed
isometry tests, and O(n^2) output proposals per line. The written field,
line, ideal, metric, factor and output heights have fixed polynomial bounds
in the original written input. Failed lines and failed norm tests are
charged. No residue field, order quotient, cofactor bank or unknown shell
is enumerated. In a cubic FIELD the output is empty by (4) and (7).

## 5. Exact scope of the improvement

The new composition prices the entire K-square shell q_tilde<8 in the
corrected cubic module, including projective original sources. It uses
the actual canonical discriminant bound and preserves every original
membership condition. It is stronger than a conditional supplier or
merely a field-branch exclusion.

It does not show that an arbitrary positive ordinary-six query has such
a tensor. Even an original constant-profile-six word z gives
q_tilde(z^2)=72. For nonconstant profiles the Cohen theorem supplies a
fixed moment bound, but not the threshold eight. Multiplication by the
cubic order does not preserve the whole pure-square cone except in the
already stated scalar/sign cases. No reduction of that higher tensor cap
to this acquired low shell has been proved here.

The rank-one recognition and trace-two classification are prior results;
the additions are the regular codifferent gap on the ENTIRE corrected
module, its combination with square-profile integrality and unit
normalization, and the resulting finite-line complete supplier.

All four full final repository-copy reviews through (8): PASS.
The mathematical source is frozen; no further mathematical edits are planned.
