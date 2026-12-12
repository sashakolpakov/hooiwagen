# Input-only quartic relation acquisition

This is a design record, not an executed or frozen experiment. Solver inputs
are a positive rational marked Gram `G`, an integral action `J` with `J^4=-I`,
and cap `B`. No relations, slopes, short vectors, or transport inverse are
supplied. Degree is four and ordinary dimension eight. The primary output is
certified acquired relations and a line cover; there is no universal capture
claim and no child SVP search in this first panel.

## Fixed panel

1. **Algebraic anisotropy:** standard `R=Z[zeta_8]` coordinates, metric
   `q=Q*q0(z1-sqrt(2)*z2)+q0(z2)`, `Q=2^64`, cap one, with
   `sqrt(2)=zeta_8-zeta_8^3`. This is an easy anisotropic control, minimum one.
2. **Dense transport:** case 1 transported by `U=I+L*u*v^T`, `L=2^64+13`,
   `u=(1,...,1)^T`, `v=(1,-1,1,-1,1,-1,1,-1)^T`. Since `v^T*u=0`,
   `U^-1=I-L*u*v^T`. Supply only `U^T G U,U^-1 J U,B`. This is a high-height
   input test; acquisition success is unknown because the input-derived chart
   may change the common-parameter family.
3. **Archived dense graph:** `H=[2,0,1,2],Q=4` from
   [global_graph_fixtures.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global_graph_fixtures.json), physical basis
   `[[I,0],[M_H,QI]]`, its Gram/action, and **cap five**. Archived minimum six
   exceeds its covolume scale `det(G)^(1/8)=4`; that scale is not asserted to
   be a rank-two lower bound. Reference minimum is verifier metadata.
   Do not reduce the cap by the even energy grid or tune the bank afterward.
4. **Isotropic decline:** `G=I8`, standard action, **cap four**. The balanced
   coefficient-integral quartic norm floor is `1/256`; therefore no strict
   certificate can pass. Decline does not imply the candidate ball is empty.

Cases 1 and 2 are isometric easy controls; case 3 is the nontrivial acquisition
question. Preserve every decline, failure, unsupported output and timeout.

## Exact acquisition

Validate positivity, `J^4=-I`, and `J^T G J=G`. Choose the first standard vector
and then the first outside its rational orbit to form the two-orbit chart `C`.
Verify `J C=C diag(J4,J4)`. Use `C^T G C` for field arithmetic and expand back
through `C^-1` to original integer coordinates.

Use 25 columns
`P_ab=product_sigma |sigma(z1)-(a+i*b)*sigma(z2)|^2`, for `a,b=0,...,4`.
Parameters are held common across embeddings. At rational Gaussian grid
points these are ordinary norms. Clear physical coefficient denominators
explicitly and retain each multiplier; do not infer coefficient integrality
from integer-valuedness or arbitrarily saturate the rational polynomial span.

Acquire the **full Z-image lattice** of these columns: select independent
physical rows as injective coordinates, compute row HNF of the transposed
matrix with its unimodular transform, retain nonzero rows and integer lifts,
and verify every zero row represents a genuine polynomial identity. Merely
retaining an independent column subset is insufficient.

Compute the exact canonical dual Gram and its two homogeneous rescalings:
`Gamma_circle=(3/8) Gamma_can`, `Gamma_bal=(3/32) Gamma_can`. The latter is
the embedding-product reference in
`HOMOGENEOUS_PRODUCT_REFERENCE_ACQUISITION.md`; it bounds all real mixtures
but is not a claimed unique inverse of `q^4`. There are no shifted columns.
Perform one exact Gram-LLL, verify its unimodular transform and rational LLL
inequalities, and compare every returned nonzero vector in all three norms.
Common Gram scaling does not require three LLL runs. Retain precisely the
integer combinations with `kappa*B^4<1`; each vanishes on every original
integer word through the cap. Save lifts, physical coefficients, exact norms
and comparisons. Identities are not acquired relations.

## Real family selection

Search the complete common-parameter family in each acquired relation span,
quotienting all polynomial identities and checking infinity. The native
rank-eight kernel yields one equation
`r=(a^2+b^2+2)^2-8a^2=(a^2+b^2-2)^2+8b^2`.
It has two real zeros but a complex curve, so the old zero-dimensional
Groebner prototype cannot be reused unchanged.

For every radial-leading quartic, normalize positively and derive the linear
terms of `F=a^2+b^2+u*a+v*b+w` from its cubic coefficients. Try the two
diagonal coefficient-derived constants. Also form
`Q0=[[e_a2-u^2,(e_ab-2uv)/2],[(e_ab-2uv)/2,e_b2-v^2]]`;
if `Delta=(Q00-Q11)^2+4Q01^2` is a rational square, try
`w=(Tr Q0-sqrt(Delta))/4`. For each attempt verify the exact identity
`e=F^2+sum d_j*l_j^2`, with positive rational `d_j`, by rational LDL of the
augmented residual quadratic Gram. Only then replace `e=0` by `F=l_j=0`.
This is a **real zero-set equivalence**, not polynomial-ideal equality over C.
Save the original equation, identity, PSD certificate and every failed try.

Then apply the prior bounded triangular Groebner/root routine with two-way
ideal certificates to the transformed equations. Unsupported real algebraic
output is incomplete. Decode accepted slopes and conjugates to proper field
lines, intersect with the original integer lattice by HNF, and verify basis,
action and Gram in original coordinates. This extends the prior
[slope-family-selector](../slope-family-selector/README.md) by acquiring its
relations and handling verified real SOS reduction.

## Predicted control outcomes

For case 1 let `w=z1-sqrt(2)*z2,v=z2`. Restriction of `P_ab` to `w=0` is
`r_ab*Norm(v)`, `r_ab=(a^2+b^2+2)^2-8a^2`, and `r_10=1`. The combinations
`P_ab-r_ab*P_10` span an eight-dimensional integer restriction kernel inside
the rank-nine image. Unit-metric product-tensor bounds give
`kappa(P_ab)<204^4<2^31`, `kappa(P_10)<28^4<2^20`, and `|r_ab|<2^11`.
Eight independent combinations therefore have squared norm below `2^44`.
Every monomial has positive `w` degree, so the anisotropic metric divides the
squared norm by at least `Q`. At `Q=2^64`, the eighth successive minimum
squared is below `2^-20`; rank-nine LLL gives eight returned norms below
`2^8*2^-20<1`. This scale was chosen before execution. The proof does not
predict arbitrary-chart acquisition.

For case 4, `4!*kappa_can` is a positive integer for every nonzero integral
quartic because the inverse Gram is integral. Thus
`kappa_bal >= (3/32)/24=1/256`, excluding the strict test at cap four.
This floor is specific to this degree, image lattice and reference; higher
degree, other references and general methods are not excluded.

## Independent checking and pricing

Freeze constructor, solver, checker, protocol and panel before execution. The
checker must not import the solver. Independently rebuild physical quartics;
verify chart/Hermitian conventions; compare every kernel entry with explicit
quartic contraction; check full image HNF, LLL transform/inequalities, integer
lifts and exact comparisons; verify SOS and ideal certificates; and check
line saturation, action and Gram. Use complete bounded physical enumeration
only for the small archived graph and isotropic controls. Do not scan the
high-height cases in original coordinates. Their verifier uses exact input
transport and explicit witnesses, kept out of solver inputs. Require rejection
of at least a corrupted norm, lift, and SOS/line certificate.

Record setup/import/whole-process times separately, dimensions and written
coefficient bit heights, HNF/LLL calls, relation counts per reference, selector
attempts, failed completions and returned or declined lines. Native LLL
internal arithmetic counts are not exposed and will not be invented. A hard
process-group deadline includes checking and preserves completed case records.
The deadline and schema will be fixed in `PROTOCOL.md` after source review.
This design record alone does not authorize execution.
