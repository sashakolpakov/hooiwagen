The quadratic odd-dual cone succeeds on the original nonfree example
after affine congruence rounding. A metric deformation of that same
module gives a genuine gap: every certificate is at most 36, whereas
the primitive minimum lies in [52,54] and the full affine energy
progression is \(2\mathbb Z\). Thus a single cone certificate, even
with this rounding, is incomplete for the original input class.
This does not refute quantum exact SVP or methods using additional
constraints, branching, or a different sampler.

Use the degree-32 nonfree rank-one input from
[NONFREE_RECOVERY.md](NONFREE_RECOVERY.md), with integral unimodular
Gram matrix \(G\), invariant action \(J\), and primitive minimum three.
Write \(D=32\) and \(c_i=G_{ii}\bmod2\). Since

\[
q(v)\equiv c^{\mathsf T}v\pmod2,
\qquad q(Jv)=q(v),
\]

the nonzero covector \(c\) is fixed by \(J^{\mathsf T}\) modulo two.
The annihilator of \(\Pi L\) has dimension one. Hence the covectors
odd on the nonzero primitive coset are exactly

\[
\ell\equiv c\pmod2.
\tag{1}
\]

As \(\det G=1\), put \(x=G^{-1}\ell\in\mathbb Z^{32}\) and
\(x_0=G^{-1}c\bmod2\). Then

\[
x\in x_0+2\mathbb Z^{32},\qquad
\ell^{\mathsf T}G^{-1}\ell=x^{\mathsf T}Gx.
\tag{2}
\]

These are precisely the characteristic vectors: \(Gx\equiv c\).
For every \(z\in\mathbb Z^{32}\),

\[
q(x_0+2z)=q(x_0)+4x_0^{\mathsf T}Gz+4q(z)
\equiv q(x_0)\equiv0\pmod8,
\tag{3}
\]

because \(x_0^{\mathsf T}Gz\equiv c^{\mathsf T}z\equiv q(z)\pmod2\).
The input-only exact affine-square exclusion checks

\[
\nexists z\in\mathbb Z^{32}:q(x_0+2z)\le8.
\tag{4}
\]

It has 64,671 nodes and no accepted leaf. An independently found vector
in this coset has energy sixteen. Thus

\[
\boxed{\min_{\ell\equiv c\ (2)}
       \ell^{\mathsf T}G^{-1}\ell=16.}
\tag{5}
\]

Now consider any certificate, with any finite number of odd covectors,

\[
H=dnG-\sum_i m_iS_{\ell_i}\succeq0,
\qquad m_i\ge0,\quad d>0.
\tag{6}
\]

Since \(J G^{-1}J^{\mathsf T}=G^{-1}\),

\[
\operatorname{tr}(G^{-1}S_\ell)
=n\ell^{\mathsf T}G^{-1}\ell\ge16n.
\]

Tracing (6) against the positive matrix \(G^{-1}\) gives

\[
0\le\operatorname{tr}(G^{-1}H)
\le dnD-16n\sum_i m_i,
\qquad
\boxed{\frac{\sum_i m_i}{d}\le\frac{32}{16}=2.}
\tag{7}
\]

The primitive coset has minimum three. Although the homogeneous form
has content one, all its energies on this coset are odd by (1). Thus

\[
q(v)\in1+2\mathbb Z,\qquad q(v)>1\Longrightarrow q(v)\ge3.
\tag{8}
\]

The cap also holds for individual odd linear forms without orbit
averaging. It obstructs equality of the raw real-valued bound with the
minimum, but not certification after the exact affine congruence (8).
The bounded generation experiment now verifies a rational bound
\(47/40>1\) using fourteen orbits from a pool of 256 covectors.
Together with (8) and an upper basis vector of energy three, this
certifies the primitive minimum exactly. The exact replay is
`python3 experiments/odd_dual_nonfree.py`.

The construction is basis independent and uses a genuine nonfree input
of the fixed-rank target. The positive free norm-97 experiment remains
valid.

**A deformation with a genuine congruence-rounded gap.** Keep the same
module and action, and set

\[
K=\Pi^{\mathsf T}G\Pi,\qquad G_t=tG+K,\qquad t=16.
\tag{9}
\]

These are positive integral invariant metrics. The module is still
nonfree of rank one, and the primitive residue is unchanged. The
previously checked input has \(q_G(v)\ge3\) for \(v\ne0\) and
\(q_G(v)\ge4\) for \(v\in\Pi L\setminus\{0\}\).
Consequently, for primitive \(v\),

\[
q_{G_t}(v)=tq_G(v)+q_G(\Pi v)\ge3t+4=52.
\tag{10}
\]

An input basis vector has \(G_t\)-energy 54. On the kernel, both
\(v\) and \(\Pi v\) are nonzero elements of \(\Pi L\), giving

\[
\lambda_1(\Pi L,G_t)^2\ge4t+4=68>54.
\tag{11}
\]

Thus the threshold \(B=54\) satisfies the original primitive-decoder
kernel promise. This example remains inside the intended special class.

For any odd covector the base inverse metric still gives (5).
Moreover, using \(J^{\mathsf T}GJ=G\) and \(\operatorname{tr}J=0\),

\[
\operatorname{tr}(G^{-1}K)=2D-2\operatorname{tr}J=64,
\qquad \operatorname{tr}(G^{-1}G_t)=32t+64=576.
\]

If \(dnG_t-\sum_i m_iS_{\ell_i}\succeq0\), trace against the
positive test matrix \(G^{-1}\). It follows that

\[
16\sum_i m_i\le576d,
\qquad \frac{\sum_i m_i}{d}\le36.
\tag{12}
\]

Exact gcd evaluation of the affine energy polynomial gives
\(c_\delta=2\), \(q_{G_t}(\delta)\equiv0\pmod2\), for
\(\delta=e_0\). This is the largest modulus for the whole coset,
so progression rounding leaves the cap 36 unchanged. Equations
(10)--(12) prove the claimed gap. The cap permits arbitrarily many
odd covectors and arbitrary nonnegative real weights, not just the
bounded numerical pool. It rules out completeness of this particular
lower-bound mechanism, not primitive search on this family or a
general quantum algorithm.

Exact arithmetic, the characteristic witness and the affine exclusion
are replayed by `python3 experiments/odd_dual_obstruction.py`; that
command also exports `lean/NonfreeCharacteristicData.lean`. The Lean
source passes Lean with warnings treated as errors and checks the exclusion for the integer square presentation using
the previously proved sound enumeration checker. Its identification
with the input Gram matrix is independently checked by exact rational
factorization in Python. The general modulo-eight and trace-cap algebra
is in `lean/OddDualCertificate.lean`. The full number-field instantiation
is mathematical prose, not a new formalized quantum complexity theorem.
The three exclusion theorems and their axiom dependencies are recorded
in `lean/nonfree_characteristic_audit.json`.

The next existence construction must retain affine congruences and use
information beyond this single quadratic cone. A sampler with the common
short-residue guarantee from
[SMALL_MODULUS_RECOVERY.md](SMALL_MODULUS_RECOVERY.md) remains sufficient.
Binary ramified normalization is independent of certificate completeness.
