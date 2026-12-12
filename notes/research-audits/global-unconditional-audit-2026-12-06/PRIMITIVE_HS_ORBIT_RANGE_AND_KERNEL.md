# A short Hilbert--Schmidt tensor can lose the requested word in its orbit range

**Review status: FINAL / FROZEN.** Author, root, proof auditor and results
auditor completed full saved working-proof and final repository-copy
reviews through (8) and Section 8: all PASS. No mathematical program,
experiment, verifier, build or replay is used. Existing published sources
remain unchanged.

The assertion concerns a SUPPLIED BELOW-CAP tensor, not an exact
Hilbert--Schmidt minimizer. It gives an actual positive primitive query
whose tensor and entire root-of-unity orbit have a range containing no
word in the requested class through the cap. Its kernel nevertheless
recovers the original solution. Thus it tests a range-only readout, not a
general orbit-algebra or richer tensor readout.

## 1. Residue intersection alone is automatic

For every symmetric integer matrix F,

    diag(F) mod2 belongs to im(F mod2).                         (1)

Indeed, if v lies in ker(F mod2), then
diag(F)^T v=v^T Fv=0. Symmetry identifies the orthogonal complement of
the kernel with the image. Lift a solution of Fv=diag(F) mod2 to an
integer v. Then Fv belongs to the rational range of F and has exactly
its full diagonal residue. In particular a primitive class encoded by
A diag(F)=a is attained in the ORIGINAL range lattice. This proves no
bound on the energy of that class intersection.

## 2. A directly cited fixed-dimensional lattice

Harada's [Theorem 1 and Section 4](https://arxiv.org/pdf/1912.02358)
construct odd unimodular lattices U of dimension 52 with minimum five
and shadow minimum five. The shadow bound and the meaning of s-extremal
are stated on printed pages 1--2. We use this published theorem without
rerunning the source's constructions or computations.

For clarity, in an odd integral unimodular lattice every characteristic
class is a single coset w+2U. Its half is the shadow: w/2+U=S(U).
Characteristicity makes w/2 pair integrally with the even sublattice,
and nonintegrally with an odd vector; these are precisely the two shadow
cosets modulo the even sublattice. Thus the cited U has

    mu(U)=5,       min(w+2U)=20.                                (2)

Choose a characteristic w of norm 20 and write G for an integral
unimodular Gram matrix of U, with w also its integer coordinate column.
The vector w is not in 2U, because U is odd.

## 3. One dyadic gluing coordinate

In an orthogonal extra real line choose t with t^2=11/6. Put
e=-w/2+t, and define L0=U+Z e. Multiply its original metric by six.
In the integral basis consisting of a basis of U followed by e, its Gram is

    H = [ 6G        -3Gw ]
        [ -3w^T G     41 ].                                  (3)

It is positive definite and integral. A vector u+k e has energy
6||u-kw/2||^2+11k^2. If k=2j, this is
6||u-jw||^2+44j^2. If k is odd, u-kw/2 lies in the shadow of U, so
the energy is at least 30+11=41. Consequently mu(L0,H)=30.

Let a0=(w mod2,0), a nonzero class in L0/2L0. Its vectors have
u=w+2v and k=2j. When j is even, u-jw is characteristic and the
energy is at least 120. When j is odd, the energy is at least 44j^2.
Equality 44 occurs precisely at the two vectors

    x=w+2e=2t and -x.                                         (4)

Thus the requested class minimum is 44, although its intersection with
U alone has minimum 120. The global minimum 30 remains in U.

## 4. Actual marked modules in every dyadic degree

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], and
q0(a)=Tr_(K/Q)(a bar(a))/n. Take L=R^53 in the coefficient metric
H tensor I_n, and J the signed coefficient shift. Its primitive reduction
for Pi=1-J is

    A(sum_j zeta^j y_j)=sum_j y_j mod2.

Set a=a0 and B=44. Every through-B word has only one occupied coefficient
block, since two nonzero blocks cost at least 60. Section 3 therefore
gives the exact class minimum 44, attained by the signed root translates
of x. A Pi-divisible vector with only one nonzero block has an even block
and costs at least 120. A vector with at least two blocks costs at least
60; (1-zeta)y for a coefficient minimum y attains 60. Hence

    mu(L)=30>2B/3,       mu(Pi L)=60>B,
    min{q(y):Ay=a}=44.                                       (5)

This is a positive call under the stronger nuclear promise, with fixed
ring rank 53 and integral written data of polynomial size in n.

## 5. The below-cap tensor and its whole orbit range

Let F have the integral matrix diag(G^(-1),0) in one coefficient
diagonal block, and zero elsewhere. It is PSD of rank 52. The elementary
characteristic identity diag(G^(-1))=w mod2 shows A diag(F)=a.
One proof is to substitute v=G u into
v^T G^(-1)v=diag(G^(-1))^T v mod2; unimodularity and the
characteristic identity G w=diag(G) mod2 give the assertion.

The nonzero eigenvalues of (H tensor I_n)F are 52 copies of six. Thus

    HS(F)^2=tr(((H tensor I_n)F)^2)=36*52=1872<44^2.           (6)

Every J^j F(J^j)^T has range in U tensor R, and their ranges together
span exactly that proper subspace. Its ORIGINAL lattice intersection is
U tensor R. In fact the class minimum there is exactly 120, not merely
greater than 44. If its coefficient blocks u_j have sum congruent to w
mod2, then every signed sum sum_j epsilon_j u_j is characteristic.
Averaging its U-norm over all signs gives
sum_j ||u_j||^2>=20. Multiplication by six proves the lower bound 120,
attained by w in a single block.

So even the entire orbit range of this valid below-cap PSD tensor loses
every through-B word in the requested ORIGINAL class. Formula (1) is
consistent with this: the range meets the class, but only at higher energy.

## 6. The complementary kernel is useful

This control does not refute richer algebraic readout. Put
F_star=sum_(j=0)^(n-1) J^j F(J^j)^T and G_L=H tensor I_n. On every
coefficient block,

    F_star G_L = [ 6I  -3w ],
                 [  0    0 ]
    P=(1/6)F_star G_L is the orthogonal range projector.       (7)

It is rational, generally not integral: w has an odd coordinate. Its
kernel is the K-line of x=w+2e. Intersecting that line with ORIGINAL L
gives exactly R x. Indeed u=kw/2 is integral only when k lies in 2R,
because some integer coordinate of w is odd. Its coefficient metric
is 44 q0, so the original minimum in the requested class is recovered
immediately from this kernel. Exact rational linear algebra and lattice
intersection have polynomial written cost; no enumeration of a dyadic
glue group is needed.

The [published rank-48 HS control](PRIMITIVE_HILBERT_SCHMIDT_COUNTEREXAMPLE.md)
instead has useful integral range projectors. Together the two examples
show why both range and kernel, and their ORIGINAL intersections,
deserve attention. Neither proves a
general useful-decomposition theorem for an exact HS minimizer.

## 7. Optional existence variant: the range can lose the global minimum

The existing [ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md)
supplies, in every sufficiently large dyadic ordinary degree d, a
coefficient-metric unitary ideal U=J/bar(J) with an integral unimodular
Gram and mu(U)>=c d. Choose once a sufficiently large such d and set
b=ceil(sqrt(d))+1, with mu(U)>3b. This is an existence use of that
theorem, not a new algorithm acquiring the chosen class.

The underlying ordinary lattice U is odd. At the unique prime over two,
v_pi(U)=0, so its Z_2 localization is the coefficient lattice R_d tensor
Z_2 and contains a norm-one element. Lifting that element modulo two
to U gives a global vector of odd integral norm. Thus its characteristic
coset is nonzero; choose any characteristic w. Every characteristic
vector then has norm at least mu(U)>3b.

Repeat the construction with t^2=b/4, e=-w/2+t and metric scale four.
Its integral Gram is
[[4G,-2Gw],[-2w^TG,||w||^2+b]]. Even e-coordinates have energy
4||u-jw||^2+4bj^2. Odd e-coordinates have energy at least
mu_char(U)+b>4b. It follows that the global minimum is exactly 4b,
attained only by +/-(w+2e). The U-supported tensor G^(-1) has

    HS=4sqrt(d)<4b=mu(L0),
    mu(U in the scaled metric)=4mu(U)>12b.                    (8)

Extend coefficientwise to every new dyadic degree n as above. At the
nonzero primitive class of w+2e, B=4b, mu(L)=B and mu(Pi L)=2B.
The entire tensor orbit range contains no nonzero vector through B at
all. Its complementary K-line kernel again recovers the original minimum.
Here the fixed ring rank d+1 is unspecified but finite; the theorem
gives polynomial-height starting data, and after fixing d all base data
are constants in n. This does not settle rank-one or rank-two sources.

## 8. Exact scope and the unresolved minimizer question

No claim is made that the tensor in (6) or (8) is an EXACT HS minimizer
in its affine parity class. For example, in the rank-53 construction a
general single-block tensor has form [[A,z],[z^T,2k]]. Writing
v=z-kw and C=A-(vw^T+wv^T)/2-k ww^T/2 yields

    HS_H(F')^2=36 tr((G C)^2)+132 q_U(v)+484 k^2.

The parity condition is diag(A)=w mod2. Characteristic-vector minimum
bounds alone do not resolve this half-integral tensor-coset minimization.
The narrow conclusion proved here is the failure of range-only
cap-preservation for an arbitrary valid below-cap HS tensor. It does not
exclude a better proposal distribution, exact-minimizer rigidity, kernel
readout, nonscalar orbit algebra, or a complete nuclear-body supplier.

The original problems in these examples are easy once this fixed
construction or its complementary kernel is recognized. No computational
hardness claim follows. All fields, matrices and transformations used
above are supplied analytically, with no in-session construction replay.
