# Exact tower transfer preserves the actual order and its gates

**Status:** final/frozen. Author, root, proof auditor and Socratic peer
completed full saved-copy reviews: PASS. No mathematical program,
experiment, import, build, producer or replay was executed.

The usual dyadic scalar extension preserves minima exactly. It also
preserves their field profiles, the relative discriminant root of the
SAME acquired algebra's actual multiplier order, and whether the original
projective module is free. Repeating the same invariant tensor bank
preserves its ordinary canonical flag, slopes and relative ranks.

These are exact transfer statements, not an impossibility theorem.
They do not restrict acquiring a different algebra, changing a tensor
bank, or using additional mixed-Galois measurements after extension.

## 1. Minimum and profile preservation are exact

Let K=Q(zeta_(2n)), R=O_K, n>=4 dyadic. Let L be a projective
R-lattice of rank r with positive Hermitian form H and ordinary
squared energy q(x)=av_K H(x,x). For a power of two s, put

    K'=Q(eta), eta of order 2sn, eta^s=zeta_(2n),
    R'=O_(K'), L'=R' tensor_R L, H'=H extended to K'.

The relative integral basis gives, also for nonfree L,

    L'=direct_sum_(0<=j<s) eta^j L,
    q'(sum_j eta^j x_j)=sum_j q(x_j).                (1)

Indeed normalized relative trace kills eta^(j-l) for j!=l in this
range, and eta bar(eta)=1. Consequently

    mu(L')=mu(L),
    Min(L')=union_(0<=j<s) eta^j Min(L).              (2)

Every minimum has exactly one occupied block, since two nonzero
blocks would cost at least twice the positive minimum. Its FIELD
profile is also unchanged:

    H'(eta^j x,eta^j x)=H(x,x).                       (3)

Thus this scalar extension does not turn a nonconstant minimum
profile into constant six, or reduce the numerical minimum.
It supplies an exact recovery map from any upstairs minimum.

Equations(1)--(2) are the existing
[scalar-tower construction](../../SCALAR_TOWERS.md) and
[usual quadratic-extension identity](../../QUADRATIC_EXTENSION_FIBERS.md#two-choices-of-extension),
iterated. Equation(3) makes their profile consequence explicit.
The separate [projected-site theorem](QUADRATIC_PROJECTOR_MINIMUM_DESCENT.md)
also has exact minimum recovery, with image Gram G/2 and inverse
trace. It retains the actual image rather than replacing it by a
site intersection or a maximal-order saturation. Neither theorem
supplies an optimizer for the transferred lattice.

## 2. The actual multiplier order commutes with this base change

Put V=K L and supply a faithful finite etale K-subalgebra
E subset End_K(V). Its actual integral multiplier order is

    O=E intersection End_R(L).

Let V'=K' tensor_K V, E'=K' tensor_K E acting on V', and retain
L' from Section 1. Then the EXACT actual order upstairs is

    O_actual'=E' intersection End_(R')(L')
             =R' tensor_R O.                        (4)

This holds for projective L, without freeness or an unramified
extension assumption. To prove it, write A=End_R(L) and
M=End_K(V). Finite projectivity gives

    R' tensor_R A = End_(R')(L').

This identification can be checked on local free presentations;
it is the usual finite-projective Hom base-change identity.
Also K tensor_R R'=K'. The defining intersection is the kernel
of the R-linear map A -> M/E. Since R' is free, hence flat,
over R, tensoring preserves that kernel. The resulting map is

    End_(R')(L') -> End_(K')(V')/E',

whose kernel is precisely the first expression in(4).
No extra saturation or enlargement is being inserted.

The finite-projective facts are standard; see
[Stacks, finite projective modules](https://stacks.math.columbia.edu/tag/00NV).
The repository's [real-order transfer](../cm-packet-audit/REAL_ORDER_TRANSFER.md)
already uses a flat-kernel argument for a different endomorphism
order. Here the kernel explicitly identifies the actual multiplier
order of the SAME scalar-extended algebra.

For a quadratic presentation L=I inside E, the actual module is
I'=R' tensor_R I inside E'. An invertible O-ideal remains invertible
over O'=R' tensor_R O. The extended metric, adjoint and all original
membership conditions are retained. If E' splits, (4) still holds;
the maximal product order need not be the actual order.

## 3. Relative discriminant roots and thresholds do not improve

Let d=disc_R(O). We use the RELATIVE order discriminant, not the
absolute rational discriminant of E. Trace of multiplication and
its determinant commute with base change, so

    disc_(R')(O')=d R'.                              (5)

One can check this in each local basis of the projective order O:
the trace-pairing matrix is simply extended to R'. This is the
standard [finite locally free discriminant construction](https://stacks.math.columbia.edu/tag/0BVH).
Taking absolute ideal norms gives

    n'=sn, D=Norm_(K/Q)(d), D'=Norm_(K'/Q)(d R')=D^s,
    (D')^(1/n')=D^(1/n).                             (6)

In particular, for every fixed positive c,

    (D')^c<2^(n') iff D^c<2^n,                       (7)

and the same equivalence holds with <=. The odd part likewise
satisfies D'_odd=D_odd^s. These statements concern the actual
order in(4); replacing it by a maximal order changes the input.
This does not contradict a maximal-field discriminant drop in a final
twist or a fresh projective construction upstairs: the original
base-changed lattice retains the compensating conductor.

If E/K is a nonsplit quadratic field, it can split in this dyadic
tower only when E is the unique quadratic intermediate K_(2n).
Indeed Gal(K_(sn)/K_n) is cyclic, so there is only one quadratic
subfield. That intermediate has maximal relative discriminant 4R,
as the integral basis 1,theta with theta^2=zeta shows. Every order in
it has discriminant root at least four. Hence a field that splits
in this tower does not newly enter the small-discriminant gates
D^18<2^n or D^324<2^n by such splitting.

## 4. A split example that retains the missing gluing

Take E=K_(2n), O=R_(2n), L=O of R-rank two, theta^2=zeta, and
H(x,y)=(1/2)Tr_(E/K)(x bar(y)). In the R-basis 1,theta this is
the identity Hermitian Gram, so the ordinary minimum is one.
After extending scalars to R'=O_E,

    E tensor_K E = E x E,
    O tensor_R R' = {(u,v) in R'^2:u=v modulo 2R'}.
                                                               (8)

The second map sends a+b theta to (a+b theta,a-b theta), now with
a,b in R'. Its image is exactly(8), since theta is a unit and
the inverse is ((u+v)/2,(u-v)/(2theta)). This is the actual order
and lattice from(4). Its conductor in R'^2 is 2R', and its
relative discriminant is 4R', so the relative root remains four.

The extended metric is (|u|^2+|v|^2)/2 at each embedding.
The actual lattice retains minimum one by(1). Enlarging it to
R'^2 admits (1,0), of ordinary squared energy one half. The
maximal product order would therefore erase a real membership
condition and change the minimum. Field splitting alone does
not authorize that replacement.

## 5. A nonprincipal determinant does not become principal

Exterior powers commute with this flat extension:

    det_(R')(L')=R' tensor_R det_R(L).                (9)

For a fractional R-ideal A, norm after ideal extension is
N_(K'/K)(A R')=A^s, including at the ramified dyadic prime.
The ordinary class group of a dyadic cyclotomic field has odd
order. Since s is a power of two, multiplication by s is
injective on that class group. Therefore

    A R' principal implies A principal.             (10)

This exact norm/oddness argument is already explicit in
[bounded profile descent](../../BOUNDED_PROFILE_DESCENT.md) and
[the class-group calculation](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor).
It does not assume Weber class number one. By (9)--(10), a
nonfree projective R-module remains nonfree in every such tower;
a free module remains free by construction. In the integral selfdual
setting, positive-unit squares identify freeness with the UNITARY
determinant-line generator gate. That gate cannot start passing merely
through this scalar extension.

## 6. The same invariant tensor bank has the same canonical flag

Fix k and use the invariant tensor lattice Gamma_R^k L with its
inherited Hermitian metric. For projective modules its orbit-sum
local bases, or the dual symmetric-power description, give

    Gamma_(R')^k(L')=R' tensor_R Gamma_R^k(L).        (11)

Thus the ordinary metric upstairs is the orthogonal sum of s
copies of the same original tensor lattice, by(1). The canonical
filtration here is the ORDINARY lattice filtration, as in the
[determinant-twisted canonical audit](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md#2-why-the-ordinary-canonical-filtration-survives-the-twist).

Let M be that original ordinary lattice. Its s-fold orthogonal
sum has all slot sign flips and slot permutations as isometries.
Uniqueness of its first canonical rational subspace forces
invariance under those maps. Sign flips split the rational subspace
into its coordinate intersections, and permutations make all
intersections identical. Saturation therefore makes the first
canonical lattice N direct-summed s times for a saturated N in M.

The normalized covolume of N^s is the normalized covolume of N.
Every competing original sublattice also has such an s-fold copy.
Hence N is minimizing downstairs. The largest-minimizing-space
characterization of the first canonical term identifies N with
the first term of M: its repeated copy is also minimizing upstairs,
so maximality in both directions gives equality. Orthogonal
quotients again repeat s copies, and induction gives the entire
canonical flag. All slopes are unchanged. Ordinary ranks multiply
by s while the field degree also multiplies by s, so relative
marked ranks are unchanged as well.

This concerns the SAME invariant tensor construction. If an
ordinary Gamma_Z bank is instead formed from the enlarged ordinary
lattice, it has additional mixed blocks and is outside(11). If an
endpoint algebra is uniquely and functorially specified by that
same bank and flag, its base change is the corresponding algebra
upstairs, and(4)--(7) apply. A newly chosen algebra, a different
metric or mixed-Galois tensor bank is not covered by that statement.

## 7. What the existing profile-six processors now cover

For an already acquired FREE INTEGRAL SELFDUAL binary lattice with a
compatible quadratic presentation,
the strict common gate D^324<2^n gives a complete constant-profile-six
decision/search interface. The
[nonsplit norm-tensor theorem](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
certifies NO in the field case; its odd-prime existence gate is
automatic under that bound. The
[split product theorem](FREE_SPLIT_PROFILE_SIX_PRODUCT_READOUT.md)
lists the entire shell in the split case, because the common gate
implies its weaker D^18<2^n gate. Original module membership is
retained in both results.

This is a supplied/acquired-algebra, free-source, discriminant-bounded
profile statement. It does not establish that every input has such
an algebra, that every minimum has constant profile six, or that
all numerical minima are bounded. Equations(1)--(11) explain why
merely repeating the SAME minimum-preserving scalar extension does
not improve those particular gates or canonical ranks.

The written construction has polynomial cost in the final dimension
snr and original bit length: use the relative power-basis slots,
repeated Gram, and the extended original order/module generators.
No class group or maximal-order computation is required for the
identities. A large extension degree still incurs its final written
dimension; binary encoding of s does not make that dimension free.
This cost concerns the written input or an already written tensor bank;
constructing a new Gamma^k bank must separately pay its written size
and acquisition cost. Equation(11) does not waive that cost.
The theorem leaves new pair acquisition, reselected algebras,
mixed/sparse tensor constraints and input-derived moment banks open.

## Review record

Author, root, proof auditor and Socratic peer: full final saved-copy
reviews PASS, including the scope and theta-notation clarifications.
The mathematical source is frozen.
