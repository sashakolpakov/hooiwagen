# Affine cube hashing and the cost of homogenizing its floor

Alexander Kolpakov

The prescribed-place construction in [Affine forbidden residue by cube hash](AFFINE_FORBIDDEN_RESIDUE_BY_CUBE_HASH.md) gives a randomized reduction between affine closest-point problems. Its binary encoding and retention probability do not require a conjectural supply of split primes. The auxiliary rank and the affine oracle calls remain part of its cost. The construction does not yet reduce these calls to a bounded collection of lower-field homogeneous SVPs.

There is a stronger obstruction to its direct homogenization than a count of short coefficient words. At characteristic three, a single explicit pure auxiliary word beats the common binary-cube floor for every positive invariant metric preserving that floor, even when the metric couples the source, tag, and auxiliary tracks. The source can be any marked lattice, including a nonprincipal ideal. This is a statement about the specified construction, not a lower bound for unrestricted SVP.

## What the affine construction provides

Write \(O=\mathbb Z[\eta]\), where \(\eta\) has order \(2m\), with dyadic \(m\). At a prescribed odd prime ideal \(P\), let \(O/P=\mathbb F_q\), \(q=p^f\). Choose the largest dyadic divisor \(d\mid m/f\) with \(d^{d/2}<p\), and put \(f_d=\operatorname{ord}_{2d}p\le2\). One auxiliary track supplies
\[
                         L_0=(f/f_d)d                         \tag{1}
\]
injective binary choices at sites \(j+t m/d\), with \(j<f/f_d\) and \(t<d\). A nonzero difference in a subblock has absolute norm at most \(d^{d/2}<p\); independence over \(\mathbb F_{p^{f_d}}\) then combines the subblocks. Truncating the last track retains injectivity. The resulting number of auxiliary tracks is
\[
        k=O\!\left(1+\log\log(3p)+\frac{\log q}{m}\right).  \tag{2}
\]

For \(q\ge8\), take \(\ell=\lfloor\log_2(q/4)\rfloor\), \(N=2^\ell\). Independent uniform multipliers in the **full** field \(\mathbb F_q\) give collision probability \(1/q\) for each pair of distinct auxiliary tuples. If \(T\) is their image, without listing that image one has
\[
 \mathbb E|T|\ge N-\binom N2/q\ge7N/8,
 \qquad q/8<N\le q/4.                                      \tag{3}
\]
For fresh independent uniform \(a\ne0,c\in\mathbb F_q\), every fixed \(v\ne0\) satisfies
\[
 \Pr(c\notin T,\ c+av\in T\mid T)
       =\frac{|T|(q-|T|)}{q(q-1)}.
\]
Consequently the unconditional probability is greater than \(21/256\). This includes both rejection of zero and retention of one prescribed nonzero value; it is not a simultaneous guarantee for all nonzero values. The finitely many fields \(q<8\) can instead use named affine fibers.

An auxiliary coefficient weight \(W>B\), with half-centers on the active sites, gives the exact floor \(W\ell/4\) and a gap at least \(W\) to every nonbinary auxiliary word. A search oracle may return a point and then verify its physical residue and cost; it need not test \(c\notin T\) beforehand. A value-only threshold oracle can make that test with an auxiliary-only affine query at the floor. Repetition reduces error, with every trial and calibration charged. For an arbitrary finite quotient, composition-series branches cost \(O(\log|C|)\); factoring its order is an additional quantum polynomial step if no factorization is supplied. The rank in (2) may grow with the input, and a same-field affine oracle is still an oracle.

## A common-floor obstruction for arbitrary invariant metrics

Let a proposed homogeneous construction have a source block, a tag block, and free auxiliary tracks \(O^k\), with positive definite quadratic form \(Q\). Assume multiplication by \(\eta\) simultaneously on the blocks preserves \(Q\). Denote the auxiliary coordinate vectors by \(e_j\).

At a fixed source and a fixed nonzero root tag, consider the entire binary cube
\[
                y_0+\sum_{a=1}^{\ell}\epsilon_a v_a,
       \qquad \epsilon_a\in\{0,1\},\quad
                       v_a=\eta^{s_a}e_{j_a}.                \tag{4}
\]
The active sites are distinct within each track. Suppose the metric gives all \(2^\ell\) vectors in (4) the same energy \(F\). These are metric values on the full cube; the hash can retain only a subset of its points.

Assume the homogeneous congruences have coefficients in \(O/P\), so every pure auxiliary vector in \(P O^k\), with source and tag zero, is admissible. More generally the following argument only needs the individual vectors named below to be admissible. If some nonzero \(\gamma\in P\) satisfies
\[
                           \gamma\bar\gamma=c>0
                  \quad\hbox{with }c\in\mathbb Q,           \tag{5}
\]
then **\(\ell\ge4c\) forces a nonzero pure auxiliary word of energy strictly less than \(F\)**.

Indeed, invariance and polarization make the adjoint of scalar multiplication by \(\gamma\) multiplication by \(\bar\gamma\). Hence
\[
                     Q(\gamma v)=cQ(v),\qquad
                     Q(\eta^{s_a}e_j)=Q(e_j).               \tag{6}
\]
Let \(\bar y=y_0+\tfrac12\sum_a v_a\), and let \(\ell_j\) count the active sites on track \(j\). Averaging independent binary bits cancels all mixed covariance terms, giving
\[
 F=Q(\bar y)+\frac14\sum_j\ell_j Q(e_j)
       >\frac{\ell}{4}\min_{j:\ell_j>0}Q(e_j).              \tag{7}
\]
The strict inequality holds because the mean retains its nonzero tag. In a least-energy occupied track \(j\), the admissible vector \(\gamma e_j\) has energy \(cQ(e_j)<F\). Equations (6) and (7) permit arbitrary cross-track and source/tag terms in \(Q\). They also permit any positive tag penalty. The argument does not require the common floor to be known numerically.

If the same common-floor property holds separately at every source word, one fixed least-energy auxiliary track supplies a cheaper competitor for every retained root-tag cube word. No retained root-tag cube representation of a source optimum can then be an ordinary homogeneous first minimum. This does not exclude a different tag or representation projecting to the same source word.

## An explicit degree-32 instance, uniform over all hashes

For every dyadic \(m\ge4\), the two primes over three are
\[
      P_\pm=(\gamma_\pm),\qquad
      \gamma_\pm=1\pm\sqrt{-2},\qquad
      \sqrt{-2}=\eta^{m/4}+\eta^{3m/4},\qquad
                       \gamma_\pm\bar\gamma_\pm=3.         \tag{8}
\]
The factors are coprime, their product is \((3)\), and \(\operatorname{ord}_{2m}(3)=m/2\). Their ideal norms are \(3^{m/2}\), so they are exactly the two prime ideals, with residue degree \(m/2\). The coefficient squared norm of each generator is three.

Take \(m=32\), \(q=3^{16}\). The affine construction uses \(d=2\), \(f_d=2\), sixteen active bits per full track, and
\[
                  \ell=\lfloor\log_2(3^{16}/4)\rfloor=23.
\]
Thus two auxiliary tracks suffice. Whichever prime over three is used, its generator from (8) lies in every mod-\(P\) auxiliary hash kernel. By (7), its energy in a least-energy occupied track is \(3Q(e_j)\), strictly below the common floor, which is greater than or equal to \(23Q(e_j)/4\). The sharp sufficient threshold in this argument is already \(\ell\ge12\), with strictness at equality supplied by the nonzero tag.

This is an exact algebraic certificate for every hash multiplier and offset, every source lattice, and every invariant positive metric satisfying the common-floor hypothesis. It involves no numerical search or assertion about a distribution of source classes.

## Coverage and remaining operation

The obstruction does not cover metrics that assign different energies to binary completions, constructions that retain only a selected subset before defining their floor, or extra integral constraints that remove \(\gamma e_j\). These changes need a new proof of retention, rejection, physical grade preservation, and total cost. The affine probability bound alone supplies none of those homogeneous guarantees.

The earlier [affine hash and homogeneous cost](../lee-local-density/AFFINE_HASH_AND_HOMOGENEOUS_COST.md) bounds many surviving differences of binary families at larger relative radii. Here a single known prime-ideal generator rules out the exact common floor itself and permits full invariant metric couplings. The independent audit checked the encoding, collision probability, calibration, and all-metric obstruction algebraically. No fresh instances or numerical experiments were run, and no published manuscript was changed. Unrestricted lower-field acquisition and exact SVP remain open.
