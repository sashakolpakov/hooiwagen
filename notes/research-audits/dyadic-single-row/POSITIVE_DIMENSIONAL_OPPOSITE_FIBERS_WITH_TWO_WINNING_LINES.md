# A positive-dimensional opposite fiber with two winning field lines

A rank-four split check can have a positive-dimensional parameter fiber at its native place whose opposite image spans a computable projective line. Two opposite-place equations recover the original plane containing every shortest word. There are checks of normalized squared minimum \(n^{1/2-o(1)}\) on which the shortest words span that plane and occupy two distinct directions even after projection onto **any** two native lanes. The parameter-fiber question arose in the dialogue with Trace. The construction uses the two-site determinant bound, doubled-conductor packing and the public unary Fourier model. [Local hyperplanes](LOCAL_HYPERPLANES_AND_HERMITIAN_ISOTROPY_ON_THE_SMALLER_DUAL.md) · [Signed packing](SIGNED_RESIDUE_SYMMETRIES_OF_A_SINGLE_SPLIT_CHECK.md) · [Exact unary model and priced acquisition](CERTIFYING_A_RECIPROCAL_RATIO_ON_THE_SMALLER_PRIME_DUAL.md#a-public-model-for-the-unary-tests)

## A row readout without enumerating its parameters

Let \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb QR\), \(E=K^+\), for dyadic \(n\ge2\). Let \(Q=(q,\zeta_{2n}-a)\) be a degree-one split prime of odd norm \(q\), \(D=\bar Q\), and \(X\) the coefficient dual of the native primal check. Normalize the first row entry to one and write the others as \(\kappa,c_3,c_4\). At \(D\) the normalized polar direction of \(X\) is this row; at \(Q\) its words are integral. For every nonzero word of squared norm below one, each active lane has valuation \(-1\) at \(D\) and is a unit at \(Q\). These claims follow from the dual generator and the norm-one fractional ideal \(QD^{-1}\). [Orientation of native and opposite sites](RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md#one-ratio-modulo-the-smaller-prime-suffices-for-a-rank-reduction)

Consider the projective parameter map
\[
       (1,w,U+Vw,-V+Uw),\qquad w=t_0+i t_1,\qquad U,V,t_0,t_1\in E .
\]
Use locally integral parameter values at the two sites. For an eligible ratio \(w=x_2/x_1\) that is a unit at both, its real and imaginary parts are integral there, since \(2i\) is a unit. If \(1+\kappa^2\ne0\), the native row determines residues
\[
        u_0=(c_3+\kappa c_4)/(1+\kappa^2),\qquad
        v_0=(\kappa c_3-c_4)/(1+\kappa^2)
\]
of the two real parameters. The remaining native equation \(t_0+i(D)t_1=\kappa\) leaves every \(t_1\in\mathbb F_q\) possible. All real parameters retain their residues at \(Q\), whereas \(i(Q)=-i(D)\). The opposite image in this affine chart is therefore exactly
\[
         (1,z,u_0+v_0z,-v_0+u_0z),\qquad z\in\mathbb F_q .
\]
Its span has vector dimension two and is independent of a choice of \(t_1\). In particular, the public trial is just \(x_3(Q)=u_0x_1(Q)+v_0x_2(Q)\), \(x_4(Q)=-v_0x_1(Q)+u_0x_2(Q)\). Either single row supplies a rank reduction. With both rows every three-by-three field minor of three vectors in the constrained lattice belongs to \(QD^{-1}\): its native reductions have one polar direction and its opposite reductions span at most two dimensions.

Take a rational squared cap \(H_0\) between \(4nq^{-1/(2n)}\) and twice this quantity. Minkowski covers the unweighted source minimum. Use HNF to impose the two equations and \(3/4\)-LLL in ordinary dimension \(4n\), retaining the prefix through the last squared Gram–Schmidt length at most \(H_0\). All eligible members of the constrained lattice lie in its span. If \(2^{4n}H_0<1\), or the actual retained squared lengths are all below one, Hadamard and AM–GM force every such three-by-three minor to vanish on the prefix. Its \(K\)-span has dimension at most two. These operations and the empty-prefix case have deterministic polynomial bit cost. For an arbitrary feasible parametric minimum the procedure is a rank-two section reduction and still needs a solver on the section.

## An original-cost certificate for a whole plane

Test \(\kappa^2=a\) and that \(\kappa\) has order \(4n\). Require a prefix of field rank two whose projection onto the first two lanes has rank two. Read the two exact remaining rows from it and require them to be \((A/B,C/B),(-C/B,A/B)\) for rational integers with \(B>0\), \(\gcd(B,A^2+C^2)=1\), \(q\nmid B\), and the indicated native residues. A common denominator is computed by exact linear algebra. Set \(T=B^2+A^2+C^2\). Define \(Y\) to be the dual of the two-lane check \((1,\kappa)\) at \(Q\), with squared coefficient metric.

The map
\[
    M(u,v)=(Bu,Bv,Au+Cv,-Cu+Av),\qquad q_0(M(u,v))=Tq_0(u,v)
\]
sends \(Y\) into \(X\). For every \(x\in X\), the two differences \(Bx_3-Ax_1-Cx_2,\ Bx_4+Cx_1-Ax_2\) are integral by their vanishing native polar parts. Each has squared grade at most \(Tq_0(x)\). Compute \(\mu(Y)\) and its first shell by the priced test below. If
\[
                              T^2\mu(Y)<1,                              \tag{1}
\]
then every competitor through \(T\mu(Y)\) has both differences zero. At primes dividing \(B\) the first two coordinates are integral because \(q\nmid B\); the matrix with rows \((A,C),(-C,A)\) is invertible modulo \(B\) by the gcd test. Hence \(x_1/B,x_2/B\in D^{-1}\). Their native coupling is exactly that of \(Y\). This proves \(\mu(X)=T\mu(Y)\) and
\[
                             \operatorname{Min}(X)=M\operatorname{Min}(Y).
\]
The strict test accounts for every original tie. With an active \(c\), the first constant coordinate gives the nonzero cube label by multiplication by \(q\). For smaller checks used in a certified physical compilation the resulting shell is repriced in the recovered physical metric under its stated gap. [Physical readout](RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md#a-nonzero-smaller-label-for-every-minimum)

For the unary test use \(K'=\mathbb Q(\theta)\), \(\theta=\zeta_{4n}\), \(\theta^2=\zeta_{2n}\), and \(Q'=(q,\theta-\kappa)\), \(D'=\bar Q'\). Writing a \(K'\)-word as \(u+\theta v\) interleaves its even and odd power coefficients, preserving ordinary length. Evaluating at \(Q'\) gives the primal row \((1,\kappa)\) above \(Q\). Taking coefficient duals identifies \(Y=(D')^{-1}\), including its native row orientation. Apply unit-index shape recovery on \(Y\) using the publicly regenerated positive Fourier model \((R',\alpha)\) of degree \(2n\). Check \(Y=gR'\) and require the spread of \(|g|^2/\alpha\) to be strictly below \(1+1/(d_\alpha\mu_\alpha)\), where \(d_\alpha\) clears the rational model Gram. Its exact grade gap and complete signed-root shell give \(\mu(Y)=q_0(g)\) and all \(4n\) signed rotations of \(g\). An unresolved unary trial or a failed check yields no certificate on that row. A fixed ordering suffices for the family; all \(4!\) possible lane orderings can be tried at the same polynomial bit cost. The local maps, lower field and unary ideal are reconstructed from the written \(q,a,c\). [Unit-index shape recovery](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md)

## Growing normalized grade and distinct opposite directions

Use the Fourier model with \(H=\mu_\alpha/\operatorname{GM}(\alpha)=(2n)^{1-o(1)}\). Narrowly sample a principal \(D'=(d)\) in \(K'\) with squared shape \(\alpha^{-1}\) and take \(Q'=\bar D'\). Its norm \(q\) is a completely split rational prime, and \(\kappa=\theta(Q')\), \(a=\kappa^2\). Choose the public sampler precision within the unary shape and grade-gap tolerances and with a factor-two bound on the normalized shape. Then
\[
              \tfrac12 Hq^{-1/n}\le\mu(Y)\le2Hq^{-1/n}.
\]
Choose \(B\) the largest power of two at most \(q^{1/(4n)}/(8H^{1/4})\), \(A=B+1,\ C=B-2\), and make \(q\) tall enough for \(B\ge4\), the LLL guard, and \((2(A+C))^{2n}<q\). Set \(c_3=(A+C\kappa)/B,\ c_4=(-C+A\kappa)/B\) in the prime field. The choices have polynomial written height and \(\gcd(B,A^2+C^2)=1\). Since \(2B^2\le T<4B^2\), (1) holds with room to spare and
\[
               \mu(X)q^{1/(2n)}=T\mu(Y)q^{1/(2n)}=\Theta(\sqrt H).
\]
The preimage over \(Y\) also shows, independently of computing the prefix, that true winners satisfy both local equations. The prime sampler has expected polynomial bit cost and the subsequent fixed-rank verification is deterministic polynomial time. The row has four distinct active signed lane cosets. Indeed \(B,B\theta,A+C\theta,-C+A\theta\) are nonzero and no two differ by a power of \(\zeta_{2n}\) up to sign. Even powers of \(\theta\) preserve coefficient parity and \(A,C\) have distinct magnitudes. Norms rule out a new equality at \(Q'\), by the stated bound \((2(A+C))^{2n}<q\). [Unconditional narrow prime sampling](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

In the two-lane coordinates multiplication by \(\theta\) takes \((u,v)\) to \((\zeta_{2n}v,u)\). It has characteristic polynomial \(Z^2-\zeta_{2n}\), irreducible over \(K\). A shortest \(y\in Y\) and \(\theta y\) consequently give \(K\)-independent shortest words after applying \(M\), so the recovered prefix has field rank exactly two and gives the entire graph. At every prime \(S\ne D\) over \(q\) these two words have distinct projective directions: proportionality would put all their two-by-two field minors in \(SD^{-1}\), and their subunit lengths would force all the minors to vanish. Every pair of the four rows of \(M\) has nonzero minor modulo \(q\), by \(q>T\) and \(A,B,C\ne0\). Thus the directions remain distinct in **each native pair**. The \(4n\) ties split into precisely two projective directions at each \(S\), since even powers of \(\theta\) are scalar rotations in \(K\). The parameter fiber has \(q\) potential opposite values; these are possibilities in the parameter equations, not a count of actual winning directions. A single prescribed point, or a single ratio on one native pair, cannot cover the full shell. Direct rational reconstruction of the planted \(A/B,C/B\) is an alternative on this family. The plane acquisition itself uses neither rational-height enumeration nor a named winning projective point.

## Gaussian check

Take \(n=2\), \(m=1038\), \(q=m^4+1=1160885573137\), \(\kappa=m^{-1}\bmod q\), \(a=\kappa^2\), and \((B,A,C)=(4,5,2)\). The public row is \((1,1159767186265,870104986418,579044802978)\). An exhibited word justifies the sharper squared cap \(1/1024\) in this computation. Its two opposite equations give an ordinary rank-four LLL prefix. Exact enumeration in the original eight-dimensional lattice gives squared minimum \(48485025/q\) and eight shortest words, all recovered in this plane. On each of the six pairs of native lanes, the projected shortest words span ordinary rank four. [Exact rank-four replay](../../../code/research-audits/dyadic-single-row/check_smaller_dual_parameter_plane.py)

Trace separately checked \(m=2058\), \(q=17938308212497\), and \((B,A,C)=(16,17,14)\). Here the public squared cap \(8/m\) satisfies \(2^8(8/m)<1\), and the squared minimum is \(3138405465/q\) with eight ties.
