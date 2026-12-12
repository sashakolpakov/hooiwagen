# One-copy marked unimodular completion of a dyadic congruence ball

Fix \(C>0\), a dyadic modulus \(m_0\ge2\), and a number of readings \(q\). Let \(L\) be an integral unimodular lattice with a written isometry \(J\) satisfying \(J^n=-1\) for dyadic \(n\ge4\). It has rank \(r\) over \(R=\mathbb Z[X]/(X^n+1)\). Given an \(R\)-linear map \(F:L\to (R/m_0R)^q\), write \(T=\ker F\). In expected classical polynomial bit time construct an integral unimodular lattice \(Y\) of **the same conductor** and ring rank \(r+O_{C,m_0,q}(1)\), together with its marking and an explicit common ambient space. For all sufficiently large \(n\), with probability \(1-e^{-\Omega(n)}\), its entire physical ball satisfies
\[
        \{y\in Y:q_Y(y)\le Cn\}
           = \{(x,0):x\in T,\ q_L(x)\le Cn\}.                 \tag{1}
\]
Here and below the same symbol for a quadratic form on a vector means its squared length. There is exactly one copy of the source. In particular all original ties and both integer and normalized orbit counts survive unchanged. A single good auxiliary ideal works for all readings of these dimensions, including adaptively chosen ones. Given \(a\in L\), on the same event translating \(Y\) by \((a,0)\) gives the corresponding equality for \(a+T\), regardless of the size of the representative. The source intersection \(Y\cap(L_{\mathbb Q}\oplus0)=T\oplus0\) is exact on every draw.

The binary predecessor uses four copies and estimates the distance of a random code on ordinary coefficient bits. Here the large minimum of an independently sampled ideal gives a distance bound on the number of occupied ring coordinates. The original discriminant graph, applied as a finite matrix without extending the source field, supplies the required code. [Binary count with the original mark](BINARY_FIRST_SHELL_COUNTS_WITH_THE_ORIGINAL_CYCLOTOMIC_MARK.md) · [Scalar discriminant graph](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md)

## Padding and integral forms

Sample the canonical unitary ideal \(I=P/\bar P\) at a large odd split prime using the nearly uniform class sampler. Then \(I\bar I=R\), \(I=I^\#\) in the normalized coefficient trace metric, and \(I\) is locally the ordinary cubic module at two. For some absolute \(c>0\), all but an exponentially small proportion of the sampled classes have \(\mu(I)\ge cn\). This is an unverified event. A supplied ideal with that bound, the same local chart, and its actual basis gives the deterministic form of the result. Local identification of \(R/m^2R\) with \(I/m^2I\) for any dyadic \(m\) is explicit: multiply by an integer in \(P\) that is one modulo \(m^2\). It is in \(I\) and gives the standard Hermitian form modulo \(m^2\). [Class sampling, including bit bounds](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) · [Minimum in typical unitary classes](../../IDEAL_CLASS_MINIMUM.md)

Choose a fixed power of two \(m\) divisible by \(m_0\) with \(m^2c>C\), and scale the output of \(F\) by \(m/m_0\) to a map \(F_m\) modulo \(m\). This has exactly the same kernel. For smaller exceptional degrees with a fixed rank bound the intended original ball and any prescribed translate can be processed directly by fixed-dimensional methods; the sampling statement above is asymptotic.

The normalized trace pairing makes the power basis of \(R\) self-dual. Hence the rational invariant Gram on the source is the normalized trace of a Hermitian pairing whose values on \(L\) are in \(R\): its scalar coefficients are the integral pairings with the rotations. The pairing is perfect on the module since its ordinary Gram is unimodular. Use the Hermitian convention conjugate-linear in the first argument. The adjoint of \(F_m\) has free domain. Lift the images of its \(q\) generators to columns \(V\) in \(L\). They satisfy \(V^*x=F_m(x)\bmod m\). This uses the ordinary dual basis and mark, without a free basis for the original projective module.

## A split Gram factor modulo the square of the modulus

Set \(D=R/m^2R\). The scalar construction in the discriminant-graph proof gives a unit \(u\in D\) with \(u\bar u=-1\), including at two for \(n\ge4\). Construct a split-injective matrix \(M:D^q\to D^k\) whose standard Hermitian Gram is the reduction of the actual Gram \(V^*V\). One row supported on \(i,j\), with entries \(1,h_{ij}\), realizes each required upper off-diagonal entry. Subtract its Gram using actual integral lifts. Every remaining diagonal is an actual element of \(R^+\), and can be written \(a+w+\bar w\) for an integer \(a\) and \(w\in R\), by pairing conjugate coefficients in the signed power basis. The identity
\[
      (1+w)\overline{(1+w)} + (uw)\overline{uw}=1+w+\bar w\pmod{m^2}
\]
and at most \(m^2-1\) additional unit entries realize the remaining diagonal. Finally append stacked identity and \(u\)-identity rows: their Grams cancel, and the identity rows give a left inverse. The row count \(k\) is bounded in terms of \(q,m\). This use of actual Hermitian lifts avoids treating an arbitrary conjugation-fixed residue at two as an integral real lift.

## Shortening the scalar graph

Take \(D_0=\lfloor m^2C/c\rfloor\). Use the scalar graph construction with block threshold \(D_0+k+1\): as an ordinary matrix on \(t\) copies of \(D\), it gives an invertible \(f\) with \(f^* f=-1\), and every nonzero word in the systematic graph \(G=\{(x,fx)\}\) modulo \(m\) occupies more than \(D_0+k\) positions. Here \(t=O((1+D_0+k)^2)\) can be enlarged if needed. The underlying cyclic shift wraps by multiplication by the original \(X\), an isometry that commutes with every scalar. We use the resulting \(R\)-linear matrix and keep the original scalar mark on each coordinate. The Sidon-support proof works over \(R/mR\), including its nilpotents, because every uncancelled contribution is multiplied by a unit. The same unit identities hold before reduction over \(D\).

Select \(k\) systematic positions. Shorten the graph there by setting those symbols to zero and then deleting them. Denote the shortened column module by \(U\), with its remaining systematic generators, and write \(N=2t-k\). The full graph with the same positions deleted, denoted by \(G'\), is exactly \(U^\perp\). Indeed the shortened columns are self-orthogonal and pair to zero with every punctured graph column. The systematic columns of \(U\) are split independent, and all \(t\) punctured generator columns are split independent since the full invertible \(f\) half remains. Standard duality on the finite free ambient module now gives equality of the orders and hence equality of the two modules. This proof works over both \(D\) and \(R/mR\). Every nonzero word in \(U^\perp\bmod m\) has more than \(D_0\) occupied coordinates.

Use the sections of \(G'\) with deleted labels \(M\) and with zero on the other systematic positions as \(q\) additional columns \(S\). The punctured Gram of \(S\) equals \(-M^*M\) since the full graph was self-orthogonal. It pairs to zero with \(U\). The combined columns \((S,U)\) are split independent: recover all systematic messages using the unchanged \(f\) half and then apply the indicated left inverse of \(M\). These are identities modulo \(m^2\) and modulo \(m\).

## The neighbor and its actual ball

In the integral unimodular ambient \(P_0=L\perp I^N\), lift the following columns from their indicated residues to actual integral module columns:
\[
                   W=\begin{pmatrix} V&0\\ S&U\end{pmatrix}.
\]
The padding rows use the preceding local chart. Then \(W^*W=0\bmod m^2\), and its padding part is split injective modulo \(m\). Form
\[
             K_0=\{z\in P_0:W^*z=0\bmod m\},\qquad
             Y=K_0+m^{-1}\operatorname{im}_R W .
\]
All pairings are integral by the two congruences. For \(a=q+t-k\) columns, \([P_0:K_0]=|R/mR|^a\) by split independence and perfection of the pairing. A fractional message yields an integral word only if the message was zero modulo \(m\), in which case its contribution is in \(K_0\). Thus \([Y:K_0]=[P_0:K_0]\), \(Y\cap P_0=K_0\), and \(Y\) is unimodular. It is stable under the original mark. Taking rotations of the columns, integer normal forms, clearing \(m\), and restricting the original metric and marking produce its actual basis and Gram. With fixed constants the matrices have polynomial size and a fixed polynomial exponent on the original bit length.

A fractional word has nonzero padding numerators modulo \(m\), in \(G'\). More than \(D_0\) padding positions are nonzero, each of squared energy at least \(\mu(I)/m^2\). An integral word satisfies the dummy equations, so its padding residues are in \(U^\perp\). If nonzero they also occupy more than \(D_0\) positions. Remaining nonzero padding in \(mI^N\) costs at least \(m^2\mu(I)>Cn\). Thus every word through the closed cap has zero padding. With zero padding, split independence already forces integrality at every height; the equations on the source are exactly \(F_m(x)=0\). Conversely these source points belong to \(K_0\). Translating in a source direction changes none of the padding arguments. This proves (1) and the asserted primitive pure-source intersection.

For \(B=\mu(L)\le rn\) a nonzero point of the kernel through \(B\) is an original minimum. For a written target residue with an actual lift, the translated version counts its original minimum words directly at that grade. It also applies to a lifted binary digit of a homogeneously tagged source. This construction pays for forming the reference and for protecting the original ball at the same conductor. Computing a nonzero coefficient at the first grade or selecting an occupied affine address on a general input still requires a forward algorithm.

## A short exact check

At \(n=4\) use \(L=R^2\), the cubic metric, \(F(x,y)=y\bmod2R\), \(m=2\), \(I=R\), and cutoff one. A small alternative distance matrix uses the extended binary Golay code: take the twelve shifts of the polynomial with support \(0,1,5,6,7,9,11\) at length 23 and append the parity bit. Reducing its first twelve columns to systematic form and enumerating all 4,095 nonzero messages gave distance eight. Write the graph on column messages as \((z,Az)\). The diagonal of \(E=(A^tA+1)/2\bmod2\) is zero. For its strictly upper triangle \(E_+\), the lift \(f=A+2(AE_+\bmod2)\) satisfies \(f^tf=-1\bmod4\), as also checked entrywise. Use one deleted position and \(M=(1)\). The punctured distance is at least seven after extending scalars to \(R/2R\), since each power-basis coefficient separately is a binary codeword. This exceeds the required threshold four. On one physical coefficient, HNF and exact PARI/GP enumeration gave a rank-25 integral Gram of determinant one with two unit words. The four orthogonal coefficient copies give the marked rank-100 lattice with eight unit words, exactly the signed original coordinate roots on the first track.
