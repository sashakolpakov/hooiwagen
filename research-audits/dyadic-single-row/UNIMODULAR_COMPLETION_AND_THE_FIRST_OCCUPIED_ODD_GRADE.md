# An exact low-ball completion and one odd-grade decision

Let \(X\) be a positive integral unimodular lattice of rank \(n\). In an integral basis let \(G\) be its Gram matrix, \(p\) an odd prime, \(F\in\mathbb F_p^{s\times n}\) a full-row-rank matrix, \(T=\{x\in X:Fx=0\bmod p\}\), and \(B\ge1\) an integer. Remove dependent input rows by elimination.

A deterministic construction gives an odd positive integral unimodular lattice \(Y\) in \(X_{\mathbb Q}\perp\mathbb Q^m\) whose **closed ball through squared grade \(B\)** equals that in \(T\perp p\mathbb Z^m\). The integer \(m\) is even. The ordinary theta coefficients of \(Y\) and \(T\) agree modulo four through \(B\). If \(p^2>B\), projection onto \(X\) gives a literal grade-preserving bijection of the two balls in \(Y\) and \(T\).

The time and output size are polynomial in \(n,p,B\) and the original written bit length, with absolute exponents. At fixed \(p\) the construction uses \(m=O((B+s+1)\log(2+B+s))\). It uses both a code and a dual-code distance to exclude fractional and integral words, as in [the earlier binary marked check](BINARY_FIRST_SHELL_COUNTS_WITH_THE_ORIGINAL_CYCLOTOMIC_MARK.md). Over an odd prime a self-orthogonal Reed–Solomon code implements both tests deterministically with one source copy. This result concerns ordinary lattices.

## The two distance bounds

Choose the least positive even \(k\) with \(Q=p^k\ge8(p^2B+s+2)\), put \(d=\lfloor Q/4\rfloor\) and \(m=kQ\). In \(\mathbb F_Q^Q\), take the evaluations at every field element of the polynomials of degree less than \(d\). Denote this code by \(U_Q\). The sum of the \(j\)-th powers over the field is zero for \(0\le j<Q-1\), including \(j=0\) in characteristic \(p\). Products of two evaluation polynomials have degree below \(Q-1\), so \(U_Q\subseteq U_Q^\perp\) under the field dot product. A word of the dual supported on \(l\le d\) distinct positions satisfies an invertible Vandermonde system on pairing it with the first \(l\) powers. Every nonzero dual word therefore has Hamming weight at least \(d+1\).

Choose \(\lambda\in\mathbb F_Q^\times\) and a basis of \(\mathbb F_Q/\mathbb F_p\) in which \(\operatorname{Tr}(\lambda xy)\) has identity Gram. The trace pairing is nonsingular. Varying \(\lambda\) multiplies its determinant by \(\operatorname{N}(\lambda)\), and the finite-field norm is onto. Choose square determinant and diagonalize. Scale every square diagonal entry individually. Nonsquares occur in pairs, and each such pair reduces by scaling to \(\nu I_2\). Use \((a,b),(-b,a)\) with \(a^2+b^2=\nu^{-1}\) to give two orthonormal vectors. A solution exists since the squares and the prescribed value minus a square each have \((p+1)/2\) elements. Finite enumeration makes the choices deterministic.

Expand all symbols in this basis. The resulting \(U\subseteq\mathbb F_p^m\) has dimension \(h=kd\) and is self-orthogonal. Trace orthogonality persists after multiplying any \(u\in U_Q\) by any scalar of \(\mathbb F_Q\). Perfection of trace therefore identifies the base-field dual with the expansion of \(U_Q^\perp\). A nonzero field symbol gives at least one nonzero base coordinate, whence

\[
                    \operatorname{dist}(U^\perp)\ge d+1>p^2 B .
\]

## The integer lattice

Put \(F^*=G^{-1}F^t\bmod p\) and \(A=FG^{-1}F^t\bmod p\). The symmetric space \(U^\perp/U\) is nondegenerate of dimension \(m-2h\ge2s+2\). Find \(s\) hyperbolic pairs \(e_i,f_i\), with \((e_i,f_j)=\delta_{ij}\) and the two separate frames totally isotropic. To find an isotropic vector in a nonsingular ternary subspace, diagonalize, set the last coordinate to one and solve for the first two. The two required sets, a scaled set of squares and a translate of another, each have \((p+1)/2\) elements and intersect. Pair an isotropic \(e\ne0\) with \(f\) of pairing one and replace \(f\) by \(f-(f,f)e/2\). Iterate on the perpendicular. All searches cost polynomial time in the numerical \(p\).

Let \(U_0\) be an \(m\times h\) basis matrix of \(U\). For \(C_s\), choose columns representing \(e_i-\frac12\sum_j A_{ji}f_j\) in \(U^\perp\). Then \(C=(C_s\ U_0)\) has independent columns, image inside \(U^\perp\), and Gram \(\operatorname{diag}(-A,0_h)\). Both \(\operatorname{im}C\) and \(\ker U_0^t=U^\perp\) have the distance bound above on every nonzero word.

In the ambient \(P=X\perp\mathbb Z^m\), let \(G_P=\operatorname{diag}(G,I_m)\). The injective finite matrix \(\overline W\) has zero Gram modulo \(p\) by the definition of \(A\) and \(C_s\).

\[
        \overline W=\begin{pmatrix}F^*&0\\ C_s&U_0\end{pmatrix},
        \qquad \overline W^tG_P\overline W=0\bmod p .
\]

Choose an integral lift \(W_0\) and put \(\Gamma=W_0^tG_PW_0/p\), an integral symmetric matrix. Solve

\[
            W_0^tG_P\,\Delta=-\Gamma/2\bmod p,\qquad W=W_0+p\Delta .
\]

The first system has full row rank since \(P\) is unimodular and \(\overline W\) has independent columns. Expansion gives \(W^tG_PW=0\bmod p^2\). For \(r=s+h\), set

\[
      K=\{v\in P:W_0^tG_P v=0\bmod p\},\qquad
      Y=K+p^{-1}W\mathbb Z^r .
\]

All pairings of these generators are integral. The index \([P:K]\) is \(p^r\). A vector \(Wb/p\) belongs to \(P\) only if \(p\mid b\) coordinatewise, by independence modulo \(p\), and in that case it belongs to \(K\). Hence \(Y\cap P=K\), \([Y:K]=p^r\), and \(Y\) is unimodular. It is odd because \(p\) times each cubic coordinate vector lies in \(K\). Compute a basis \(K_0\) by integral normal form, take a column Hermite basis of \((pK_0\ W)\), and divide it by \(p\) to obtain a basis of \(Y\). Its Gram in \(G_P\) is the output.

For a fractional word of \(Y\), the auxiliary numerators modulo \(p\) equal \(C b\ne0\) for a nonzero message. Each nonzero coordinate costs at least \(p^{-2}\), hence its grade exceeds \(B\). For an integral word \((x,z)\in K\) the equations are

\[
              Fx+C_s^t z=0,\qquad U_0^t z=0\pmod p.
\]

If \(z\bmod p\ne0\), its Hamming weight exceeds \(p^2B\). Thus at grade through \(B\) one has \(z\in p\mathbb Z^m\) and \(x\in T\). Conversely every vector of \(T\perp p\mathbb Z^m\) belongs to \(K\). Actual nonzero integer dummy words in \(p\mathbb Z^m\) can occur for \(p^2\le B\). Their theta factor is \((1+2\sum_{a>0}q^{p^2a^2})^m\equiv1\bmod4\) since \(m\) is even. At integer precision their known series, with constant coefficient one, can be divided out.

The numerical field order satisfies \(Q<8p^2(p^2B+s+2)\). Construct the finite field by searching the at most \(Q\) monic degree-\(k\) polynomials with Frobenius irreducibility tests. All finite-field scans have polynomial numerical cost. The matrices in the finite linear algebra and HNF have dimensions polynomial in \(n,p,B\), with entry bit lengths polynomial in those parameters and the starting input. This accounts for every failure in the finite searches and uses no enumeration of the discriminant group.

## One odd coefficient of a Boolean circuit

Start with a Boolean AND/NOT circuit and require its output to be true. Introduce signed Boolean variables for its input and wire bits, and the gate auxiliaries below. For a nonzero common sponsor residue \(t\), a signed Boolean takes values in \(\{0,t\}\bmod p\). A NOT gate has equation \(y+x=t\). For \(c=a\wedge b\) introduce two variables \(d',e'\) and impose

\[
                a+b=2c+d',\qquad e'=t-c-d'\pmod p .
\]

After dividing by \(t\), the second equation excludes \(c=d'=1\). The first then distinguishes the three integer sums \(0,1,2\) at every odd prime, determining \(c,d'\) uniquely. The second determines \(e'\) uniquely. Set the output equal to \(t\). Each satisfying Boolean assignment has exactly one extension to these auxiliary bits. Append a variable fixed to zero if needed to make the number \(N\) of all bit variables odd.

Use integer coordinates \(y_i,z_i\) for each bit and two integer sponsor coordinates \(t_1,t_2\). Impose

\[
             t_1=t_2=t,\qquad y_i+z_i=t\pmod p .
\]

Use only \(y_i,t_1\) in the circuit equations above. All constraints are homogeneous and linear modulo \(p\). Their common kernel is a lattice \(T\) of the preceding type in the ordinary cube of rank \(2N+2\). Let \(G_*=N+2\) and let \(Z\) be the number of satisfying assignments. A word with \(t\ne0\bmod p\) costs at least one in each coordinate pair and each sponsor coordinate. Equality at the odd grade \(G_*\) requires \(t_1=t_2=\pm1\) as actual integers and the \(i\)-th pair to be \((t_1,0)\) or \((0,t_1)\). There are exactly \(2Z\) such words. None occur below \(G_*\).

For fixed \(p=3\), the zero sponsor residue needs its own counting argument. The sponsors in this sector split off as \((3\mathbb Z)^2\), whose theta is one modulo four. On the data, the commuting involutions \((y_i,z_i)\mapsto(-z_i,-y_i)\) preserve every equation since \(-z_i=y_i\bmod3\). Count antipodal pairs at a positive grade under their finite \(2\)-group. For a fixed pair with two or more occupied coordinate pairs, the involution on any one leaves another occupied pair in place, so its sign must be positive. Thus \(y_i=-z_i\) on all occupied pairs. A fixed pair with only one occupied pair has \(y_i=z_i\) or \(y_i=-z_i\). Every such fixed pair has even grade. The other orbits of antipodal pairs have even cardinality. Thus every odd coefficient of the zero sponsor sector vanishes modulo four. With \(B=G_*\) the completed lattice satisfies

\[
        r_Y(G_*)\equiv2Z\pmod4,\qquad
        r_Y(j)\equiv0\pmod4\quad(0<j<G_*,\ j\ {\rm odd}).
\]

In particular, deciding whether this one coefficient is two modulo four is \(\oplus\mathrm P\)-hard under a deterministic polynomial-time many-one reduction from Boolean circuit parity. At fixed \(p=3\) the lower vanishing here concerns coefficients modulo four. The actual lattice contains \(3\) times each original coordinate vector.

For actual emptiness choose an odd prime \(p>4\sqrt{G_*}\) of numerical size \(O(\sqrt{G_*}+1)\) by Bertrand's postulate and trial primality testing. Throughout the closed ball, a zero sponsor residue makes both sponsors literally zero. Also \(|y_i+z_i|\le\sqrt{2G_*}<p\), so \(y_i+z_i=0\) as an integer and the grade is even. Since \(p^2>G_*\), the auxiliary \(p\mathbb Z^m\) contributes only zero. Hence there are **no actual odd words** of grades \(0<j<G_*\), and \(r_Y(G_*)=2Z\) as an integer. The lattice \(Y\) has an odd word, for example a cubic \(p e_i\). Its least odd norm is \(G_*\) in the YES case and greater in the NO case.

This is deterministic NP-hardness of deciding the least odd grade on ordinary integral unimodular lattices under the genuine promise that no lower odd grade is occupied. The target count at \(G_*\) is parsimonious up to its two signs. The ranks grow, and this proof establishes no analogous hardness for ordinary shortest-vector search or for fixed cyclotomic ring rank.

## A finite check

Take the five bits \(a,b,c,d',e'\) for one AND gate and require \(c=t\). There is one satisfying assignment. Adding \(a=0\) produces the NO case. Here \(N=5\) and \(G_*=7\). Direct enumeration of the integer congruence kernels gives the following raw counts, starting at grade zero.

| Prime | Circuit | Counts through grade seven |
|---|---|---|
| \(3\) | YES | \(1,0,0,0,2,0,4,10\) |
| \(3\) | NO | \(1,0,0,0,0,0,2,0\) |
| \(11\) | YES | \(1,0,0,0,2,0,4,2\) |
| \(11\) | NO | \(1,0,0,0,0,0,2,0\) |

For the replay enumerate \(t_1,t_2\in[-2,2]\) of joint cost at most seven with equal residues. Then enumerate the five coordinate pairs from \([-2,2]^2\) satisfying their sum constraints while pruning partial grade above seven. Test the three gate/output equations on the completed first coordinates and additionally \(a=0\) in the NO case. The extra eight ternary YES words at grade seven illustrate the distinction between the fixed-prime congruence and the true integer count for \(p=11\).
