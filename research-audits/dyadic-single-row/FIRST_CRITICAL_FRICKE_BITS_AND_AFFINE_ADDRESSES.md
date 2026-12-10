# Three bits and the first critical affine addresses of a prescribed shell

Alexander Kolpakov

Let \(I\bar I=R=\mathbb Z[\zeta_{2n}]\) with the ordinary squared coefficient norm \(q_0\), \(Jx=\zeta_{2n}x\), and \(\pi=1-\zeta_{2n}\). Assume \(n\ge16\) is dyadic. Put \(h=n/4\), \(a=n/8\), and \(r=a/2=n/16\). A positive physical grade \(am\), with \(m\) odd, appears at exponent \(rm\) in a theta series using half the physical grade.

## Three determined bits below the critical index

Suppose \(N\subseteq I\) has index \(2^d\), both \(N\) and \(N^\dagger=(1+i)N^\#\) are even integral, and \(J^u N=N\) for \(u\mid 2n\). Here \(i=J^{n/2}\), and the dual uses the original coefficient pairing. Write \(t=2n/u\) and \(c_N(m)=\#\{x\in N:q_0(x)=am\}/t\). The action of \(J^u\) is free on nonzero vectors in either lattice. Then
\[
 d\le h-3 \quad\Longrightarrow\quad c_N(m)\equiv-u\,\sigma_3(m)\pmod8 .
\]
In particular \(\pi^{h-3}I\) contains at least seven distinct full signed-root orbits at grade \(a\). The same assertion about normalized counts applies to non-ideal cuts satisfying the tests, with their specified subgroup order \(t\). Integral Gram matrices and lattice normal forms verify the hypotheses in polynomial input-bit time. At \(m=1\) the three bits need no counting oracle.

Use the integral triangular level-two basis \(F^{a-j}B^j\), \(0\le j\le a\), where \(S(z)=\sum_{l\ge1}\sigma_3(l)z^l\),
\[
 F=1-16S(z)+256S(z^2),\qquad B=S(z)-S(z^2).
\]
The determinant of \(N\) is square. Its theta and that of \(N^\dagger\) have trivial character, with level dividing two. Write \(A_j(N)\) for the coefficients in this basis. Poisson summation and the normalized Fricke swap \(F\leftrightarrow64B\) give
\[
 64^{a-2j}A_j(N)=2^{h-d}A_{a-j}(N^\dagger).
\]
Since \((F^a-1)/(2n)\) is integral, the free subgroup action and triangularity give \(t\mid A_j\) for \(j>0\) on both lattices. [Level-two basis, Fricke normalization and ideal indices](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md#a-known-residue-for-some-words-of-the-prescribed-grade)

Every nonvanishing coefficient of \(B^j\bmod8\), \(j>0\), has index of valuation \(v_2(j)\). Indeed at \(2^b l\) for \(l\) odd the coefficient of \(B\) equals \(8^b\sigma_3(l)\). If \(l\equiv3\bmod4\), a prime \(3\bmod4\) occurs to odd exponent, so \(4\mid\sigma_3(l)\). Thus \(B\) has only odd indices modulo eight. Every contribution to \(B^2\) at \(0\bmod4\) from two odd indices pairs distinct factors, one \(3\bmod4\), giving a multiple of eight. For \(b\ge2\), let \(\delta(z)=\sum_{l>0,\ l\ {\rm odd}}z^{l^2}\). Since \(B\equiv\delta\bmod2\), Frobenius and the fact that fourth powers lift a congruence modulo two to one modulo eight give
\[
 B^{2^b}\equiv\delta(z^{2^{b-2}})^4\pmod8 .
\]
Four odd squares sum to \(4\bmod8\). Raising any of the indicated series to an odd power preserves exact valuation in its support. This argument does not give the same support modulo sixteen. For example \([z^{16}]B^8\equiv[z^{16}]\delta^8=8\bmod16\).

Modulo eight, \(F^{a-j}\equiv1\), so among the nonconstant basis terms only \(j=r\) contributes to the normalized half-grade \(rm\). The positive coefficients of \((F^a-1)/t\) reduce to \(-uS(z)\bmod8\). Indeed the linear term contributes \(-uS(z)+16uS(z^2)\); the binomial terms of order \(l\ge2\) have valuation at least \(4l-4-v_2(l)+v_2(u)\ge3\). Now \(\sigma_3(rm)\equiv\sigma_3(m)\bmod8\). At the central index \(j=r\), Fricke gives \(A_r(N)/t=2^{h-d}A_r(N^\dagger)/t\). This kills the remaining term when \(d\le h-3\). More generally for \(d\le h\),
\[
 c_N(m)+u\sigma_3(m)\equiv
 2^{h-d}\bigl(c_{N^\dagger}(m)+u\sigma_3(m)\bigr)\pmod8 .
\]
In particular at the critical index \(d=h\) the two normalized counts agree modulo eight.

## Every affine address one digit past the critical depth

Let \(\Lambda=\pi^{h+1}I\), \(V=\pi^{h-1}I\), and let \(\varepsilon\) be the full signed-root orbit parity at grade \(a\) in \(V\setminus\pi^h I\). For a residue \(s+\Lambda\) of valuation \(1\le v<h\), put \(u=2^{\lceil\log_2(h+1-v)\rceil}\), \(t=2n/u\). The physical number of words at grade \(a\) in this residue, divided by \(t\), has parity
\[
 \boldsymbol1_{\{u=h+1-v\}}\,\varepsilon .
\]
Thus either \(\pi^h I\) has odd full-orbit count at grade \(a\), or **every** valuation-one address modulo \(\Lambda\) has odd stabilizer-normalized count there. The latter case occupies \(2^{h-1}/h\) distinct address orbits. These alternatives are mutually exclusive since the full-orbit count on \(V\) is odd. [Earlier depth cutoff and stabilizer order](BINARY_PRECISION_ON_THE_FIRST_DYADIC_LAYER.md#the-sharper-cutoff-before-half-depth)

Indeed \(u\) is the address orbit length since \(v_\pi(1-J^j)=2^{v_2(j)}\) for \(0<j<2n\). The lattice \(T=\Lambda+\mathbb Zs\) is the disjoint union of the zero and named addresses and has index \(2^h\) in \(I\). Its scaled dual \(T^\dagger\) has index two in \((1+i)\Lambda^\#=V\). Both lattices are even, as \(T\subset\pi I\) and \(T^\dagger\subset V\). The subgroup generated by \(J^u\) preserves both. By the critical-index reciprocity, their grade counts divided by \(t\) agree modulo two. The zero address contributes an even number after this division, since \(\Lambda\) carries the full group and \(u\ge2\).

For \(y\in V\) one has \(y\in T^\dagger\) precisely when \(\langle y,(1+i)s\rangle\) is even. Sum this hyperplane indicator over the \(u\) cosets of \(\langle J^u\rangle\) in a full orbit. Modulo two the constant \(u\) disappears, leaving \(\langle y,z\rangle\bmod2\), where
\[
 z=(1+i)s\sum_{j=0}^{u-1}J^{-j},\qquad
 v_\pi(z)=n/2+v+u-1 .
\]
The sum valuation \(u-1\) follows from the geometric progression. The vector \(z\) belongs to \(I\); the parity functional on \(V\) vanishes exactly for \(z\in2V^\#\), whose dyadic valuation threshold is \(n-h+1\). At valuation \(n-h\) it annihilates \(\pi^h I\) and is the unique nonzero functional on \(V/\pi^h I\). All these ideal tests agree away from the dyadic place because \(I=I^\#\). The lower valuation \(n-h\) occurs precisely when \(u=h+1-v\), proving the formula. Each full orbit meeting the named residue contributes exactly its stabilizer order \(t\) words to that residue.

For a finite check on \(I=R\), in degrees 16 and 32 the total grade-\(a\) counts are respectively \(480\) and \(575{,}424\). The full-orbit counts on \(V,\pi^h I\) are respectively \((3,3)\) and \((255,255)\). Direct counting verifies all 14 and 254 eligible nonzero addresses. One can reproduce the counts by choosing \(a\) distinct coefficient sites with values \(\pm1\) and, when \(a=4\), also taking the \(2n\) vectors with a single coefficient \(\pm2\). Reduce each support polynomial modulo \((1-X)^{h+1}\) over \(\mathbb F_2\). In degree 32 the full-orbit counts for \(\pi^d R\), \(1\le d\le5\), are \(8991,4511,2271,1247,639\), all seven modulo eight. The two formulas determine the stated parities and the disjunction on every canonical input. They leave the individual bit \(\varepsilon\) and a word on that shell to be acquired.
