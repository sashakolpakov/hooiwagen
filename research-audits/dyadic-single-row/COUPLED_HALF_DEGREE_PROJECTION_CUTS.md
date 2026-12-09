# Integral and rational coupled cuts of a two-track graph

Alexander Kolpakov

There is a dyadic two-track graph on which **every** scalar combination of the two arms, even after separate integral half-field isometries chosen from the input, puts exponentially many distinct field lines strictly ahead of every winning projection. A single rational isometry sends a winning projection to coefficient grade 18, independently of the modulus. Its acquisition takes a constant menu and \(n^{O(18)}\) half-degree homogeneous SVP calls. This compares two ways of acquiring a direction for the section search. [Projected directions](PROJECTED_DIRECTIONS_HALF_DEGREE.md) · [Earlier projected-grade tests](../../ACQUISITION_PROJECTED_GRADES.md)

## A systematic graph with known first shell

Write \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge4\) dyadic, \(m=n/2\), \(Y=X^2\), \(O=\mathbb Z[Y]\) and \(E=\mathbb Q(Y)\). The ordinary coefficient metric identifies \(R=O\oplus XO\) isometrically with \(O^2\). Take any positive odd multiple \(t\) of \(1+4^m\), and set
\[
 a=2t,\quad c=4t+1,\quad f=a+2cX,\quad g=c-2aX,\quad \kappa=5(a^2+c^2).
\]
For a dyadic integer \(Q>\kappa\) use the rank-two \(R\)-module \(P=R(f,g)+Q R^2\) with ordinary coefficient energy. The element \(g\) is a unit modulo \(Q\), and \(P\) is the single systematic congruence \(x=(f/g)e\bmod Q\) on \((x,e)\).

The ideal \((f,g)\) is the unit ideal. At two, \(g\) is a unit. At a common odd prime ideal, the equations for \((a,c)\) have determinant \(1+4X^2\); the identity \(c-2a=1\) forces that determinant to vanish there. Its underlying rational prime divides \(N_{E/\mathbb Q}(1+4Y)=1+4^m\), hence divides \(t\). At that prime \(g\equiv1\), a contradiction.

At every complex place \(f\bar f+g\bar g=\kappa\). For a word of grade at most \(\kappa\), Cauchy–Schwarz at each place and Parseval give \(\|fe-gx\|\le\kappa\). The discrepancy belongs to \(QR\), so it vanishes. Hence \((x,e)=z(f,g)\) over the field, and the unit ideal calculation gives \(z\in R\). Its grade is \(\kappa\|z\|^2\). The first shell consists exactly of the \(2n\) signed rotations of \((f,g)\).

## All integral isometric rephasings of the two tracks

Choose \(A,B\in E\), not both zero, and coefficient isometries on the two copies of \(R\) that preserve the integral cube and commute with \(O\). Up to an isometry of the output the reading is \(\Psi(x,e)=Ax+BUe\). Every allowed \(U\) is a two-by-two monomial matrix with signed powers of \(Y\) as entries: a cube isometry permutes signed coordinate axes, and commuting with \(Y\) transports each of the two whole axis orbits. This includes independent shifts of the even and odd lanes and their interchange. For \(z\in E^2\) the exact squared norm of its least real preimage under \(\Psi\) is
\[
 q_\Psi(z)=\frac1m\sum_{\sigma:E\hookrightarrow\mathbb C}
 \frac{\|\sigma z\|_2^2}{|\sigma A|^2+|\sigma B|^2}.
 \tag{1}
\]
Indeed \(\Psi\Psi^*=(A\bar A+B\bar B)I\). This is the physical norm of the orthogonal projection onto the complement of its kernel.

Write \(\mathfrak c=(A,B)O\), allowing fractional ideals. We claim that the actual projected image satisfies
\[
                         8\mathfrak c\,O^2\ \subseteq\ \Psi(P).       \tag{2}
\]
The image is \((AM_f+BUM_g)O^2+Q\mathfrak c O^2\), where multiplication in the two lanes gives
\[
 M_f=\begin{pmatrix}a&2cY\\2c&a\end{pmatrix},
 \qquad M_g=\begin{pmatrix}c&-2aY\\-2a&c\end{pmatrix}.
\]
Away from two the second summand suffices. At \(\varpi=1-Y\) normalize \(A,B\) by a local generator of \(\mathfrak c\), so they are integral with at least one a unit. The valuation has \(v(2)=m\). We have
\[
 v(\det M_f)=2m+1,\qquad v(\det UM_g)=0,\qquad
 v\big(\operatorname{tr}(\operatorname{adj}(M_f)UM_g)\big)\ge m+1.
\]
For the first identity use \(\det M_f=4(t^2-c^2Y)\), where \(t^2-c^2\) is divisible by eight and \(c^2(1-Y)\) has valuation one. For the last inequality, \(\operatorname{adj}(M_f/2)\) reduces to the all-ones matrix, \(M_g\) to the identity and \(U\) to a permutation matrix over \(\mathbf F_2\). Their product has trace zero. The two end terms in the determinant of the pencil have valuations \(2v(A)+2m+1\) and \(2v(B)\), of opposite parity. The middle term has valuation strictly above their average. The smaller end valuation therefore survives and is at most \(2m+1\); if one coefficient vanishes the single end term gives the same bound. The adjugate identity and \(v(8)=3m\) prove (2) locally and hence globally.

Every winning projection has \(q_\Psi\ge3t^2\). To see this, remove a common signed power of \(Y\). At an embedding the two columns supplied by a winner are then \((a,2c),\,U(c,-2a)\), or \((2cY,a),\,U(-2aY,c)\). For a diagonal \(U\) their determinant has absolute value at least \(2|c^2-a^2|\), and for an antidiagonal \(U\) it is at least \(3ac\) by the reverse triangle inequality. Both bounds are at least \(24t^2\). Their squared Hilbert–Schmidt norm is \(\kappa\le145t^2\). Thus the smaller singular value squared is at least \(24^2t^2/145>3t^2\). Apply this to the local coefficient pair \((\sigma A,\sigma B)\) in (1).

In contrast, choose any nonzero \(A'\in\{A,B\}\). For every \(v\in O\) whose power-basis coefficients have magnitude at most \(h=\lfloor t/(16m)\rfloor\), (2) supplies the actual image word \(8A'(1,v)\) in the two-lane coordinates, that is, \(8A'(1+Xv)\) in \(R\otimes\mathbb Q\). Its grade in (1) is at most \(64(1+m^2h^2)<3t^2\). Distinct \(v\) give distinct \(E\)-lines, even after allowing every nonzero \(E\)-scalar. Thus *each* chosen cut has at least \((2h+1)^m\) different affordable directions strictly before any winning projection. The words have integral physical lifts whose full costs can exceed \(\kappa\). With \(t=1+4^m\) and the least dyadic \(Q>\kappa\), the bound is \(\exp(\Omega(n^2))\), while \(\log Q=O(n)\). The statement prices explicit traversal by marginal grade; a test of full-word compatibility can discard such directions.

## A fixed rational cut and its acquisition

Use the integral reading
\[
 C=\begin{pmatrix}-3&-5\\5&-3\end{pmatrix},\qquad
 \Phi(x,e)=4x-Ce,\qquad \Phi\Phi^*=50I .
\]
Since \(C^*C=34I\), \(C/(-3+5i)\) is an \(E\)-rational isometry, with \(i=Y^{m/2}\). Direct multiplication gives
\[
           4(a,2c)-C(c,-2a)=(3,3).
\]
Every even rotation of the winning pair lies above this single \(E\)-line. Its raw coefficient grade is 18 and its physical projected grade is \(18/50\).

The following finite search finds an attaining section from the written coefficient graph without a generator for its first shell. Try \(1\le d\le5\) and all integral two-by-two matrices \(C'\) with entries in \([-5,5]\) and \((C')^{\mathsf T}C'=\lambda I\), \(\lambda>0\). For each reading \(F(x,e)=dx-C'e\), enumerate all points of \(O^2\) with raw coefficient grade at most 18. There are at most \((2n+1)^{18}\) trials since integral one-norm is bounded by squared norm. HNF determines \(F(P)\); reject points outside it. For each remaining \(z\) compute the saturated section \(P\cap F^{-1}(Ez)\) and solve homogeneous SVP in its inherited metric. The map has \(E\)-rank two on a domain of \(E\)-rank four, so the section has rank three for nonzero \(z\) and two for \(z=0\), over degree \(m=n/2\). Return the best actual source word. The displayed \(\Phi\) proves that at least one of these sections attains the parent minimum throughout this family.

The menu of readings is constant, and HNF, field-line intersection, and verification cost polynomially many bit operations per trial in \(n\) and the written input length \(\beta\). All child inputs have polynomial bit height. In the explicit family one may build the congruence by inversion modulo \(Q\) with polynomial work in \(n,\log t,\log Q\). The number of lower-degree calls is independent of \(t,Q\), and their own solution times are charged separately. On an arbitrary written graph the same search returns the least grade in its tried sections. Its exactness for the unrestricted minimum requires some shortest word to project to one of their field lines; that coverage is proved here for the displayed family. [Homogeneous half-degree searches](HALF_DEGREE_HOMOGENEOUS_RECURSION.md)
