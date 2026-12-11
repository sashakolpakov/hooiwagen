# Bounded decompositions do not yet select a shortest pair

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\), and let \(I\) be a fractional ideal with a positive invariant squared norm \(q\). There is a deterministic polynomial-bit construction of two proper subideals \(A,B\subset I\), of equal polynomial index, and explicit scalars \(\alpha,\beta\in R\), such that
\[
 A+B=I,\qquad \alpha+\beta=1,\qquad
 \alpha I\subset A,\quad\beta I\subset B,
 \qquad q(\alpha w)+q(\beta w)\le C q(w)                       \tag{1}
\]
for every \(w\in I\), with an absolute constant \(C\). Both components are nonzero when \(w\ne0\). This gives a bounded decomposition of every unknown minimum as well as every supplied word. It does not acquire that word or reduce the field degree.

Two exact controls below distinguish this guarantee from selection. Pairing all individual child minima can miss every parent minimum. Also, replacing the nonzero-sum condition by a positive symmetric component penalty can fail for every value of the penalty, even with equal small child indices. A different, exact penalty avoids cancellation but explicitly retains the original source as an orthogonal block.

## A balanced split with constant expansion

Choose the least prime \(p\equiv1\pmod{2n}\) and a primitive \(2n\)-th root \(u\in\mathbb F_p\). A least-prime bound gives \(p=n^{O(1)}\), so scanning the progression with primality tests and searching for a primitive root have polynomial cost. Put
\[
 \mathfrak a=(p,X-u),\qquad\mathfrak b=(p,X+u),\qquad
                       A=\mathfrak a I,\quad B=\mathfrak b I.
\]
The two prime ideals are distinct and comaximal. Therefore \([I:A]=[I:B]=p\), \(A+B=I\), and \([I:A\cap B]=p^2\). Relative ideal multiplication or column HNF works in arbitrary written \(G,J\) coordinates. [A sufficient least-prime bound](https://arxiv.org/abs/0906.2749)

The multiplicative subgroup \(H=\langle u^2\rangle\) has order \(n\). Since \(p=n^{O(1)}\), there is an absolute \(\delta>0\) with \(|H|>p^\delta\) for sufficiently large \(n\). Glibichuk–Konyagin's additive-basis theorem supplies an absolute \(k\) for which \(kH=\mathbb F_p\). Finitely many smaller degrees can be absorbed into the constant. Breadth-first search on the additive Cayley graph of \(\mathbb F_p\), with generators \(H\), computes representations of \(1/2\) and \(-1/(2u)\) using at most \(k\) terms each. Its work is \(O(pn)\) field operations and it does not require the constant to be supplied. [Glibichuk–Konyagin, Corollary 1.3](https://arxiv.org/pdf/math/0702729#page=2)

Lift these sums to \(a(X^2),b(X^2)\in R\) and set
\[
 \alpha=a(X^2)+Xb(X^2),\qquad\beta=1-\alpha.
\]
Then \(\alpha(u)=0\), \(\alpha(-u)=1\), and \(\beta(-u)=0\). The coefficient one-norms are at most \(2k\) and \(2k+1\). Every signed monomial acts isometrically, so (1) follows with \(C=(2k)^2+(2k+1)^2\), for any invariant metric. The two evaluations also show that neither scalar is zero in the field. This construction extends to arbitrary fixed ring rank with indices \(p^r,p^r,p^{2r}\) and the same energy constant.

For unary ideals, two proper comaximal subideals cannot both have bounded numerical index as \(n\) grows. Every odd ideal prime has norm at least \(2n+1\), since its residue field contains an element of order \(2n\). The unique prime above two is the only remaining possibility; two proper powers of it are not comaximal. Thus at least one index is \(2n+1\) or larger.

## The exact cost of a named sum

For arbitrary subideals \(A,B\), write \(C_0=A+B\), \(D=A\cap B\). Compute a decomposition \(w=x_0+y_0\) of a named \(w\in C_0\) by integer normal form. All decompositions are
\[
                     (x,y)=(x_0+t,y_0-t),\qquad t\in D.
\]
The parallelogram identity gives
\[
 \min_{x+y=w}\bigl(q(x)+q(y)\bigr)
       =\frac12q(w)+2\operatorname{dist}_q(w/2-x_0,D)^2.       \tag{2}
\]
Thus least component energy requires an affine closest-vector problem in the full-degree intersection. The small index of that intersection does not itself perform the optimization. Without separate component constraints,
\[
 \min_{x\in A,y\in B,\ x+y\ne0}q(x+y)=\mu(C_0),             \tag{3}
\]
and HNF computes \(C_0\). Formula (3) retains the source shortest-vector problem. Equation (2) minimizes total component energy; separate caps on the two components require a joint feasibility check and do not follow from that minimum alone. These identities expose additional work rather than a uniform rescaling of the source norm.

## First-shell pairing misses all parent minima

Take \(I=R\) with coefficient squared norm \(q_0\), and the sibling ideals above. The isometry \(X\mapsto-X\) exchanges \(A\) and \(B\), so their squared minima are the same integer. For any pair of individual minimizers,
\[
              q_0(x+y)\equiv q_0(x)+q_0(y)=0\pmod2.
\]
Every source minimum is a signed monomial of squared norm one. Hence all first-shell pairs recover **zero of the \(2n\) parent minima**, regardless of tie handling.

An exact small instance also identifies the next required grade. Let \(n=4,p=17,u=2\). Both child minima are five, attained by \(2-X\) and \(2+X\). A word of squared norm at most four is either a signed twice-axis or a sum of at most four distinct signed axes. Evaluation at \(2\) cannot be zero modulo 17: the latter has absolute value at most 15 and its largest binary power exceeds the sum of all smaller ones, while a twice-axis has absolute value at most 16. The other child follows by the isometry.

Yet
\[
 1=(X^3-2X^2)+(1-X^3+2X^2),                                  \tag{4}
\]
with the first term in \(A\) at grade five and the second in \(B\) at grade six. Every decomposition of a parent root has both components nonzero, with total energy at least ten and odd, hence at least eleven. Equation (4) and its rotations attain eleven for every parent root. Independent component minimization instead attains ten, for example at \((2-X,2+X)\), whose sum is four. Thus the failure is not just a poor tie choice.

## Every positive symmetric regularization can fail

Consider ordinary SVP on \(A\oplus B\) in the positive metric
\[
            Q_\varepsilon(x,y)=q_0(x+y)
                              +\varepsilon(q_0(x)+q_0(y)),
                      \qquad\varepsilon>0.                  \tag{5}
\]
It excludes only \((x,y)=(0,0)\); pairs with zero sum remain admissible.

Let \(n=128,p=257,u=3\), and keep the same sibling definitions. The identities
\(3^{16}=-8\), \(3^{32}=64\), \(3^{64}=-16\), \(3^{128}=-1\) modulo 257 prove that \(\pm3\) have order 256. Signed monomials have distinct nonzero evaluations, excluding every nonzero child word of squared norm one or two. The word
\[
                      f=1-X^2-X^{16}
\]
vanishes at both \(3\) and \(-3\), and has squared norm three. Consequently
\[
                  \mu(A)=\mu(B)=\mu(A\cap B)=3.              \tag{6}
\]
The indices are balanced: \([R:A]=[R:B]=257=2n+1\) and \([R:A\cap B]=257^2\).

Every decomposition of a parent minimum \(w=\pm X^j\) uses two nonzero components. Their total energy is at least six and odd, hence at least seven. Such a pair has \(Q_\varepsilon\ge1+7\varepsilon\). But the nonzero pair \((f,-f)\) has \(Q_\varepsilon=6\varepsilon\). Thus **for every positive \(\varepsilon\), no minimizer of (5) decodes to any parent minimum**. This is an exact algebraic certificate for all 256 parent minima, not a numerical search or an SVP hardness assertion.

## An exact repair exposes the source block

For the bounded split (1), put \(w=x+y\) and \(v=x-\alpha w\). Then \(v\in D=A\cap B\), and
\[
 (x,y)\longleftrightarrow(w,v)\in I\oplus D,\qquad
              x=\alpha w+v,\quad y=\beta w-v                 \tag{7}
\]
is an explicitly computable module isomorphism. The positive metric
\[
                         Q_*(x,y)=q(w)+2q(v)                 \tag{8}
\]
has squared minimum exactly \(\mu(I)\), with first words precisely the pairs \((\alpha w,\beta w)\) for source minimizers \(w\). Indeed \(D\subset I\) implies \(\mu(D)\ge\mu(I)\). Thus cancellation can be excluded by a tailored metric; the universal failure above concerns (5), not every regularization. In the explicit coordinates (7), metric (8) is exactly the orthogonal sum of the original source and a more expensive intersection block. It gives no smaller-degree optimization.

The decomposition construction (1), the HNF descriptions and CVP instance underlying (2)–(3), and the isomorphism and metric in (7)–(8) have full input coverage and polynomial bit construction cost. Evaluating either minimum in (2) or (3) remains unpriced. The two failed rules are independent first-shell pairing and the symmetric penalty (5); their failures are certified for every parent minimum on the stated inputs. No numerical experiment, failed-trial suppression, index edit, or published-manuscript change accompanies this note. A constructive joint selector for the nonzero sum remains open.
