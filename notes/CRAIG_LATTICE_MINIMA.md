# Shortest vectors in Craig’s difference lattices

**Theorem.** Let \(p\) be an odd prime and let \(k\mid p+1\) with \(h=(p+1)/k\ge4\). In the standard coordinates of Craig’s lattice \(A_{p-1}^{(k)}\), a deterministic polynomial-time algorithm constructs a shortest vector of squared length \(2k\). For \(k\ge3\), the kissing number is at least
\[
 \frac{p(p-1)}{2}\left\lfloor\frac h2\right\rfloor
                         \left(\left\lfloor\frac h2\right\rfloor-1\right).
\]
For example, every prime \(p\equiv-1\bmod 5\) gives \(k=(p+1)/5\). The height \(k\) grows linearly with the rank \(p-1\). The algorithm solves exact SVP and the displayed count gives a lower bound on the size of the shortest shell.

## Craig’s lower bound and a certificate for equality

Use the usual zero-sum coordinates indexed by \(x\in\mathbb F_p\). The lattice consists of \(v\in\mathbb Z^p\) satisfying
\[
  \sum_x v_x=0\quad\text{over }\mathbb Z,\qquad
  \sum_x x^j v_x=0\quad\text{in }\mathbb F_p
                   \quad(1\le j<k).
\]
The squared norm is \(\sum_x v_x^2\). Evaluation at \(\zeta_p\) identifies this lattice with \((1-\zeta_p)^k\mathbb Z[\zeta_p]\), with squared norm \(\operatorname{Tr}(v\bar v)/p\). The scale follows from \(\operatorname{Tr}(\zeta_p^{i-j})=p\delta_{ij}-1\) on zero-sum representatives. [Bachoc and Batut, §4](https://doi.org/10.1080/10586458.1992.10504257)

Suppose \(v\ne0\) had squared norm below \(2k\). Its positive and negative parts give disjoint multisets of the same size \(s=\|v\|_1/2<k\) and the same first \(s\) power sums modulo \(p\). Since \(s<p\), Newton’s identities give the same monic root polynomial for both multisets, a contradiction. Conversely, if a monic degree-\(k\) polynomial has two fibres of \(k\) distinct elements each in \(\mathbb F_p\), the two root polynomials differ only in their constant term. Newton’s identities give equal power sums through degree \(k-1\). Subtracting their indicators produces a word of squared norm \(2k\).

## Two full fibres from the norm-one subgroup

Take a quadratic nonresidue \(a\in\mathbb F_p^\times\). The monic Dickson polynomials of positive degree are given by \(D_0=2,\ D_1=X,\ D_j=XD_{j-1}-aD_{j-2}\). The recurrence gives
\[
 D_k(z+a/z,a)=z^k+a^k/z^k.
\]
In \(\mathbb F_{p^2}^\times\) take a generator \(g\), put \(u=g^{p-1}\), and write \(a=(g^{p+1})^e\) with \(e\) odd. The elements \(z=g^e u^i\) have norm \(a\), hence \(x=z+a/z=z+z^p\) lies in \(\mathbb F_p\). Their \(k\)-th powers \(c=z^k\) have \(h\) distinct values, indexed by \(i\bmod h\). The involution \(c\mapsto a^k/c\) acts by \(i\mapsto e-i\). It has no fixed point for even \(h\) and one for odd \(h\).

Each of the \(\lfloor h/2\rfloor\) resulting pairs has \(2k\) preimages \(z\). Pairing \(z\) with \(a/z\) gives \(k\) distinct values \(x\), all mapping to \(c+a^k/c\). Different pairs give different outputs because \(c\) solves \(T^2-(c+a^k/c)T+a^k=0\). At \(h\ge4\) this gives the required two fibres. To find them, scan for a nonsquare by Euler’s criterion, compute \(D_k(x,a)\) by the recurrence for every \(x\in\mathbb F_p\), and group equal values. This takes \(O(p(k+\log p))\) field operations. The quadratic extension is used only in the proof. [Classical Dickson value-set theory](https://www.sciencedirect.com/science/article/pii/0022314X88900066)

For the count, take all ordered pairs among these \(r=\lfloor h/2\rfloor\) fibres and apply every affine coordinate permutation \(x\mapsto bx+s\), \(b\ne0\). These preserve the moment equations by the binomial theorem. For \(k\ge3\), every full fibre has sum zero and sum of squares \(2ka\ne0\) in \(\mathbb F_p\). This follows from the coefficients of \(X^{k-1}\) and \(X^{k-2}\) in \(D_k(X,a)-c\), which are \(0\) and \(-ka\). Consequently an affine map carrying one such fibre to another has \(s=0\) and \(b^2=1\). Each resulting signed word has at most two descriptions, which proves the stated bound.

### Deleting one point from a full fibre

Suppose \(p+1=5m\), and write \(f(X)=D_m(X,a)\). Removing \(c\) from a full fibre gives a degree-\((m-1)\) polynomial \(Q_c(X)=(f(X)-f(c))/(X-c)\) with \(m-1\) distinct zeros. Can a second fibre attain the same size? **Every nonzero fibre of \(Q_c\) has at most eight points**, for every \(a,c\in\mathbb F_p\).

To see this, write \(t,u\) for the roots of \(T^2-xT+a\). The recurrence gives \(D_5(f(x),a^m)=t^{p+1}+u^{p+1}\). If both roots lie in \(\mathbb F_p\), the sum is \(x^2-2a\). A line \(y=sx+b\), \(s\ne0\), thus meets this part of the graph of \(f\) at most five times, since \(D_5(sx+b,a^m)-x^2+2a\) has degree five. Otherwise Frobenius exchanges the roots and the sum is \(2a\). In this case \(a\ne0\), \(m\) is even, and \(v=a^{m/2}\) satisfies \(v^5=\pm a\). The factorization
\[
 D_5(y,v^2)\mp2v^5=(y\mp2v)(y^2\pm vy-v^2)^2
\]
allows at most three values of \(y\) for the required sign, hence at most three further intersections. Each solution of \(Q_c(x)=s\ne0\) gives a graph point on the line \(y=s(x-c)+f(c)\), including \(x=c\) if \(Q_c(c)=f'(c)=s\). This proves the bound.

At \(p=10009\), \(m=2002\), this rules out obtaining two full fibres at depth 2001 by deleting one point. The squared minimum there remains in \(\{4002,4004\}\) by the lower bound, evenness of the squared norm, and the depth-2002 word. At \(p=19\), \(m=4\), deletion does succeed. For \(a=1,c=4\), the cubic \(Q_4=X^3+4X^2+12X+10\) has fibres \(\{8,11,15\}\) at zero and \(\{0,5,10\}\) at ten. Their signed difference has squared norm six and attains the depth-three lower bound.

## Unions of multiplicative cosets

**Second theorem.** Let \(d\mid p-1\), \(k=dt\le(p-1)/2\), and suppose
\[
                   \binom{(p-1)/d}{t}>p^{t-1}.
\]
Then \(A_{p-1}^{(k)}\) has squared minimum \(2k\), and a deterministic algorithm returns a shortest vector in \(p^{t-1}\operatorname{poly}(p)\) bit operations. In particular, \(t=O(\log p)\) gives quasipolynomial time.

The \(d\)-th powers in \(\mathbb F_p^\times\) form a set \(B\) of size \((p-1)/d\), and every element of \(B\) has exactly \(d\) preimages. For each \(t\)-subset of \(B\), record its first \(t-1\) power sums. Two distinct subsets collide within the first \(p^{t-1}+1\) trials. Their monic root polynomials \(Q_1,Q_2\) differ by a nonzero constant, by Newton’s identities. Then \(Q_1(X^d)\) and \(Q_2(X^d)\) still differ only by that constant, and both have \(dt\) distinct roots. Their indicator difference attains Craig’s lower bound. A deterministic dictionary stores the sums and a subset for each occupied entry.

## Comparison and checks

Bachoc and Batut give the \(k\mid p-1\) construction using two multiplicative cosets, and report the \(k=(p+1)/4\) case due to Elkies. The latter also follows above at \(h=4\). Ducas, Nowakowski and Robertson study the count of words of norm squared \(2k\), its asymptotics at small \(k\), and spherical list decoding. Their review of known equality conditions includes these earlier cases. The arguments above apply classical finite-field identities to the actual minimum, including \(h=5\) and split examples where \(k\) divides neither \(p-1\) nor \(p+1\). Priority for these deductions remains unverified. [Bachoc and Batut, Proposition 4.1](https://doi.org/10.1080/10586458.1992.10504257) · [Ducas, Nowakowski and Robertson, §§I and III](https://arxiv.org/pdf/2611.22441)

At \((p,k)=(1009,202)\) the Dickson construction gives squared minimum 404 in dimension 1008. At \((29,6)\) the replay verifies 812 distinct signed shortest vectors from the affine action. The split search certifies \((p,k)=(233,16),(593,32),(461,12)\) after 35, 67 and 6,469 subset trials, respectively. In all cases the verifier checks the integer zero sum, the norm and the equivalent binomial-coefficient congruences directly. From the repository root, run `python3 -B code/experiments/craig_coset_collision.py`. [Exact replay](../code/experiments/craig_coset_collision.py)
