# Optimal unimodular overlap on a rational movement plane

Alexander Kolpakov

Let \(T,R\) be commensurable integral unimodular lattices in a rational Euclidean space. Set \(W=T+R,\ A=T\cap R=W^\#,\ \Delta=[R:A]\). Given a rational movement plane \(U\), three binary affine CVPs compute the least overlap index obtainable by **any** rational rotation supported on \(U\). All rational reflections in the plane can also be priced. The plane may be acquired from short vectors of \(W\); no shortest word or occupied label is needed. A separate example shows a strict two-reflection improvement starting from a chart on which every nonincreasing one-reflection path consists of cube symmetries. The canonical degree-32 example has a stronger obstruction encompassing arbitrary movement planes. [One-reflection descent](EXACT_OVERLAP_DESCENT_BY_ORDINARY_REFLECTIONS.md) · [Three-space optimization](OPTIMAL_UNIMODULAR_OVERLAP_INSIDE_A_RATIONAL_THREE_SPACE.md)

## The pure section in any dimension

For a rational orthogonal \(Q\), set \(U=\operatorname{im}(1-Q)\), \(Z=W\cap U\) and \(F=(1-Q)|_U\), which is invertible on that space. For every vector of a basis of \(Z\) choose an integral decomposition \(z_i=t_i+r_i\) with \(t_i\in T,\ r_i\in R\); extend \(t:Z\to T\) additively. Let \(D=F^{-1}\) and let \(\operatorname{pr}\) denote orthogonal projection onto \(U\). Then
\[
 \begin{split}
 (QT+R)\cap U &=F\big[Z^\#+(D-\operatorname{pr}t)Z\big],\\
 \frac{[R:R\cap QT]}{\Delta}
  &=\operatorname{covol}(Z)^2\,|\det D|\,
      [\,Z^\#+(D-\operatorname{pr}t)Z: Z^\#\,].                  \tag{1}
 \end{split}
\]
In an expression on \(U\), \(\operatorname{pr}t\) denotes the projected lift map. Indeed \(Qt+r\in U\) iff \(t+r\in Z\); for a fixed \(z=t+r\) change \(t\) by any \(a\in A\). Primitivity of \(Z\) in \(W\) gives \(\operatorname{pr}A=Z^\#\). The external projections onto \(U^\perp\) agree before and after \(Q\), so the old/new pure-section covolume ratio equals the index ratio. These statements prove (1), independently of the chosen decomposition. In particular a nonincreasing move requires \(\operatorname{covol}(Z)^2\le2^{\dim U}\) since \(\|F\|_{\rm op}\le2\).

If the reference is the cube and \(Z\subset R\), then \(Z=R\cap U\) and one may take \(t=0\). The right-hand side of (1) becomes exactly the ratio for applying \(Q\) to the cube itself, hence is at least one; equality forces \(Q R=R\). Also if \(U\) contains a vector \(v\) of cubic norm one or two, left composition with its reflection leaves the final overlap index unchanged and reduces movement rank by one. In fact \(D+D^*=1\), so \(\langle Dv,v\rangle=q(v)/2\) and \(s_v Q\) fixes \(Dv\) as well as \(U^\perp\); a rank-one perturbation cannot lower the rank further. Both tests use the written movement space.

## Three two-dimensional CVPs

Now fix \(U\) of dimension two and let \(Q\ne1\) preserve orientation inside it and fix its complement. Then \(D=1/2+S\) for a rational skew-adjoint \(S\). Conversely each such \(S\) gives \(Q=1-D^{-1}\). For \(d=\det\operatorname{Gram}(z_1,z_2)\), define
\[
 \delta_i=q(r_i)-q(t_i)\bmod2,\qquad
 \omega=\langle z_1,z_2\rangle/2-\langle t_1,z_2\rangle,\qquad
 \lambda=\langle S z_1,z_2\rangle .
\]
The parameter \(\lambda\) runs through all rational numbers. In dual-basis coordinates the fractional pairing matrix of \((D-\operatorname{pr}t)Z\) has diagonal \(\delta_i/2\) and off-diagonal entries \(\pm(\omega+\lambda)\bmod1\). The two off-diagonals sum to the integer \(\langle r_1,r_2\rangle-\langle t_1,t_2\rangle\).

Write \(2(\omega+\lambda)=a/b\) in lowest terms. Its image index in (1) is \(cb^2\), where
\[
 c=\begin{cases}
   4,&b\text{ even},\\
   2^{\operatorname{rank}_{\mathbb F_2}
       \left(\begin{smallmatrix}\delta_1&a\\a&\delta_2\end{smallmatrix}\right)},
       &b\text{ odd}.
 \end{cases}
\]
Indeed the numerator matrix over \(2b\) has diagonal \(b\delta_i\) and off-diagonals \(\pm a\). At each odd prime dividing \(b\) its determinant is a unit, and likewise at two when \(b\) is even. For \(b\) odd only the displayed binary rank remains at two. Finally \(d\det D=d/4+\lambda^2\), by evaluating a skew map in a real orthonormal basis. Thus the precise ratio is
\[
            \frac{c}{4}\left[d b^2+(a-2\omega b)^2\right].          \tag{2}
\]
The primitive pairs with \(b=0\) are \((\pm1,0)\), which give ratio one and the identity. On each of the three nonzero parity classes \((a,b)\bmod2\), the factor \(c\) is constant. Minimize the positive binary form in (2) by one affine CVP on that class. A minimizer is primitive, since dividing out a common odd divisor retains its parity and strictly lowers the form. This proves the three-call algorithm. Recover \(S,D,Q\) in the given rational basis and check the overlap on integral bases. For the full orthogonal group, also run the orientation-preserving algorithm on \(sT,R\) with any one fixed rational reflection \(s\) supported in \(U\), recomputing its own initial index and lifts. The work at fixed \(U\) is deterministic polynomial in the written input bits, including rational normal forms, transpose-Gram calculations and fixed-dimensional exact CVPs.

## A planar move that strictly improves the index

Let \(p\ge7\) be an odd prime and take a cubic space with three disjoint coordinate blocks \(A,B,C\) of \(L=p(p+1)\) coordinates apiece. Write \(c_1=1_A+1_B,\ c_2=1_A+1_C\), \(z_i=c_i/p\). Let \(K_0=\{r\in R:\langle r,c_i\rangle=0\bmod p\ (i=1,2)\}\). Choose integral \(l_i\) such that \(\langle l_i,c_i\rangle=-1\) and both cross readings equal \((p-1)/2\); separate coordinates of \(B,C\) realize these values. Put \(t_i=z_i+l_i\), \(T=K_0+\sum_i\mathbb Zt_i\). The norms of the \(t_i\) and their pairing are integral since \(\langle z_i,z_i\rangle=2(1+1/p)\) and \(\langle z_1,z_2\rangle=1+1/p\). The two added independent residues each have order \(p\) modulo \(K_0\); \(pt_i\in K_0\). This gives \(\operatorname{covol}(T)=1\), \(T\cap R=K_0\), and \(\Delta=p^2\). The sum lattice is \(W=R+\mathbb Zz_1+\mathbb Zz_2\).

Every nonzero fractional residue has at least two nonzero whole blocks, its three residues being \(a+b,a,b\bmod p\). Therefore its least squared norm is at least \(2L/p^2>2\). The one-reflection identity implies that every nonincreasing reflection of \(T\) is a signed permutation of the cube, and the same holds after any number of such moves. In contrast, take the half-turn on the span of \(z_1,z_2\). The pure \(W\) section has exactly this pair as integral basis, since the common \(B\)- and \(C\)-coordinates of a vector in that plane lie in \(p^{-1}\mathbb Z\). Here \(\delta_i=0\) (locally at two, \(p\) is a unit and the numerator has even weight), \(\omega=-1\), and the half-turn has \(\lambda=0\). Formula (2) gives the new index
\[
                     \Delta'=\frac{3(p+1)^2}{4}<p^2 .
\]
For \(p=7\) this is \(49\longrightarrow48\) in dimension 168. The example concerns improvement of the measured overlap; the cube already supplies integral firsts, since differences of two sites in a block belong to \(T\).

## The canonical 577 example survives all plane moves

Use the degree-32 source \(T=P/\bar P\) at \(p=577,\ a=557\) from the preceding descent note. Its sum lattice \(W\) has least noninteger squared norm \(743753/577^2>2\), while every first of \(T\) is fractional of grade three. If a movement plane contains a cubic word of squared norm one or two, compose on the left with its cube-preserving reflection. The remaining movement has rank at most one, so every nonincreasing move in that plane is a signed permutation by the one-reflection theorem.

Otherwise, a nonincreasing rotation requires \(d\le4\) by (2). For a Gauss-reduced basis of its saturated pure \(W\) section, the squared lengths satisfy \(q_1\le4/\sqrt3\) and \(q_2\le4/q_1+q_1/4\). The first vector must be fractional because every integral word in the plane costs at least three. Thus \(743753/577^2\le q_1\le4/\sqrt3\) forces \(q_2<12/5\). The second vector must also be fractional. The following exact enumeration lists **all** 480 sign pairs of noninteger vectors through \(12/5\) and tests all 114,960 unordered pairs. None has \(0<d\le4\) and satisfies the Gauss condition \(2|\langle z_1,z_2\rangle|\le\min(q_1,q_2)\).

In any orthogonal dyadic extension, a fractional word of grade at most \(12/5\) occupies one lower packet: its fractional packet costs more than two and any other nonzero packet costs at least one. Two short fractional words in different packets have squared area greater than four. Hence the same planar obstruction holds throughout the extension. Every ordinary movement of rank at most two is a plane rotation, a reflection, or the identity. By induction every sequence of these operations with nonincreasing indices consists of signed cube permutations, even when each planar rotation is allowed to use two reflections with a more expensive intermediate chart. This includes all exact index ties. It leaves all the original firsts outside the cube.

~~~python
from itertools import combinations

p, n, a = 577, 32, 557
roots = [pow(a,j,p) for j in range(n)]

def dot(v,w):
    return sum(x*y for x,y in zip(v,w))

words = []
for t in range(1,(p+1)//2):      # one scalar from each +/- pair
    z = [(t*h+p//2) % p-p//2 for h in roots]
    budget = 12*p*p//5 - dot(z,z)
    if budget < 0:
        continue
    flips = sorted((p*p-2*p*abs(x),j) for j,x in enumerate(z))
    def visit(start,left,v):
        words.append((tuple(v),dot(v,v)))
        for k in range(start,len(flips)):
            cost,j = flips[k]
            if cost > left:
                break
            w = list(v)
            w[j] += -p if w[j] > 0 else p
            visit(k+1,left-cost,w)
    visit(0,budget,z)

assert len(words) == 480
assert len(words)*(len(words)-1)//2 == 114960
for (z,q),(w,r) in combinations(words,2):
    e = dot(z,w)
    assert not (0 < q*r-e*e <= 4*p**4 and 2*abs(e) <= min(q,r))
~~~

Only the alternate adjacent lift at each coordinate is needed in this replay: the minimum fractional word already costs more than two, leaving squared budget less than \(2/5\) beyond the fully centered representative. A displacement to the other adjacent lift costs at least one extra, and any two-step displacement costs still more.
