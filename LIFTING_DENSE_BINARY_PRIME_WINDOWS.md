# Learning physical lifts of a dense binary prime window from forward samples

At the first occupied threshold a sufficiently light physical packet has the following rigidity. If its prime labels occupy enough of a multidimensional binary window, even the packet lifts at unobserved vertices belong to one small physical affine flat. Independent forward samples recover the flat without having the prime-window directions or a decoder at an individual label.

Let \(\sigma:\mathbb Z^n\to\mathbb F_p\) be the native additive row, with \(p\) odd. Write \(q(x)=\|x\|^2\) and let \(\mu\) be the minimum nonzero energy in its kernel. Fix \(0<B\le\mu\). In a physical packet, coordinate \(i\) of every record is either \(b_i\) or \(b_i+a_i\), with \(a_i=0\) allowed. Its variable energy is \(E=\sum_i a_i^2\). Any subset of this two-valued box is permitted. In particular the ten-chart allocation rule supplies actual packets of variable energy at most \(B/5\). [Construction of the ten packets](FOUR_ALLOCATION_SUM_WINDOWS.md)

Consider a proper binary window of prime labels

\[
       \lambda(z)=t+\sum_{j=1}^r z_j h_j,\qquad z\in\{0,1\}^r .
\]

Proper means that these \(2^r\) residues are distinct. Neither \(t\) nor any \(h_j\) has to be known. For any vertex with a packet lift write \(x(z)\) for that lift. It is unique whenever \(E<B\), since two lifts at one label have a native difference of energy at most \(E\). A subset \(A\) of vertices of density \(\alpha=|A|/2^r\) has actual packet lifts. The statement below concerns **all** packet lifts on the window, including ones outside \(A\).

## Extending the physical map to held-out labels

If \(\alpha>3/4\) and \(4E<B\), there are vectors \(c,v_1,\ldots,v_r\) such that

\[
          x(z)=c+\sum_{j=1}^r z_j v_j
\]

at every vertex having a packet lift. The supports of the \(v_j\) are pairwise disjoint.

Indeed, because \(\alpha>1/2\), for each axis \(j\) there is at least one edge in that direction with both endpoints in \(A\). Any two such edges have the same oriented physical increment \(v_j\). Their increments have the same native score \(h_j\), and their difference has coordinate magnitudes at most \(2|a_i|\), hence energy at most \(4E<B\). For distinct \(j,k\), partition the abstract cube into disjoint square faces along \(j,k\). At least one face has all four vertices in \(A\), since otherwise the overall density is at most \(3/4\). Its four physical corners are \(x,x+v_j,x+v_k,x+v_j+v_k\). In any coordinate with two allowed values, that square cannot have both increments nonzero. This proves disjointness for all pairs of axes.

For any two vertices \(z,z'\) having actual lifts, the difference

\[
       x(z)-x(z')-\sum_j(z_j-z'_j)v_j
\]

is native. Each coordinate has magnitude at most \(2|a_i|\) by the disjointness just proved, whether or not the two vertices are connected by a path in \(A\). Its energy is less than \(B\), so it vanishes. The same argument also works if the density assumption is replaced by existence of one observed edge per axis and one full observed square per pair of axes.

## Density above one half with a smaller energy packet

For any \(\alpha>1/2\) the same affine formula holds provided

\[
             \left(3+\frac1{2\alpha-1}\right)^2 E<B .               \tag{1}
\]

In this case a coordinate may occur in several increments. To bound the number, fix a physical coordinate \(i\). Suppose \(k\ge2\) increments are nonzero there. Reverse the corresponding abstract axes as needed so their oriented increments all equal \(+|a_i|\) at this coordinate. The single-edge increments are well defined as above since (1) implies \(4E<B\). Two vertices of \(A\) cannot differ by an oriented double flip \(00\longrightarrow11\) on two of these \(k\) axes with the other bits fixed. If they did, subtract the two corresponding single-edge increments from their physical difference. The residual is native and its energy is at most \(9E<B\). Equality of the physical difference to the sum of the two increments would require a change of \(2|a_i|\) in a two-valued coordinate.

Take a uniformly random pair among the \(k\) axes. Give the remaining bits independent fair values. Compare the endpoint with the pair set to \(00\) to the endpoint with it set to \(11\). The average membership of the endpoints in \(A\) is at most \(1/2\). The density of a uniformly chosen endpoint of this experiment relative to the uniform cube, at a point of Hamming weight \(s\) on the \(k\) oriented axes, is

\[
  \frac{2[\binom{s}{2}+\binom{k-s}{2}]}{\binom{k}{2}}
       =1+\frac{(k-2s)^2-k}{k(k-1)}
       \ \ge\ 1-\frac1{k-1}.
\]

Hence \(\alpha(1-1/(k-1))\le1/2\), or \(k\le2+1/(2\alpha-1)\). The same upper bound holds for \(k=0,1\). Subtracting \(\sum_j(z_j-z'_j)v_j\) from the difference of any two actual packet lifts now gives coordinate magnitude at most \((3+1/(2\alpha-1))|a_i|\). By (1) the native residual vanishes. No connectivity assumption on the occupied vertices enters the proof.

## Sampling the affine flat without identifying the window

Assume an input-prepared forward law on physical records assigns mass at least \(\beta/2^r\) to \(x(z)\) at every \(z\in A\). Its distribution elsewhere is arbitrary. This includes a mixture dominating \(\beta\) times the uniform law on the entire box except on at most \((1-\alpha)2^r\) vertices. It does not require any positive mass on a held-out target \(x(z_*)\). Alternatively it suffices that every proper affine hyperplane of the physical image misses actual inlier mass at least \(\rho\) and that the overall inlier mass is at least \(\rho\). For the stated uniform lower bound take \(\rho=\beta(\alpha-1/2)\).

In fact all the covered lifts lie on the affine flat \(F=c+\operatorname{span}_{\mathbb R}\{v_j\}\) of dimension at most \(r\). Every proper affine hyperplane inside \(F\) pulls back under \(z\mapsto c+\sum_j z_jv_j\) to a nonconstant affine equation. Its solutions on the binary cube occupy at most half the vertices, by fixing all bits except one with a nonzero coefficient. The probability of drawing a designated inlier outside any previously obtained proper affine subspace of \(F\) is therefore at least \(\rho\). The first inlier has probability at least \(\beta\alpha\). Draw \(r+1\) independent physical records. With probability at least \(\rho^{r+1}\), their affine span contains \(F\): until they span \(F\), ask only for an inlier increasing the dimension, and after that ask for any inlier. The measured affine span always has dimension at most \(r\), including on unsuccessful trials. A singleton window uses its actual inlier mass directly.

Apply this separately to two forward laws, possibly with unrelated windows and distinct packet origins and axes. Suppose there exist actual lifts \(x_*,y_*\) at vertices of their respective windows such that \(f=x_*-y_*\) is a nonzero original native word with \(q(f)\le B\). Neither lift, nor either vertex, is supplied. Draw independent batches on the two sides, form their rational affine spans \(F_L',F_R'\), and intersect \(F_L'-F_R'\) with the original integer native lattice using integer normal form. In the resulting affine lattice solve exact CVP to zero in the original metric, taking exact nonzero SVP when the coset contains zero. Its dimension is at most \(r_L+r_R\). A verified nonzero word of energy at most \(B\) is returned whenever both sampled spans cover the specified lifts. One trial has success probability at least \(\rho_L^{r_L+1}\rho_R^{r_R+1}\). All arithmetic uses measured physical records, the original native row, and the original metric. There is no evaluation at a guessed prime label. With polylogarithmic ranks and logarithmic inverse masses of polylogarithmic size, quasipolynomial-cost forward draws and fixed-dimensional integer optimization give quasipolynomial total time at bounded error.

The two samplers may also be accessed after one draw of a common context, such as a pair of physical parent words whose canonical split tables permit repeated independent allocation draws. Suppose a set of contexts of total probability \(\vartheta\) has the preceding two-window property with uniform lower bounds \(\rho_L,\rho_R\), with some affordable difference on each such context. Fix the sampled context throughout both batches. The resulting joint success probability is at least \(\vartheta\rho_L^{r_L+1}\rho_R^{r_R+1}\), by conditioning once. Directions, translations and the particular affordable difference may vary over contexts. Every individual favorable context can have negligible probability. This use of a fixed context requires actual access to its conditional draws.

This derives the physical flat from density in a *modular* box and an energy bound on the actual packet. The original packet sources guarantee their two-valued coordinates and energy. Coverage of a wanted lift by a sufficiently heavy, sufficiently dense prime window still requires evidence about the input. A failed batch supplies no empty-shell certificate.
