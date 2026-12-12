# Exact affine sections at a large original cost

Let \(L,H,b,D\) be as in the [unmarked integral section theorem](GAUSSIAN_APPROXIMATION_ON_UNMARKED_INTEGRAL_SECTIONS_AND_ORDINARY_SCORE_FIBERS.md). In particular the integral ambient lattice is marked of fixed native rank, \(b=[H:H\cap L]\), and \(D=\det\operatorname{Gram}H\). Use the same sequence of verified primitive dual cuts of squared norm less than \(1/2\). Let \(K\) denote the final kernel and \(Q\) the metric projection of \(H\) to the orthogonal complement of \(K\) inside \(\mathbb RH\). Its ordinary rank \(t\) is at most \(\log_2 D\). These constructions depend only on the source and can be shared by any number of targets.

For a written translate \(x_0+H\), target \(z\), and rational squared cap \(B\ge0\), set \(z'=z-x_0\). Compute the perpendicular cost \(m_0=\|z'-\operatorname{pr}_{\mathbb RH}z'\|^2\), the projected target \(z_Q=\operatorname{pr}_{\mathbb RQ}z'\), and \(\delta^2=\operatorname{dist}(z_Q,Q)^2\) by exact ordinary CVP in \(Q\). Then
\[
                         B-m_0-\delta^2\le C
\]
suffices to list **every** original through-cap word at a cost depending on this slack bound \(C\ge1\). A negative slack certifies emptiness immediately. This test permits arbitrarily large \(B\). For fixed \(C\) the cost is \((2bD)^{O_C(1)}2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)\) with bounded error. More precisely the quotient inventory costs \((2e)^t\) exact CVPs of dimension \(t\), followed by at most \((2e)^t\) kernel list calls, where an integer \(e>\sqrt{C/2}\) suffices. All accepted words pass the original metric and membership tests.

To prove the bound, consider a nonzero label \(y\in Q\) and any lift \(x\in H\). Let \(i\) be the first dual cut where the lift has nonzero reading. It belongs to the parent of that cut, so \(\langle x,v_i\rangle\) is a nonzero integer. As \(v_i\perp K\), the projection \(y\) has squared norm at least \(1/\|v_i\|^2>2\). This holds for every verified sequence of cuts, even if a preliminary list missed some other direction.

Find a closest point to \(z_Q\) in each coset of \(2eQ\). Through projected cap \(B-m_0\) there is at most one point in each coset. Indeed the midpoint of two distinct such points is in \(Q\), and half their difference is in \(eQ\setminus\{0\}\). The parallelogram identity would give
\[
        B-m_0\ \ge\
         \left\|\tfrac12(y_1+y_2)-z_Q\right\|^2+
         \left\|\tfrac12(y_1-y_2)\right\|^2
                   >\delta^2+2e^2>\delta^2+C.
\]
Thus these exact CVPs acquire all needed quotient labels including boundary ties. At each passing label \(y\), take an actual lift \(u\in H\). The remaining kernel cap is
\[
        B_y=B-m_0-\|y-z_Q\|^2\le C
\]
at target \(\operatorname{pr}_{\mathbb RK}(z'-u)\). Use the kernel's complete affine list by at most \(b\) shifted parent calls and reconstruct the physical answer. Zero quotient and zero kernel need only their unique zero label. Uniform list amplification covers all actual calls. The deterministic check of the slack and the final enumeration apply to any verified cut sequence. A missed preliminary direction can prevent a favorable slack test from being found, but cannot invalidate the coverage of a passing test when the final affine calls are complete. No upper bound on the original cap's numerical size occurs outside the tested slack.

For example, take the ordinary cube in the standard marked dyadic degree \(n\). At zero target impose the single primitive row
\[
                      T x_1+x_2=T/2
\]
with \(T\ge4\) even. The squared distance to its real affine hull is \(m_0=T^2/[4(T^2+1)]<1/4\). Its integral kernel has one primitive column \((1,-T,0,\ldots,0)\) and the remaining coordinate axes. Its dual vector divided by \(T^2+1\) in that column direction is removed by the procedure; every possible nonzero dual vector below the cutoff lies in exactly this same direction. Minimizing over the resulting one-dimensional quotient is minimizing \(u^2+(T/2-Tu)^2-m_0\) over integer \(u\), yielding \(\delta^2=T^2/4-m_0\) at \(u=0\). Hence \(B=T^2/4+C\) passes for every fixed \(C\) even as \(T\) grows. The actual determinant budget is \(D=T^2+1\), polynomial when \(T\) is polynomial in \(n\). The method finds the correction to the real lower bound from the actual integral kernel. General high-minimum trace fibers may still have large slack after all affordable cuts.
