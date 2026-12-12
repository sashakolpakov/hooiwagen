# Seed-free odd multipliers at level fifty and arbitrary binary precision

Alexander Kolpakov

Use the hypotheses and oriented primitive \((2+i)^2\)-ray from [the two-seed theorem](TWO_PHYSICAL_SEEDS_FOR_A_LEVEL_FIFTY_ORIENTED_RAY.md). In dimension \(D=8t\) put \(r=\lceil\log_2\max(1,t-2)\rceil\), \(u=r+5\). Every such ray has **odd** raw count at \(9\cdot2^s\) for all \(s\ge1+u\), with no acquired source bits. The same conclusion holds at \(9b^2\cdot2^s\) whenever \(3\nmid b\), and more generally when \(v_3(b)\equiv0\bmod3\) or \(5\mid b\), for odd \(b\). The first choice gives common grades prime to five. The full-point lift multiplies such a grade by a common Gaussian squared norm to obtain occupancy of each individual address. [Individual point construction](PHYSICAL_POINT_LIFTS_FROM_ORIENTED_GAUSSIAN_RAYS.md)

Indeed the comparator bit is one at these indices. In the two-dimensional stable cusp space of the preceding proof, the two series are \(f=f_+\) and \(z=(f_+-f_-)/2\). The elliptic coefficient \(f_3=-1\), whence \(f_9=1-3=-2\), and \(z_9=0\) exactly because the two forms are quadratic twists by five. Modulo two the \(3\)-power coefficient sequence at \(3^j\), \(j\ge0\), is the repetition of \(1,1,0\). Moreover \(z_m\) is a scalar multiple of \(f_m\bmod2\) on odd \(m\) prime to five, and both coefficients vanish when \(5\mid m\). This proves the assertions at the stated cutoff. Directly on the saturated weight-12 base lattice, the ranks of \(T_9 U_2^j\), \(j=0,\dots,5\), are \(61,29,13,5,2,0\) modulo two; the coefficient-nine functional after \(j\) steps likewise first vanishes at \(j=5\). Thus replacing the last five steps in the general proof by fewer steps using only this functional would fail on that whole space. For \(t=1\) the weight-four lattice itself reaches its stable image after three steps, so \(s\ge4\) suffices there.

## Higher precision at explicitly chosen single grades

Call \(p\nmid10\) suitable if the cubic \(4X^3+X^2-502X-2207\) has no root over \(\mathbb F_p\). These are exactly the odd good primes with \(f_p\) odd. For \(h\ge1\), choose \(h\) **distinct** suitable primes and put \(M=\prod_{j=1}^h p_j^2\). If \(m\) is odd, \(\gcd(m,M)=1\), and \(s\ge1+hu\), the actual raw ray count at \(g=2^s M m\) agrees with the standard comparator's exact raw count modulo \(2^h\). In particular at \(m=1\) the answer is odd. This theorem uses the comparator at the indicated precision, rather than promoting its one-bit square test to a higher modulus.

To see the gain from each prime, take an integral-at-infinity cusp form \(F\in S_w(\Gamma_0(50))\), \(w=D/2\). The earlier finite calculation gives \(U_2^u F\in\langle f,z\rangle\bmod2\). On \(f_+\) and \(f_-\), the exact weight-two \(T_{p^2}\) eigenvalue is the same integer \(f_p^2-p\), which is even at a suitable prime. Thus \(T_{p^2}\) kills both \(f\) and \(z\) modulo two. The odd-prime Hecke coefficient formula modulo two is unchanged between all the even weights in the descent. Hence \(T_{p^2}U_2^u F/2\) belongs to the **original weight-\(w\)** integral cusp lattice. Apply this \(h\) times to the level-50 image of the ray difference after one initial \(U_2\). Distinct-prime multiplicativity, commutation with \(U_2\), and the coprime-index coefficient formula give the claimed single-grade congruence.

The prime list can be computed deterministically. Trial successive primes with the indicated cubic gcd test; there is a fixed positive density by Chebotarev in the fixed splitting field, since an irreducible reduction occurs at three. Thus the \(h\)-th prime is \(O(h\log(2h))\) with constants independent of all inputs. Only a qualitative fixed-field asymptotic is needed for that runtime. For \(m=1\), the constructed odd multiplier has \(O(h\log(2h))\) bits. [Fixed-field Chebotarev theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

The comparator bit string modulo \(2^h\) at \(m=1\) can be computed in \(\operatorname{poly}(D,h,\log(2+s))\) bit operations, without expanding to numerical \(g\). On the cube, its exact series is
\[
   \tfrac14(\Theta_{\mathbb Z[i]}(q)-\Theta_{\mathbb Z[i]}(q^5))
   \,\Theta_{\mathbb Z[i]}(q^{25})^{D/2-1}.
\]
Only the first Gaussian coordinate ranges over one nonzero modulo-\(\lambda\) residue; the others range over \(\lambda^2\mathbb Z[i]\). Divide the integer coefficients by four before reduction. On \(E_8^{D/8}\), enumerate in the fixed eight-coordinate blocks instead. This builds any polynomial numerical comparator prefix in polynomial time.

Compute an integral-at-two Fourier basis for the full weight-\(w\) space at level 50. For clarity an explicit finite construction uses the \(A,Y,P_j\) in the preceding proof. In weights four and eight start with any rational Fourier basis of the full space and saturate at two through its Sturm bound (a fixed computation). For \(t>2\), subtract multiples of \(A^t,A^{t-2}P_j\), \(1\le j\le29\), to kill exponents 0 through 29; dividing by \(Y\) now stays **holomorphic** in weight \(4(t-1)\). This gives \(O(t)\) integral generators by recursion, since multiplication by \(Y\) retains the previous list. Select a maximal independent set of their reduced columns through the Sturm bound \(B=15w/2\); unit-pivot elimination gives a basis at two by saturation and finite-rank freeness. Compute basis expansions up to \(B\max(2,p_j^2)\), polynomial numerical length, via the given eta products and fixed starting forms. Standard fixed-level fixed-weight Fourier expansion algorithms for the two base weights suffice and run in polynomial numerical length. The original comparator prefix through \(2B\) identifies its \(U_2\) image at level 50. The integral Hecke formulas then give the matrices \(U_2,T_{p_j^2}\bmod2^h\) by elimination through \(B\). Return coefficient one after \(U_2^{s-1}\prod_j T_{p_j^2}\), using binary matrix powering. This cost claim is for \(m=1\); arbitrary numerical \(m\) can alternatively be charged via the longer coefficient expansion. The actual source enters only via the stated unimodular genus hypotheses.

## Why the fixed multiplier nine does not give uniform precision four

Take the degree-eight cubic ray vectors \(v=(1,1,0,5)\) and \(v_0=(1,1,0,0)\) from the two-seed note. Their actual counts differ by **two modulo four at every \(9\cdot2^s\), \(s\ge1\)**. For reproducibility write \(H=U_2(\Theta_v-\Theta_{v_0})\in S_4(50)\). Using the five Gaussian scalar residues \(1+5j\), the four ordinary coordinate-disk convolutions through degree 60 give the following coefficients of \(H\) modulo four through its Sturm bound 30, starting at the constant:

~~~gp
cc=[0,3,3,0,3,3,1,1,3,2,2,3,1,3,2,0,3,2,2,3,0,2,3,3,1,3,0,3,2,0,0]~;
~~~

These can be reproduced by the previous note's physical expansion: for each of the 25 residues store the integer array counting \(x^2+y^2\le60,\ x+18y=r\bmod25\); multiply by ordinary polynomial convolution truncated to degree 60 (four factors per scalar), sum the five scalar contributions for each target, subtract, and retain even grades modulo four. In the next exact GP calculation the inverse of a selected minor is taken over the rationals before reducing modulo four; its determinant is odd.

~~~gp
S=mfinit([50,4],1); b=mfbasis(S); B=30;
C=Mat(vector(#b,j,mfcoefs(b[j],2*B)~)); V=matrixqz(C,2);
lo=V[1..B+1,]; pr=matindexrank(Mod(lo,2))[1];
sub(X)=matrix(#pr,matsize(X)[2],i,j,X[pr[i],j]);
invv=Mod(sub(lo)^(-1),4); hi=matrix(B+1,#b,i,j,V[2*i-1,j]);
U=invv*Mod(sub(hi),4); v=invv*Mod(vector(#pr,i,cc[pr[i]])~,4);
print([lo*v==Mod(cc,4), U^2*v==U^6*v, vector(6,j,lift((Mod(V[10..10,],4)*U^(j-1)*v)[1]))])
~~~

The output is \([1,1,[2,2,2,2,2,2]]\). The full-vector equality proves the last four residues repeat indefinitely. These are locally isometric primitive rays with the same first-place point, so a raw genus comparison modulo four at the fixed odd part nine already fails on actual inputs. The higher-precision theorem selects additional distinct prime-square factors.
