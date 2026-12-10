# Square-line cyclic discriminant packets and recursive syndromes

Constructive companion, 10 December 2026. Root requested an exact description of the remaining large-component problem and the effect of carrying its residue condition through a further square-line neighbor. This note supplies a finite cyclic CVP packet and an acquired Smith criterion for the next syndrome. It does not assume that a Fourier transform supplies the packet minima. No mathematical programs, tests, builds or publication changes are used.

## 1. One actual cyclic discriminant packet

Let L be positive integral unimodular of rank N>=5 with original form b and q. Supply primitive u in L with q(u)=s^2, s>=1, and acquire v in L with b(u,v)=1. Put

    e=u/s,  B=L intersect u-perp,
    z=v-u/s^2,  w=s z=sv-e,
    M=B+Z w,  E=Z e orthogonal-sum M,
    T=L intersect E=B+Z(sv).

The reviewed square-line theorem proves that M and E are integral unimodular, that [L:T]=[E:T]=s, and that

    B#/B = <z+B>,  order s^2,
    q(z)=q(v)-1/s^2,
    b(jz,kz)=-jk/s^2 modulo Z.                           (1)

In particular this is an acquired CYCLIC discriminant group, with its exact opposite line pairing, not a generic finite group supplied by an oracle. All bases, normal forms and maps have polynomial bit height in the written input and log s.

Every original word has a unique expression x=b0+m v with b0 in B and m in Z. Since v=e/s+z,

    q(x)=m^2/s^2+q(b0+m z).                              (2)

For an arbitrary rational target t=t_e e+t_B, t_B perpendicular to u, let j range over 0,...,s^2-1. Define

    lambda_j(t_e)=min_(m=j modulo s^2) (t_e-m/s)^2,
    d_j(t_B)=dist(t_B-j z,B)^2.

Then exact original CVP is

    dist(t,L)^2=min_j [lambda_j(t_e)+d_j(t_B)].            (3)

Indeed changing m by s^2 changes m z by an actual B word, so the two minima separate within each residue. The line minimum is acquired by rounding one rational number, with ties retained arbitrarily. A component CVP witness and its actual B translation reconstruct the original word in(2). Every residue is included; no shell-occupancy promise is used.

For SVP, the zero residue needs its two nonzero alternatives. The exact formula is

    mu(L)=min{mu(B), s^2,
        min_(1<=j<s^2) [dist(j,s^2 Z)^2/s^2+dist(j z,B)^2]}.
                                                               (4)

Here mu(B) means a shortest nonzero B word. The term s^2 is the original word u. For j=0, m=0 gives B, while the least nonzero m in s^2Z gives exactly that line term; its perpendicular part can be canceled because s^2 z belongs to B. For j!=0 the reconstructed original word cannot be zero. Empty index ranges when s=1 are interpreted literally.

Thus the remaining high-rank task is at most s^2 collinear discriminant-coset CVPs, together with the nonzero B problem. For t=0 all component targets lie on ONE written rational line. With s polynomial in N, this is a polynomial finite packet; it does not make an individual high-rank CVP free. The exact opposite pairing in(1) provides the finite Fourier phases if a quantum construction uses this packet. Actual Gaussian amplitudes, their square roots and coset minima must still be distinguished.

## 2. The old syndrome inside the unimodular component

The cyclic membership condition B inside M has a particularly explicit normal. Since w=s z,

    B={y in M:b(w,y)=0 modulo s},
    q(w)=s^2 q(v)-1=-1 modulo s.                         (5)

Pairings of w with B are divisible by s, and b(w,w)=-1 modulo s is a unit, so this homomorphism is onto and its kernel has exactly the required index s. This supplies the old syndrome by an actual integral vector of NONISOTROPIC norm at every prime dividing s.

Now perform any further square-line construction in M, using a primitive a in M with q(a)=t^2. Let

    T_a={y in M:b(a,y)=0 modulo t},
    E_a=T_a+Z(a/t),  [M:T_a]=[E_a:T_a]=t,
    S=B intersect T_a.

These are written actual lattices. The new normal a is isotropic modulo every prime dividing t. Consequently

    B+T_a=M,
    [B:S]=t,  [T_a:S]=s,  [E_a:S]=s t.                 (6)

To prove the first assertion, the quotient M/(B+T_a) has order dividing both s and t. If a prime p divided its order, the two index-p reductions would be the same hyperplane. Their primitive normal vectors w and a would be proportional modulo p. This is impossible because q(w)=-1 modulo p while q(a)=0 modulo p. The argument also holds at p=2. The remaining index equalities follow from the subgroup isomorphism theorem.

Thus the next step does not absorb the old condition by nesting its new cyclic kernel inside B. Its exact residue-group order is the PRODUCT s t, even when s and t share primes. This is a statement about this specified consecutive construction, not an assertion about every possible later lattice operation.

## 3. When the two conditions remain one cyclic syndrome

There is nevertheless an exact acquired criterion for representing the new joint condition by ONE cyclic label. Set k=b(w,a) modulo s. By(6), T_a/S is cyclic of order s under b(w,.) modulo s. Adjoining the new generator a/t gives the presentation

    E_a/S = <r,f : s r=0, t f=k r>.

Its Smith invariant factors are

    d1=gcd(s,t,k),  d2=s t/d1.                           (7)

In particular the joint syndrome is cyclic if and only if d1=1. This is checked and its actual character acquired by HNF/Smith operations at polynomial bit cost. When cyclic, its order is still s t. When d1>1, two invariant factors are needed; replacing them by an assumed single cyclic label is incorrect.

The presentation follows directly from t(a/t)=a and the old residue of a. Its determinant is s t, and the gcd of the entries of its two-relation matrix is exactly d1. No residue enumeration or unknown minimum is used to acquire(7). Enumerating its states for a classical minimum dynamic program still pays the numerical order s t, while a finite-group Fourier circuit must separately justify what its amplitudes encode.

This identifies a concrete recursive parameter: the actual syndrome group and its Smith factors, not just the decreasing rank. The formulas give no monotone contraction of that parameter. A procedure that bounds it through many changes, or that uses the finite discriminant states without enumerating their energy minima, remains a separate constructive requirement.

## 4. A precise direct-projector guard

The known intersection T satisfies

    T#=L+Z e,  T# intersect u-perp=M.                    (8)

For the second equality, write y=l+k e perpendicular to u. Then b(u,l)=-ks, so l belongs to T and y belongs to E intersect u-perp=M. The reverse inclusion follows from integrality of E and T subset E.

Let x in B be primitive in the ORIGINAL L with q(x)=c>1. If its orthogonal projection P_x preserved T, primitivity would force b(x,T) contained in cZ, hence x/c in T#. By(8), x/c would lie in the integral lattice M, although q(x/c)=1/c. This is impossible. For odd c, preservation of T by R_x=I-2P_x already implies the same divisibility, since c is coprime to two. Therefore the direct known-T ordinary-summand filter does not reveal this retained first line, and that cyclic membership projector is not an equivariant filter for R_x. This does not exclude noncommuting projections, extension switching, other metrics or use of the actual cross-address quantum states.

## 5. Source scope

The complete square-line construction and exact all-coset processor are [square line neighbor banks and exact cyclic residue minimization](SQUARE_LINE_NEIGHBOR_BANKS_AND_EXACT_CYCLIC_RESIDUE_MINIMIZATION.md), historical private review SHA256 82092a2296ec7e5e985da35d4718cd3a0a115ceafcda5b63120c1aba72383c8e. The predecessor61056849 received a fresh FULL review; the entire all-coset delta b55b147d45e5a630ac12c6e6b684fc8a541043492ef7ba14d0b087e3656e78f4 was independently read and exact-byte reconstructed. This note uses its actual matched lattices, not an arbitrary split enlargement or a supplied minimum. The proof auditor independently checked(8) and its scoped projection consequence. All other calculations here are displayed elementary lattice and finite-group arguments. No new external quantum or counting theorem is imported.
