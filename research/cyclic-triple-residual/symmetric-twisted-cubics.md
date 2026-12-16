# Twisted cubics with a moving diagonal symmetry

Over the field of 13 elements, exactly **42 distinct embedded twisted cubics** on the protected sextic admit a diagonal symmetry preserving the curve and acting nontrivially on it. All 42 have local Hilbert scheme dimension one, even allowing deformations that break every symmetry. This also excludes a two-dimensional component in characteristic zero specializing to any of these embedded curves with this good reduction. The scope excludes twisted cubics whose diagonal stabilizer acts only pointwise and those without a diagonal stabilizer.

| Diagonal action on the curve | Curves | Full differential rank 19 | Full differential rank 17 | Source outside image |
| --- | ---: | ---: | ---: | ---: |
| Order three | 33 | 27 | 6 | 0 |
| Order two | 18 | 18 | 0 | 0 |
| Both (overlap) | 9 | 9 | 0 | 0 |

## Why these charts suffice

After dividing by a common scalar, the pure sixth powers force all diagonal entries to be sixth roots of unity. Testing the mixed monomials gives one diagonal involution (change signs of the three $Y$ coordinates), and four order-three subgroups. Their eigenspace multiplicities are $(5,1),(4,1,1),(3,2,1),(3,2,1)$. Any nontrivial induced action contains one of these prime-order actions. The connected source of an embedded twisted cubic is a projective line over this finite field. An order-three action has two rational fixed points (its eigenvalue ratio is a primitive cube root in the field, with nonzero trace). For an involution, the two geometric fixed points map to opposite ambient eigenspaces because the embedding has odd degree. Both ambient eigenspaces are rational, so Frobenius cannot exchange those points.

With the two source fixed points at zero and infinity, the four cubic monomials are eigenvectors. For order three the endpoint coefficient vectors $P,Q$ both belong to the same eigenspace and must be independent. The coefficients $U,V$ of $s^2t,st^2$ must be nonzero in the two other eigenspaces. The $(5,1)$ action therefore contributes no cubic with nontrivial action. For each remaining group and each possible endpoint eigenspace, enumerate the surface or curve endpoints satisfying the sextic, the projective directions of $U,V$, and the remaining scalar coefficients. Normalize one coefficient of $P$ and one of $U$ to one using the overall and source scales. Orient the source so the weight of $U$ is the endpoint weight plus one. This avoids identifying two different curves and gives one record per curve per group.

For $(4,1,1)$ one can choose
$$
 (X_0,X_1,X_2,Y_0,Y_1,Y_2)=(s^2t,Ps^3+Qt^3,e st^2),
$$
where the middle entry denotes four coordinates. The endpoints lie on $x^6+w^6+y^6+a^6+kw^3xya=0$ in projective three-space, with $k=5/7$. There are 216 rational endpoints. The restricted sextic is a polynomial of degree at most six in $z=t^3$ on $s=1$. Its constant and leading coefficients vanish at the chosen endpoints. Five further nonzero evaluations suffice. The direct scanner and an independent enumeration with the opposite source orientation agree on the counts and the three character ranks. The two $(3,2,1)$ groups contribute zero in all four eligible endpoint charts.

For the involution the map has $X=Ps^3+Ust^2$, $Y=Vs^2t+Qt^3$ with independent pairs in both triples. There are 30 projective $X$ endpoints and 18 projective $Y$ endpoints. Split the protected polynomial by its bidegrees in $X,Y$ as $F_X+M_{4,2}+M_{2,4}+F_Y$. Put $z=t^2$ on $s=1$. The restricted polynomial equals
$$
 F_X(P+zU)+zM_{4,2}(P+zU,V+zQ)+z^2M_{2,4}(P+zU,V+zQ)+z^3F_Y(V+zQ).
$$
The endpoint conditions annul coefficients zero and nine. The coefficients of degrees one and eight enforce $dF_X(P)U+M_{4,2}(P,V)=0$ and $dF_Y(Q)V+M_{2,4}(U,Q)=0$. Exactly 14,420,592 normalized candidates pass these two tests. The remaining six coefficients are determined by six further evaluations. The replay checks every output by independent polynomial substitution and verifies the unrestricted normal rank.

If both actions are nontrivial, the involution commutes with the order-three automorphism and hence fixes each of its two source fixed points. Each coordinate must then be a single monomial or zero: the two exponents in any repeated order-three character have opposite parities. The overlap consists of the nine rational [coordinate-monomial cubics](monomial-twisted-cubics.md). The counts above already subtract all duplicates.

## Why the six rank drops give no surface of deformations

Let $J$ be the full 19-by-24 differential of the binary parametrization, so every plane and span motion is included. On the six exceptional curves its order-three character ranks are $(7,5,5)$, and the target lies in the surjective block of rank seven. Four independent infinitesimal frame changes are removed by choosing four coefficient pivots. This leaves 20 parameters, 19 equations and rank 17. After eliminating 17 linear coordinates, the tangent space has three coordinates. Project the protected Hessian on those directions into the two-dimensional cokernel. Up to scale and the chosen coordinates the two quadratic initial equations at every one of the six curves are
$$
 v_0^2+v_1v_2=0,\qquad v_2^2-6v_0v_1=0.
$$
Their gcd is one. Their projective intersection consists of four geometric points: on $v_1=1$ one has $v_2=-v_0^2$ and $v_0(v_0^3-6)=0$, and there is no point with $v_1=0$. Thus the tangent cone has dimension at most one. The 19 equations in the smooth 20-dimensional frame slice give dimension at least one. At all remaining 36 distinct curves, rank 19 gives smooth local dimension one directly. The local fiber-dimension bound persists on a neighborhood in the relative Hilbert scheme by upper semicontinuity, so a characteristic-zero two-dimensional component cannot specialize through one of these good embedded points.

A general twisted cubic at which the target cylinder can be nonzero must pass a stronger test than the presence of extra tangent directions. The six curves exhibit the distinction even when the full tangent dimension is three.

## Reproduction

```sh
python diagonal_cubic_charts.py > diagonal-curves
python equivariant_twisted_cubics.py > order-three-curves
python twisted_cubic_jets.py < order-three-curves
c++ -std=c++17 -O3 involution_cubics.cpp -o involution_scan
./involution_scan > order-two-curves
python involution_cubic_replay.py < order-two-curves
```

Prepared with OpenAI Codex assistance for the cyclic-triple-residual research branch.
