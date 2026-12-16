# An actual genus-16 multisection on the protected member

We can transfer one of the [degree-twelve curves](cyclic-genus-four.md) on the exact target to the pair space. The normalized multisection has genus 16 and degree 12 over the pair parameter. The local family of smooth-source maps to the pair space has dimension exactly **one**, even allowing the map to cease to be presented by the distinguished root. This is a local bound at the selected lift. The original embedded genus-four curve has an extra obstructed tangent in its full Hilbert scheme. We are computing a different map germ here.

## A presentation over the exact target

Use the displayed Hensel lift of $W,Q,R,S$ in the [genus-four note](cyclic-genus-four.md#the-lift-and-the-orbit-count). Write $R_b$ for its quadratic $R$. The quotient by $\gamma$ is the conic $m^2=Q(a,b)$, parametrized over an unramified lift by reducing to
$$
            a=s^2+3t^2,\qquad b=s^2-3t^2,\qquad m=st
$$
at five. Indeed $Q=3(a^2-b^2)$ there and $36=1$ modulo five. This parametrization lifts, for example by lifting the invertible change of basis of a nondegenerate quadratic form since 2 is a unit. Put
$$
 D=W(a,b),\quad v=R_b(a,b),\quad T=S(a,b),\quad x=ma,\quad y=mb .
$$
In the notation of [the trigonal construction](cyclic-quartic-multisection.md), $U=1,L_0=m,B=D^2,W_{\rm root}=Dm^3,R=uw=Dm$. The four base rows have degree four, $m$ degree two and $D$ degree six. In the chart $s=1$ the [replay](cyclic_quartic_exact.js) gives
$$
 D=1+3t^6,\qquad (v,T,x,y)=(2t^4,3,t+3t^3,t+2t^3)\pmod 5.
$$
These rows span the same space as $1,t,t^3,t^4$ and give an embedding, as is seen on the two affine charts. Define $J=T^3+vxy,K=kJ$. The pair parameter is denoted by $\alpha$ to avoid confusion with the conic coordinates. The equation is
$$
               (\alpha^2-1)(Dm^3\alpha+D^2)+K\alpha^2=0 .
$$
It has bidegree $(12,3)$. At five $D$ is squarefree and coprime to $mJ$. Also $D^2-m^6$ is squarefree and coprime to $DmJ$. Here and below assertions about the reduction are for homogeneous forms, including infinity.

The preceding discriminant proof applies with $X=D,Y=m^3$. The 12 zeros of $D^2-m^6$ each give two simple branch values, and the six zeros of $D$ each give two more. These exhaust the degree 36 after the discriminant is divided by $D^2$. The only singularities are the six ordinary nodes at $D=\alpha=0$, with distinct nonzero slopes. There is no vertical component and decomposition would require at least 12 intersections. This gives a connected normalized curve $\pi:\Sigma\to\mathbb P^1$ of genus $11\cdot 2-6=16$. Its map recording the base and pair parameter is birational onto its image. Reverse incidence and cyclic pullback contain the exact original curve with multiplicity three, together with the other roots once each.

## Projected motions

The [two-sheet argument](cyclic-quartic-multisection.md#why-the-projected-motion-descends) applies with collision divisor $H=2D^2+K-2m^6$. Its 12 points avoid $DmJ=0$ and are simple by reduction. In this case the direct image has generators $1,W_{\rm root}\alpha,D/\alpha$ and splitting degrees $0,-12,-8$. Let $N$ be the normal bundle of the immersed line in the weighted base. Twist its derivative sequence by $-8$ to obtain
$$
       0\longrightarrow\mathcal O(-7)^2
          \longrightarrow\mathcal O(-4)^4\oplus\mathcal O
          \longrightarrow N(-8)\longrightarrow0 .
$$
The 12 Laurent coefficients and one scalar give 13 inputs. The regularity equations have rank 12. Appending the restriction to $H$ of the spatial gradient, with row $(v^5,T^5,x^5,y^5,Dm^5)$ modulo five, raises the rank to 13. Thus $h^0(N(-8))\le1$, $H^0(N(-12))=0$ and the collision restriction is injective on $H^0(N(-8))$. The two choices of the other root over each collision kill the extra normal component. The projection therefore descends to first order even for a varying smooth source.

## The last parameter

The row $R$ has simple roots, so split its deformation as $D'm'$. The six marked zeros and the collisions give divisibility of the binary residual by $D^2 H$ just as before. Here that product has degree 24, the full degree of the residual. Scaling $D'$ and inversely scaling $m'$ changes $B'$ with logarithmic multiplier two, a unit. Thus the residual can be killed. The separated cubic recovers the map from the rows with no further first-order parameters.

The differential of the binary equation on the four quartics, $m,D$ has 25 rows and 30 columns. The replay gives rank 25 already at five. Its smooth germ therefore has dimension five before the four changes of frame. These comprise the three-dimensional projective source group and common weighted scaling, realized by scaling the four quartics by $c$, $D$ by $c^{3/2}$ and $m$ by $c^{1/2}$ locally. Indeed $B,W_{\rm root}$ both scale by $c^3$ and $R$ by $c^2$. The frame action is infinitesimally free by the base embedding. This gives the upper bound one for the actual pair map germ.

It is attained. The open conditions and the construction persist in this smooth binary family. From its pair image one recovers the embedded first line in the weighted base, and then the three pair values over a general point. Their common quartic root is unique since all three pairs contain the same root. This recovers $B$, then $D$ up to sign and $m$ from $R$, up to the frame choices. Consequently the one-dimensional family has one-dimensional image. No alternating trace can be supplied by this germ on the protected member.

~~~sh
node research/cyclic-triple-residual/cyclic_quartic_exact.js
~~~

The finite tests use no dependencies. The original algebraic lift and the nonzero restriction of the protected source also use the genus-four calculation.
