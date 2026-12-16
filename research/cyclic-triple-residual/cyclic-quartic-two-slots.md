# The two missing slots x and v

Use the [18-point setup](cyclic-quartic-axes.md), now with $e\ge1/2$. We eliminate **both $z=x$ and $z=v$**, where $z$ denotes the base slot missing besides $T$. Choose $j=y=H=lm$ and $i=\beta H+\omega$, $\beta^6=-1$. To avoid confusion with the base coordinates, write $s=l+m,t=\xi l+\eta m$ and $a=1-\xi^2,c=1-\eta^2$. The pair $(\xi,\eta)$ is general. In this chart
$$
 M_0=H^6+i^6+T^6+z^6+k T^3 z i H,\qquad
 M_1=\begin{cases}iH^3+T^3H&z=x,\\ z H^3+T^3H&z=v,\end{cases}
 \qquad M_2=\begin{cases}zH&z=x,\\iH&z=v.\end{cases}
$$
We use $\nu(5)=1$ and the [section identity](cyclic-quartic-sections.md#equations) with $k^2(st)^2J^2$ on the left. A subscript $0,1,2$ on a quadratic denotes its coefficients in the axes $l,m$, in that order. Write $u=\nu(b_0)\ge2e$, $h=\nu(b_1)\ge e+1/3$, $\nu(b_2)\ge2f\ge2e$. The endpoint vectors at scale $e$ lie in the slots $T,z$, and their $z$ coordinates are in the ratio $c/a$ when nonzero. Denote the first such vector by $n$.

## Comparing the low indices

The constant coefficient gives $u=2e$ exactly when $F_0(n)\ne0$. In that case index 2 gives $h\ge e+1/2$. Otherwise $3D_0 b_0 b_1^2$ has valuation below both $6e$ and $1+4e$ and is the only term at that valuation. Here $D_0=\xi^2(1+\xi^2)$. In the nonisotropic case index 3 divided at order $1+3e$ forces the $z$ coordinate of $n$ to vanish for $z=v$. Indeed the only possible term is $k\xi b_0 z_0$. All central slots of $T,z$ reduce to zero and the $T^3H$ term has higher order. The cubic has valuation at least $3e+3/2$. For $z=x$ index 4 at $1+2e$ already forces $u>2e$, since $M_1(p)\ne0$ and $Q_p=0$ on the two slots.

Thus either $n$ is isotropic with both slots nonzero, or $z=v$ and only its $T$ slot is nonzero. In particular $\nu(T_0)=e$. Put $\tau=\nu(T_1)$. We have
$$
 \tau\ge1/2,\qquad \nu(z_1)\ge\min(3\tau,e),\qquad
 \nu(\omega_0)\ge e+1 .
$$
For the second inequality use $\ell(P)=O(5^e)$ from the marks, where $P$ is the middle column. If $\tau<1/2$, index 5 gives $\nu(\omega_0)\ge\min(5\tau+e,1+e,3\nu(B))$ as before. In index 1 the cubic has valuation at least $5e+1/2$ in the nonisotropic case. For the isotropic case, if $h<e+1/2$ then index 2 requires $u+2h\ge1+4e$ since $h<2e$. Hence $2u+h\ge 2+8e-3h>5e+1/2$ as well. Thus at order $5e+\tau$ only $6T_0^5 T_1$ could occur, impossible. This gives the first inequality and index 5 now gives the third. The same argument at index 7 bounds $\omega_2$ by at least $e+1$ in valuation.

These comparisons use that terms carrying $k$ at indices $1,2,3,4$ have valuation at least $1+5e,1+4e,1+3e,1+2e$ respectively. For $R$ use $\nu(R_0)\ge2e$ and $\nu(R_j)>e$ at all other indices. The term with $k^2$ gains an additional one, by replacing $J^2$ locally by $\ell(X)^2/A^2$. In the pure sixth powers the index 2 cross product has order at least $6e$, and terms at indices 3 and 4 have a factor of five.

## Above one half, isotropic case

Let $e>1/2$ and $F_0(n)=0$. At index 2 the only term on the left of order $1+4e$ is $k\beta T_0^3 z_0$. Indeed $u>2e$ and the pure terms of quadratic type gain from their middle factors or from $\omega_0$. Thus
$$
                     u+2h=1+4e,\qquad h<e+1/2 .
$$
In particular $h<2e$. If $z=x$, index 3 of the cubic has order $3h<3e+3/2$. Every term on the left has strictly greater order. In $k T^3 z i H$ at least one middle factor of $T,z$ or one extra $\omega_0$ is needed. In $kR M_1$ use $\nu(\omega_0)\ge e+1$, $\tau\ge1/2$ and the bounds on $R_0,R_1$. For $kR^2 zH$ the possible terms have orders at least $1+2h+e$ or $1+u+h+1/2$. Both exceed $3h$.

If $z=v$, compare index 4 at $1+h+e$. The contribution $k\xi b_1 z_0$ is nonzero to leading order. The cubic has order at least $3h>1+h+e$ since $2h\ge2e+2/3>1+e$. The other terms have higher order. In particular $1+u+\nu(z_1)>1+h+e$, and the term with $R^2$ has order at least $1+2h$. This completes the isotropic case above one half.

## Above one half, single direction

It remains here to take $z=v$, $\nu(z_0)>e$, $u=2e$. At index 2 the term $k\beta\xi^2 b_0^2$ from $kR^2 iH$ is now the unique contribution on the left at $1+4e$. Thus $h=e+1/2<2e$. At index 3 the cubic has order $3h$. On the left the term $k\xi b_0 z_0$ is the only possible one through that order. In particular $\nu(z_1)\ge\min(3/2,e)>1/2$ and all contributions from $k T^3 z i H$ have order greater than $3e+3/2$, using $\nu(z_0)>e$. Hence $\nu(z_0)=e+1/2$.

The marks now give $\nu(z_1),\nu(z_2)>1$. Indeed the two values of $z$ have valuation at least $3/2$ there, its first coefficient has valuation greater than one, and the two remaining coefficients are recovered by an invertible two-by-two system. At index 4 the terms of order $2+2e$ are just $k\xi b_1 z_0$ and $k\beta\xi^2 b_1^2$. For the squared marking term, the coefficient of index 2 in $\ell$ has valuation strictly greater than $e$ by the estimates on $z_0,T_1,\omega_0$. The lower indices have valuations at least $3e,2e$, while index 3 has positive valuation. This suffices for the strict bound at index 4. The cubic has valuation at least $3h>2+2e$.

In the associated graded ring the three equations are therefore
$$
 3D_0 b_0 b_1^2=k\beta\xi^2 b_0^2,\qquad
 D_0 b_1^3=k\xi b_0 z_0,\qquad
 \xi b_1 z_0+\beta\xi^2 b_1^2=0.
$$
The last two give $D_0 b_1^2=-k\beta\xi^2 b_0$, incompatible with the first since $-3\ne1$ in the residue field.

## Equality at one half

First suppose $n$ is isotropic. Both endpoint vectors are nonzero by the marks, and the same reasoning at the other end gives isotropy there. For $z=x$ this follows directly from index 4, and for $z=v$ a nonisotropic end with $z$ slot nonzero fails at index 3. Hence $\nu(b_0),\nu(b_2)>1$. Also $h\ge1$. If $h<1$, in the $z=x$ case index 3 of the cubic has valuation $3h<3$ and no match, as above. In the $z=v$ case index 4 has the sole leading term $k\xi b_1 z_0$ of order $1+h+e$, again as above.

At scale $e$ the reduction of $z$ is a nonzero multiple of $A$. Its middle slot is nonzero for general endpoints. At order three positions 1 and 11 give
$$
                     [n,P_*]=[m',P_*]=0,
$$
with $m'$ the other endpoint vector and $P_*$ the reduction of $(T_1,z_1)$ at scale $e$. Here the cubic has higher order at both positions and the terms with $k$ have order at least $1+5e$. The two isotropic directions must therefore coincide. Their cross product at position 2 vanishes. At this position the cubic still has order greater than three, leaving only $k\beta T_0^3 z_0$ at order three, impossible.

Finally take $z=v$ and $n$ in the $T$ direction. We have $u=1,h\ge1$ and all coefficients of $z$ have valuation greater than $1/2$ by the marks. At order three modulo $H^5 S_2$ only $T^6$ and the cubic can occur together with a possible $kR z H^3$ term. In particular the squared marking term has higher order since $\nu(\ell)>1/2$. If $\nu(z)\le1$ its leading form is proportional to $A$ by the marks. The product with $kR H^3$ cannot occur below order three by the nonzero index 3. At order three [test 2](cyclic-quartic-axes.md#three-tests-at-general-axes) forces the leading $B$ to be proportional to $st$. As in the preceding calculation the outside positions cannot be those of a sixth power at general endpoints. This finishes both cases.

The remaining six points have $T=y=0$, $x^6=-v^6$. The [last calculation](cyclic-quartic-six.md) treats them separately.
