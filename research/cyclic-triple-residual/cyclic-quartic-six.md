# The last six points and the degree-two bound

Together with the [previous two slots](cyclic-quartic-two-slots.md), this calculation excludes all six remaining points on the [collapsed boundary](cyclic-quartic-axes.md). Consequently **the family of minimal degree-two sections on the open of the quartic pair correspondence has dimension at most one** on the protected member. This conclusion concerns sections with $a=s/t$ and quadratic base rows. It does not bound the dimension of families of multisections or prove the absence of a certificate.

Use $v=H=lm,x=\beta H+\omega$, where $\beta^6=-1$, and let $T,y$ be the missing coordinates. Write $s=l+m,t=\xi l+\eta m$, $a=1-\xi^2,c=1-\eta^2$. Here $\xi,\eta$ are general. We have
$$
 M_0=H^6+x^6+T^6+y^6+k T^3 H x y,\quad M_1=Hy^3+T^3 y,\quad M_2=xy,\quad \ell=T^3+Hxy .
$$
Use the [section equation](cyclic-quartic-sections.md#equations) with $k^2(st)^2 J^2$ on the left. A subscript denotes coefficient index in increasing powers of $m$. In particular $x_1$ is a unit with residue $\beta$, $x_0=\omega_0$, $D_0=\xi^2(1+\xi^2)$. The valuation satisfies $\nu(k)=1$. Use
$$
 e=\nu(X_0)\le f=\nu(X_2),\quad h=\nu(b_1),\quad
 p=\min(h-e,e),\quad t_1=\nu(T_1),\quad u=\nu(b_0).
$$
Here $X_i$ denotes the whole column of base coefficients. By the [axis bound](cyclic-quartic-axes.md) $e\ge1/2$. As before $u\ge2e,\nu(b_2)\ge2f,h\ge e+1/3$. Thus $R_0=\xi b_0$ and all other coefficients of $R$ have order at least $e+p$. Leading vectors at the two ends at scale $e$ are confined to the slots $T,y$. Their $y$ slots are in the ratio $c/a$ if nonzero. Use infinity as the valuation of zero. All equations comparing initial terms below are in the associated graded ring, identifying units with their residues.

## Initial orders

If the first direction is nonisotropic, the constant equation gives $u=2e$ and position 2 gives $p\ge1/2$. Indeed below that bound $3D_0 b_0 b_1^2$ alone would have order below $1+4e$ and $6e$. If the first direction is isotropic both slots are nonzero, $u>2e$, and position 2 still gives $u+2h\ge1+4e$ when $h<e+1/2$. Consequently the cubic in position 1 always has order at least $5e+1/2$.

The marks give $\nu(y_1)\ge\min(3t_1,e)$. If $T_0$ has order $e$, then $t_1\ge1/2$. As in the preceding proof, for $t_1<1/2$ position 5 gives $\nu(\omega_0)\ge e+\min(5t_1,1)$ and position 1 at $5e+t_1$ leaves just $6 T_0^5 T_1$. When $t_1\ge1/2$ we have $\nu(\omega_0),\nu(\omega_2)\ge e+1$ by positions 5 and 7.

In the isotropic case with $e>1/2$ the only term on the left of position 2 at $1+4e$ is $k\beta T_0^3 y_0$. Hence $h<e+1/2$ since $u>2e$. But then in position 3 the cubic has order $3h<3e+3/2$ and the left side has higher order. For the mixed sextic the required central slot costs at least $1/2$ in addition to the three endpoint slots. For $kR M_1$ use $u>2e$ and the orders of $T_1,y_1$. In $kR^2 xy$ use $1+2h+e>3h$ and $1+u+h+1/2>3h$. The pure terms and the squared mark also have greater order. At equality $e=1/2$ this last position still gives $h\ge1$ in the isotropic case.

## The case with a leading T slot

Assume $\nu(T_0)=e$. The same argument will apply with the ends exchanged if $f=e$ and only the other end has this property. Write
$$
 d=\nu(y_0)-e,\qquad q=\min(t_1,p)\ge1/2.
$$
We claim
$$
                 d\ge2p-1,\qquad t_1\ge p.                  \tag{2}
$$
The claim already holds if $e=1/2$. Otherwise we are in the nonisotropic case. First the marks give
$$
 \nu(y_1),\nu(y_2)\ge U=\min(3q,e+d),
$$
since the values of $y$ at the two marks have order at least $3q$ and the middle and last coefficients can be recovered from them and $y_0$. Also $\nu(\omega_0),\nu(\omega_2)\ge e+q$. To see the stronger bound when $q>1$, compare indices 5 and 7 again. The $T,y$ terms need one endpoint and five middle slots or at least two endpoints. In $kT^3 Hxy$ at least one endpoint and one further small slot are needed. In $kR M_1,kR^2 M_2$ use $\nu(R)\ge e+q$. In $k^2(st)^2\ell^2/A^2$ the coefficients of $\ell$ near the first end have lower bounds $3e,2e+q,e,q$ through index 3, and the analogous bounds hold at the other end. The pure $x$ terms besides the linear change have at least two endpoint factors.

Here are details of the next two estimates. At index 2 measure valuation in excess of $1+4e$. The term $k\beta T_0^3 y_0$ has excess $d$ up to replacing the unit $x_1$ by its residue. The other terms have the following lower bounds.

| Terms | Lower bound on excess |
|---|---|
| Cubic and the pure cross products | $2q-1$ |
| Remaining pure terms and the change using $x_0$ in the mixed sextic | $2q$ |
| $kR H y^3$ | $\min(U+2d,q+3d)$ |
| $kR T^3 y$ | $2q$ |
| $kR^2 xy$ | $\min(U,q+d,2q)$ |
| Squared marking term | $1+\min(d,2q)$ |

For example $[m^2]\ell$ on $l=1$ has order at least $e+\min(d,2q)$ and $[m]\ell$ has order at least $2e+q$. In the table $kR T^3 y$ with $R_0$ requires two small middle slots or an additional endpoint, and with $R_1$ it requires one more small slot. Thus $d<2q-1$ is impossible. Now $U\ge3q-1$. At index 1 the pure $T$ term has valuation $5e+t_1$. The $y$ term has order at least $5e+5d+U$, and the $x$ term at least $5e+5q$. The mixed terms have order greater than $5e+q$ by the same slot counts, including $kR_0 y_0^3$ with excess $1+3d$ over $5e$ and $kR_0^2 y_0$ with excess $1+d$. If $t_1<p$ then $U>q$ since $e>q$, and the cubic has order at least $5e+p$. This proves (2).

### When the middle coefficient of B has smaller order

Suppose $p<e$. Then $h=e+p$, $U>3p-1$ and $u=2e$. Indices 1 and 2 now force $t_1=p$ and $d=2p-1$ by the preceding comparisons. At index 3 the only contribution on the left at $3e+3p$ is $3 k\beta T_0^2 T_1 y_0$. In detail, the other term with $y_1$ has order at least $1+3e+U$, and a term with $x_0$ gains $p$ in addition to the two small slots required. The pure terms have order at least $1+3e+3p$. For $R H y^3$ the lower bounds beyond $3e$ are $2U+d,p+U+2d,e+p+3d$ according to the index of $R$, also allowing the term with $y_2$ at excess $2e+2d$. For $R T^3 y$ these bounds are at least $3p$, using $e>p$. For $R^2 xy$ they are at least $\min(p+U,2p+d,3p)$. Each of these bounds exceeds $3p-1$. In the squared marking term use the bounds $3e,2e+p,e+d,\min(3p,U)$ on the first four coefficients of $\ell$.

Thus the equations are
$$
 3D_0 b_0^2 b_1=T_0^5 T_1,\quad 3D_0 b_0 b_1^2=k\beta T_0^3 y_0,
 \quad D_0 b_1^3=3k\beta T_0^2 T_1 y_0 .
$$
They imply $T_1=-T_0 b_1/b_0$, $3D_0 b_0^3=-T_0^6$ and $k\beta y_0=-T_0 T_1^2$. If $p>1/2$, then $d>0$ and the constant equation gives $D_0 b_0^3=T_0^6$, impossible.

If $p=1/2$, index 4 at $2+2e$ requires
$$
 3k\beta T_1^2 T_0 y_0 + k^2 (\xi/a)^2\beta^2 y_0^2=0 .
$$
Indeed $\nu(y_1)>1/2$, $\nu(T_1)=1/2$, $\nu(\omega_0)\ge e+1$, and $3h>2+2e$. In $R M_1$ the middle coefficient of $M_1$ has order greater than one, its index 3 has order greater than $e+1/2$, and all lower indices have at least two endpoint factors. In $R^2 xy$ the term with $R_1^2$ still needs a positive-order coefficient of $xy$. The squared mark contributes via $[m^2]\ell$ with leading term $\beta y_0$. The equation would give $(\xi/a)^2=3$, impossible at a general endpoint.

### When all coefficients of B have order at least twice e

For $p=e$ take $\nu(\lambda)=e$. We have $T=O(\lambda)$, $y=O(\lambda^3/k)$ by (2) and the marks. Write $V=\overline{T/\lambda}$ and $\overline{k y/\lambda^3}=Z A$ with $Z$ a scalar. The latter form follows by the marks since $3e-1<3e$. The whole equation forces $\nu(\omega)\ge6e$ by the linear term of $x^6+H^6$. In fact $kR M_1$ and $kR^2 M_2$ have order greater than $6e$ and all terms other than the paired pure sum have order at least $6e$. Divide by $\lambda^6$ modulo $H^5 S_2$. The result is exactly the [limiting equation](cyclic-quartic-limit.md) with $r=\beta Z$, $d$ there the coefficient of the reduction of $y^6/\lambda^6$ along $A^6$, and $B$ there equal to $\overline{B/\lambda^2}$. Indeed $\overline{kJ/\lambda^3}=\beta Z H^2$.

The lemma gives $Z=0$ and thus zero sixth-power coefficient as well. It forces $V$ proportional to $H$ or zero, impossible since $\nu(T_0)=e$. This completes the leading $T$ case.

## Both leading vectors in the y slot

Now $\nu(y_0)=\nu(y_2)=e$ and $\nu(T_0),\nu(T_2)>e$, by the marks and the preceding cases. We have $u=\nu(b_2)=2e$. For $e=1/2$, $h\ge1$ and positions $0,2,10,12$ at order three match the four outside entries of a multiple of $A^6$. Indeed at index 2 the term $k\beta T_0^3 y_0$ has higher order, and the other mixed terms require a small middle slot or a higher coefficient of $R$. This contradicts [axis test 1](cyclic-quartic-axes.md#three-tests-at-general-axes). For $e>1/2$ the same index 2 comparison at $1+4e$ forces $p>1/2$.

Write $d=\nu(T_0)-e>0$, $U'=\min(3t_1,e)$, $w'=\min(5t_1,1)$. We have $\nu(y_1)\ge U'$ with equality for $3t_1<e$, by the marks, and $\nu(\omega_0)\ge e+w'$ by index 5. If $t_1\le1/6$, comparing index 1 at orders above $5e$ gives $5d+t_1=3t_1$, since the cubic has excess at least $p$ and the terms with a five have excess at least one.

Compare index 4 in excess of $1+2e$. The squared marking term has excess exactly one with leading coefficient from $\beta y_0$. The mixed sextic has a term $3k\beta T_1^2 T_0 y_0$ of excess $2t_1+d$. The following bounds record the other possibilities.

| Terms | Lower bound on excess |
|---|---|
| Pure | $\min(4U',2d+4t_1,2w',2e)$ |
| Other mixed sextic terms | $\min(t_1+2d+U',3t_1+w',2e)$ |
| $kR M_1$ | $\min(3U',3t_1+U',p+2U',p+3t_1,p+2t_1+d+U',e+p,2e)$ |
| $kR^2 M_2$ and cubic | $\min(2p,e+3p-1)$ |

For $t_1\le1/6$ the forced $d=2t_1/5$ leaves just the indicated mixed term at its order, impossible. For $t_1>1/6$ the table forces
$$
                       1/6<t_1<1/2,\qquad d=1-2t_1.
$$
In fact the other terms have excess greater than one or greater than $2t_1+d$ when that is smaller. This comparison applies at both ends.

We finish by bounding $p$. If $t_1<1/3$ we have $p\le3t_1$. Otherwise $e\ge p>3t_1$, and at index 1 the $y$ term alone has excess $3t_1<1$ over $5e$, since $5d+t_1=5-9t_1>3t_1$.

If $t_1\ge1/3$, index 3 in excess of $1+3e$ contains the term $3k\beta T_1 T_0^2 y_0$ with excess $2-3t_1\le1$. The cubic has excess at least $3p-1$. The only other term potentially at or below $2-3t_1$ is $k\xi b_0 T_1^3 y_0$ at $t_1=1/3$. Indeed $U'>1/2$, $w'=1$, so the terms from $R H y^3$ have excess at least $\min(2U',p+U',e+p,2e)>1$, and the terms from $R^2 xy$ gain at least $\min(2p,p+U')>1$. The other terms from $R T^3 y$ require an extra $d$ and a $y_1$ in place of a middle $T$, or a higher coefficient of $R$, or a further pair of endpoint slots. In the mixed sextic $3d+U'>2d+t_1$. For the squared mark the product of indices 0 and 3 of $\ell$ has order greater than $3e$, as does the product of indices 1 and 2.

Thus $p\le1-t_1$ unless $t_1=1/3$ and $p>2/3$. In this exception both ends obey the leading equations
$$
 3\beta T_1 T_0^2 + \xi b_0 T_1^3=0,\qquad
 3\beta T_1^2 T_0 + k(\xi/a)^2\beta^2 y_0=0,\qquad D_0 b_0^3=y_0^6
$$
and their reversals. The first two give $\xi b_0/y_0^2=-\beta^3 k^2(\xi/a)^4/(3T_1^6)$. The constant equations therefore require equal values at $\xi,\eta$ of the nonconstant function $(z+1/z)(z/(1-z^2))^{12}$. This is impossible.

Finally compare index 2 above $1+4e$ at excess $2p-1$. Apart from the cubic and the pure cross product, all excesses are strictly larger. For clarity, the mixed sextic has excess at least the minimum of $3d,w'+2d+t_1,w'+3d+U'$. The pure terms with a five have bounds $2U',2w',2d+2t_1$. Terms with $R$ or $R^2$ have bounds at least $\min(U',p,2t_1+d,1)$, and the squared mark gains one. When $t_1<1/3$ use $p\le3t_1<1$ and $3d>1$. When $t_1\ge1/3$ use $p\le1-t_1$, so $2p-1\le d<3d$ and $p\le2/3$. If $p<e$ the cubic is alone at this order, a contradiction. If $p=e$, at both ends the cross products must match the cubic at $6e$. Together with the two constant terms this is once more the excluded ratio in axis test 1.

This proves the degree-two bound. The new elimination in this step is in the limiting equation. All estimates allow ramification.
