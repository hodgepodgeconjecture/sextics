# Genus-two reductions where the two values of R differ

Work at five on the [marked pair equations](cyclic-quartic-double-unitary.md). Fix the degree-two parameter map $\pi:\Gamma\to\mathbb P^1$ with $z^2=Z$ and the weight-one line bundle $\mathcal L=\pi^*\mathcal O(3)$ in the special fiber. Consider
$$
 X=(v,T,x,y)^t=P(s,t)+c z,\qquad R=st B,\qquad B=b+l z,
$$
where the four entries of $P$ are cubics, $b$ is quartic and $l$ is a **nonzero** linear form. Assume $Z,b,l$ have coefficients in $\mathbb F_5$ with $Z$ squarefree of degree six as a binary form. Allow **arbitrary algebraic coefficients** in $X$ and assume the four rows have no simultaneous zero.

**Result.** The four rows must have rank three in the five-dimensional space of sections. Their image lies in a tangent plane to the Fermat surface at an isotropic point defined over $\mathbb F_{25}$. The projection from that point has a common divisor of degree three before cancellation. There are only 24 possible normalized data for this projection and $B,Z$, of which 12 have symmetric matrices. In all cases $B$ vanishes on both sheets at one of the two marks $s^2=t^2$. The list is necessary and the normalization below need not preserve the higher-order equations.

## Two coefficient filters

Write $m=(s^3,s^2t,st^2,t^3,z)^t$, $X=Lm$, and $G=(L^{[5]})^tL$, where brackets denote entrywise powers. Put $D=(st)^2(s^2+t^2)$. The two surviving equations are
$$
 \sum X_i^6=D(b+l z)^3,\qquad
 T^3+vxy=0 \quad\text{on }\pi^{-1}(s^2=t^2).                  \tag{1}
$$
The first is $m^{[5]t}Gm=D(b+l z)^3$. Scale $B$ to make the first nonzero coefficient of $l$ one, scaling $X$ by a square root of the same scalar. Up to replacing $z$ by $-z$ and scaling $X$ by a sixth root of $-1$, one sign of $b$ suffices for these tests. Indeed the replacement of $z$ followed by negation of $B$ changes only the sign of $b$. All conclusions are invariant under these choices.

With indices $0,\ldots,4$ the coefficient of $z$ requires
$$
 \sum_{i=0}^3 G_{i4}s^{15-5i}t^{5i}
   + Z^2\sum_{j=0}^3 G_{4j}s^{3-j}t^j
       =Dl(3b^2+Zl^2).
$$
The eight displayed columns are independent. A fifth power divisible by $Z^2$ would have fifth root divisible by all six distinct linear factors of $Z$, impossible for a nonzero cubic. Thus the eight entries are over the prime field even though $L$ need not be. Treat the nine coefficients of $b^2$ as additional linear unknowns and test the resulting affine solutions against a list of quartic squares.

For $u=G_{44}$ put
$$
 R_0=Db(b^2+3Zl^2)-uZ^3.
$$
The coefficients of indices $4,9,14$ must vanish. The others give $G_{ij}=[t^{5i+j}]R_0$ on $s=1$, for $i,j<4$. Here are the counts after normalizing.

| Step | Count |
|---|---:|
| Squarefree $Z$ | 60,000 |
| Choices of $Z,l$ | 360,000 |
| Odd equation and square condition | 5,784 |
| Three missing coefficients | 352 |
| Unique $u$ in the prime field | 340 |
| Free $u$ | 12 |

For a free $u$ one must allow the whole algebraic closure. Necessarily
$$
 \det G=0,\qquad G^t\operatorname{adj}(G)^{[5]}=0 .
$$
Indeed in rank four the kernel is that of $L$ and its fifth power is the kernel of $G^t$. Below rank four the adjugate vanishes. In each of the 12 polynomial matrices the gcd of the determinant with the entries of the second matrix is one.

For the 340 constant matrices let $r$ be the rank and $j$ the rank after stacking $G,G^t$ vertically.

| $(r,j)$ | $(5,5)$ | $(4,5)$ | $(3,5)$ | $(3,4)$ | $(4,4)$ | $(2,2)$ |
|---|---:|---:|---:|---:|---:|---:|
| Count | 140 | 128 | 40 | 4 | 4 | 24 |

If $L$ has rank four then $G$ has rank four. In ranks three and four for $G$, $L$ must have the same rank, so $\ker G^t=(\ker G)^{[5]}=\ker G$ since $G$ has prime-field entries. This leaves the last two columns.

## The four independent-row cases

In all four let $g=G_{1:4,1:4}$ include the last four rows and columns, and $U=g^{-1}G_{1:4,:}$. The matrix $g$ is invertible and $G=U^t gU$. Hence $L=K U$ with $(K^{[5]})^tK=g$. Applying Frobenius and transposing gives
$$
 K^{[25]}=K R_1,\qquad R_1=g^{-1}g^t,\qquad R_1^3=I .
$$
Put $c_0=Ue_4$, using zero-based indices. The columns $c_0,R_1c_0,R_1^2c_0$ are independent. At one mark the even part of $Um$ vanishes. At the other it equals a nonzero square root of $Z$ there times $c_0+R_1c_0+3R_1^2c_0$. Both marked values of $Z$ are nonzero squares. Thus for $d=Kc_0$ and $f(x)=x+x^{25}+3x^{625}$ the cubic $\ell=T^3+vxy$ must vanish on
$$
 d,\qquad f(d)+d,\qquad f(d)-d .
$$
All coordinates lie in $\mathbb F_{5^6}$, and $d,d^{[25]},d^{[625]}$ are independent. A zero coordinate of $d$ would force at least two zeros by $\ell(d)=0$, contradicting this independence.

Use a primitive element $\theta$ satisfying $\theta^6=2+2\theta^5$. Represent the 651 classes modulo $\mathbb F_{25}^\times$ by $\theta^i$, and write $a_i,b_i$ for the logarithms of $(f(\theta^i)\pm\theta^i)/\theta^i$ respectively. All are defined. For the four indices $v,T,x,y$ the equations force
$$
 (a_x+a_y,b_x+b_y,x+y)
   =(3a_T-a_v,3b_T-b_v,3T-v)
       \pmod{(15624,15624,651)} .
$$
The first two entries follow by division by the original cubic product, the third from $\ell(d)=0$. The replay sorts the keys for unordered $(x,y)$ and counts matches for every ordered $(T,v)$. This count matrix is the identity. The diagonal match is $x=y=T=v$ in index notation, which would make $d^{[25]}$ proportional to $d$. This excludes all four cases.

## The remaining projection

For each of the 24 remaining matrices the replay recovers $p,V$ binary cubics such that
$$
 J=p+z,\quad B=lJ,\quad p^2-Z=\kappa V^2,\quad
 G=U^t g U,\qquad Um=(V,J)^t
$$
with $\kappa\ne0$, $\gcd(p,V)=1$ and $g$ invertible of size two. In 12 cases $g$ is diagonal, in 12 it is skew-symmetric. The zero of $l$ is one of the marks. The identity $J(p-z)=\kappa V^2$ shows $\operatorname{div}(J)=2\Delta$ for the degree-three divisor $\Delta$ over $V=0$ on the sheet $z=-p$, with multiplicities. Here $p-z$ is a unit. The two rows $V,J$ have common divisor exactly $\Delta$.

If $L$ had rank two, its kernel would equal $\ker G$ and the four rows would all vanish along $\Delta$. Hence $L$ has rank three. Write $H=\operatorname{im}L$. The right radical of the Frobenius pairing on $H$ is $L(\ker G)$, a line spanned by $n$. Since $\ker G=\ker G^t$ is defined over five, this is also the left radical. Thus $H=(n^{[5]})^\perp$ and $H^{[5]}=n^\perp$, so $[n]$ is defined over $\mathbb F_{25}$. The induced two rows on $H/\langle n\rangle$ have kernel $\ker G$ and are a change of basis of $(V,J)$. Equivalently
$$
 X=nN+aV+b'J,\qquad N\in H^0(\Gamma,\mathcal L),
$$
where $a,b'$ lift a basis of the quotient with matrix $g$. In particular $N$ must be a unit along $\Delta$. Eight patterns have a point of $\Delta$ at a mark. This conclusion concerns the residue curve and imposes no such proportionality on a putative lift.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_odd.py"
~~~

The [driver](cyclic_quartic_odd.py) builds the [finite search](cyclic_quartic_odd.cpp) in a temporary directory with C++17. It checks the returned Gram matrices, the free-entry gcds, the degree-six field calculation and the common divisors. The search fixes the stated field of definition of $Z,b,l$ and the special-fiber line bundle. It gives no general bound outside those hypotheses.
