# No surface at the twelve symmetric patterns

On the [protected member](../../data/cyclic-triple-residual/instance.rec), every characteristic-zero component in the marked pair chart through one of the 12 symmetric [genus-two reductions](cyclic-quartic-odd.md) has dimension at most **one**. This includes changes of the cover, the line bundle and the marked map, and arbitrary ramification. The field assumptions in the projection calculation apply to the initial point only. Nearby specializations need not retain those assumptions.

The proof uses the eight-dimensional [unmarked germ](cyclic-quartic-radical.md). It combines a condition along the *moving* degree-three divisor with the four marked evaluations. It also finishes the six exceptional directions at a mark left by the [calculation through 125](cyclic-quartic-radical-lift.md). The 12 skew patterns have extra tangent directions and are outside this result.

## Working on the whole special fiber germ

Over an algebraic closure in characteristic five write $\mathcal D=\mathcal O(\Delta)$ and choose the identification $\mathcal D^2=\mathcal L$ for which $W^2=J$, with $W$ vanishing on $\Delta$. Put $U=V/W$, so $U^2=(p-z)/\kappa$. Here $U,W$ denote sections of $\mathcal D$ only in this note. They form a base-point-free basis by the common-divisor result and Riemann–Roch.

Near the given point every unmarked special-fiber map has
$$
 X=nN+h(aU+bW),\qquad R=h^2 S,\qquad S=\epsilon stl ,
$$
where $\epsilon=\pm1$, $h$ is the canonical section of $\mathcal O(E)$ for a moving effective divisor $E$ of degree three, and $N$ is a section of $\mathcal D(E)$, a unit along $E$. Initially $E=\Delta$ and $h=W$. We work after choosing the local scales. The cover and the stripped rows are fixed. These formulas exhaust the germ by the tangent calculation. They also apply on an open neighborhood in the smooth special fiber, since the family is étale there after the frame choices.

To bound a horizontal component it suffices to bound the dimension of its special fiber near the point. One can take the flat closure of the component in the finite-type local presentation. A component of dimension at least two in the generic fiber through the point would give a special component of dimension at least two there by the dimension formula over the DVR. At its general point take a DVR specializing to it, extending the residue field if necessary. For example normalize the closure above the generic point of that special component. Thus all first divided tests must hold at the general moving datum. This argument allows arbitrary positive valuation of five. The same tests at the initial point follow by a trait through it or by closedness of the divided conditions after eliminating unit pivots.

## The two lowest coefficients

Use the coefficients $\beta,\delta,\zeta,\chi,\omega$ of the [local calculation](cyclic-quartic-radical.md#the-first-local-obstruction-on-the-fixed-member). For a vector $w\in H$ let $\beta(w),\delta(w),\omega(w)$ denote their versions with $a$ replaced by $w$. Put
$$
 L=\beta(aU+bW)+\chi S,\qquad
 M=\delta(aU+bW)+\omega(aU+bW)S .
$$
They are fixed sections of $\mathcal D^2,\mathcal D^3$. The first one expands as
$$
 L=\beta U^2+\zeta UW+\gamma W^2+\chi S,\qquad \gamma=\beta(b).
$$

Modulo the fourth power of the ideal of $E$ the first divided equation is
$$
 N^5 Y+h^2 N^4 L+h^3 N^3 M=0,                                 \tag{1}
$$
for a section $Y$ of $\mathcal D(E)$. This follows from the same lifting of the stripped triple and moving divisor as at the initial point. All variations other than the transverse section and the displayed error vanish along $4E$. In particular $Y$ vanishes along $2E$. If it is nonzero, its line bundle must equal $\mathcal O(2E)$ since both have degree six. Thus $E\in|\mathcal D|$. If it is zero, then $L$ vanishes along $E$.

For both the 3,180 regular flags and the 222 flags in the second case with $\zeta\ne0$, $L$ is a nonzero section. In the first case its restriction to $\Delta$ is nonzero. In the second $L=W(\zeta U+\gamma W)$ with $\zeta\ne0$. The degree-three subdivisors of a fixed nonzero section form a finite set on the reduced level. Therefore either the divisor is fixed, or it moves in the pencil $|\mathcal D|$.

### Effect of the marks

At a mark off $E$ the cubic equation gives only finitely many choices for $N$ at that point. Indeed the projective line in the tangent plane through $[n]$ in the indicated quotient direction cannot be contained in $\ell=T^3+vxy=0$. Any line on this cubic is a coordinate line $T=i=0$ with $i$ one of $v,x,y$. Otherwise on the line $T$ would be nonzero and each of $v,x,y$ proportional to it by factorization. If an isotropic point lies on a coordinate line, the line meets its Hermitian tangent plane only at that point, since the pairing on the coordinate two-space is nondegenerate. This proves the finiteness assertion also when the leading coefficient of the cubic in $N$ is zero.

If $E$ is fixed in this germ it equals $\Delta$. For the regular flags (1) gives an affine plane of possible $N$ with directions $L,J$, as in the local calculation. More explicitly $Y=mW^2$ and $N=\alpha L+W Z_1$, $\alpha=-1/m$. The next coefficient gives $Z_1 L=M$ on $\Delta$, fixing $Z_1$ modulo $W$ because $U$ is a unit there and $L|_\Delta$ is nonzero. In the other 222 cases the directions are $V,J$ since $\zeta N+L_1$ vanishes on $\Delta$ in the notation of the local calculation. At least one mark has $J\ne0$ and lies off $\Delta$. Thus the dimension in either case is at most one.

### A moving pencil

Suppose now $E$ varies. At a general value write $h=W-qU$, with $q$ varying, and identify $\mathcal D(E)$ with $\mathcal D^2$. We may assume $E$ avoids all marks and $L$ does not vanish identically on it. Then $Y=m h^2$, $m\ne0$. As above,
$$
 N=\alpha L+h Z_1,\qquad Z_1 L=M \quad\text{on }E,
 \qquad Z_1\in\langle U,W\rangle .
$$
On this divisor $W=qU$, and $U^2,S$ remain independent on $E$ by openness from $q=0$, where this was checked on the binary cubics modulo $V$. Comparing coefficients gives the necessary polynomial identity
$$
 \boxed{\quad \beta(a+q b)\,\omega(a+q b)=\chi\,\delta(a+q b).\quad}       \tag{2}
$$
The directions of variation for $N$ with $E$ fixed are $L,h^2$, since $Z_1$ is determined modulo $h$.

For a surface, at a general $q$ the four marked evaluations of these two directions must have rank at most one by the preceding finiteness argument. The evaluations of $h^2$ as $q$ varies span dimension at least two. Indeed the evaluations of $UW=V$ and $W^2=J$ are independent, as checked for every pattern. Hence **$L$ must vanish at all four marks**. In the 222 cases this is impossible by $\zeta\ne0$ and the same independence.

For the regular flags the [replay](cyclic_quartic_moving_divisor.py) checks (2) at four distinct values, sufficient since the degree is at most three. Exactly 240 of the 3,180 flags satisfy it. This test is independent of representatives. Replacing a direction $w$ by $w+c n$ adds $4c\beta(w)$ to $\delta(w)$ and $4c\chi$ to $\omega(w)$. Rescaling the two basis vectors reparametrizes the pencil and gives a common factor in the identity.

For each survivor use both signs and all 36 pairs of scalars on $a,b$ realizing the prescribed diagonal entries of the Gram matrix. This exhausts the choices since each quotient line is fixed and a norm equation has six solutions. Changing $n$ by a scalar scales the entire quadratic expression $L$ by its fourth power. Adding radical multiples to the two vectors does not affect $L$. In all 12 patterns the resulting $L$ has a nonzero marked evaluation. This excludes a surface for the two nonexceptional cases.

## The last six exceptional directions at a mark

The [previous test](cyclic-quartic-radical-lift.md) leaves only $x=N,y=\eta N,T=A V,v=C'J$ at four patterns among the exceptional flags. For a moving divisor the last two rows are $AhU,C'hW$. Now in (1) the term in $h^2$ is zero. Thus $Y$ vanishes along $3E$ and is zero by degree. The coefficient of $h^3$ is a nonzero multiple of $S W$ after removing units, from $R v y^3$. All other divided terms vanish along $4E$. Since $S$ is a unit along the original divisor and hence nearby, $W$ vanishes along $E$. This forces $E=\Delta$.

One marked point lies on $\Delta$. The three other evaluations are independent on $H^0(\mathcal L)$, since there is one point on one fiber and two distinct points on the other. They have finitely many choices and the directions left for $N$ are $d s,d t$. On the conjugate of the point on $\Delta$, $V=0$ and $J\ne0$, so $\ell=0$ gives $N=0$. At the point on $\Delta$, $N$ is a unit. The coefficient of $z$ in $N$ is therefore nonzero.

At the fixed divisor the two remaining unmarked tests use the projection $P$ of the [precision-25 calculation](cyclic-quartic-radical-lift.md#the-two-remaining-equations). Up to nonzero scalar factors the four mixed contributions are
$$
 P(J V^3 N^2),\quad P(R V^3 N),\quad
 P(R J N^3),\quad P(R^2 N^2).
$$
The pure Fermat error can be made independent of $N$ by lifting $\eta$ as a sixth root of $-1$. In the two free parameters the cubic homogeneous part of the pair of equations is nonzero of rank one. Take a linear combination killing it. The replay checks that this combination kills the quadratic parts of the first and last contributions. In the cubic contribution the same combination kills the polar terms with the four ordinary binary basis sections of $N$. This leaves the polar term for $z$, multiplied by a nonzero constant since its coefficient in $N$ is nonzero. The resulting binary quadratic and the original nonzero cubic have Sylvester matrix of rank five in each pattern. They have no common point at infinity. Consequently the two affine equations have at most finitely many common zeros, including over algebraically closed extensions.

This gives a zero-dimensional bound in these six directions. Together with the previous exclusions and the pencil argument it proves the stated dimension bound through all twelve symmetric patterns. It is a local bound for the stated smooth-source reductions. It leaves open other charts, bad reductions and the protected certificate.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_radical.py"
python "$d/cyclic_quartic_radical_lift.py"
python "$d/cyclic_quartic_moving_divisor.py"
~~~

The finite checks are executable. The geometric and deformation arguments remain subject to mathematical review and have not been formalized in Lean.
