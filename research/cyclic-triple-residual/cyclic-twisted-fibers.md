# Fixed poles in degree three

**Result.** The [degree-three, one-simple-pole system](cyclic-twisted-cubic.md) has total dimension at most one on the exact member. Together with the [degree-two calculation](cyclic-twisted-pole.md) this covers every nonconstant ratio map defined on $E_c$ with just one simple pole of $\xi$. The proofs are mathematical arguments with [polynomial and finite checks](cyclic_twisted_cubic.py), pending review.

The [degeneration in $c$](cyclic-twisted-cubic.md) excludes dominance over the pair $(c,R)$. Here we bound the dimensions of the exceptional fibers. All parameters are in characteristic zero. Use the [divided equation](cyclic-twisted-pole.md#1-the-three-dimension-tests) with $Z$ a single zero of $D$, $R\ne Z$ and $\deg\mathcal B=3$. Write
$$
 \mathscr A(U)=\kappa y(C(U)x+J(U)w),\qquad
 \mathscr B(U)=\kappa(a^2xyw^2+ab y^3w).
$$
Thus the equation is $H(U)+\mathscr A(U)/\xi+\mathscr B(U)/\xi^2+D/\xi^3=0$. The sum $b_0$ of the bundle in the elliptic group satisfies $2b_0=R-Z$. Use a flex as origin throughout.

## 1. Bounds at fixed data

Fix $c,Z,R,\mathcal B$. A positive-dimensional affine solution set has projective boundary. Follow an arc to a boundary point. Use $\rho U=P_s h_s+Q_s f_s+N_s n_s\to P h$ as in the [moving frame proof](cyclic-twisted-cubic.md#3-an-unbounded-arc-must-approach-a-point-of-contact-six), now with $c,\xi$ fixed. Here $H(P)=0$, $Q_s$ is tangent, $N_s$ transverse, $H(Q_0)\ne0$, $r=|\rho|$ and $F=\|f_s\|$. The very same estimate on an open away from $Z$ gives
$$
 \|n_s\|=O(r^2),\qquad |H_i(s)|F^i=O(r^2),\quad
 H_i(s)=[z^{6-i}]H(P_s z+Q_s),\quad 2\le i\le6 .                  \tag{1}
$$
In particular the coefficient of $\rho^2$ gives a meromorphic identity
$$
 h^5 n+\sum_{i\ge2} u_i h^{6-i} f_*^i+h^4\mathscr A(P)/\xi=0,        \tag{2}
$$
where $n$ absorbs the transverse coefficient, $f_*$ is the leading section of $f_s$ if present, and $u_i$ includes the corresponding scale. A nonzero $f_*$ is independent of $h$. All comparisons may be made after a finite base change. The terms of (2) are regular apart from the possible pole of $\mathscr A(P)/\xi$ at $Z$.

### Bounded tangent component in the affine triple

When $F=O(r)$, put $\phi=\lim f_s/\rho$. Then
$$
                  h\mid \mathscr A(P)/\xi+H_2(0)\phi^2 .            \tag{3}
$$
In particular $\mathscr A(P)(Z)=0$. Every zero of $h$ outside $Z,R$ gives a [vertical line](cyclic-twisted-limits.md#2-lines-in-a-fixed-direction-of-the-last-three-coordinates), including repeated zeros. Indeed take points approaching the zero with $h_s=\rho z$ and pass to the limit. At a zero of $h$ at $R$ the divided equation places the limiting affine line in the cone $H=0$. Thus $\phi$ vanishes at such a zero at $R$, and likewise at every radial line.

At fixed $c$, the line test leaves only finitely many possible locations away from $Z,R$, independently of $P$. For general $P$ only the radial directions $y=D=0$ could occur, and all other $P$ belong to a finite set with finitely many directions each. Also $P$ itself belongs to a finite set by $\mathscr A(P)(Z)=0$, unless $y(Z)=0$.

For this exception $c^2=-1$ and $D$ vanishes triply at $Z$. The order-two term after multiplying the equation by $\xi^3$ forces $a(Z)=0$ for the affine triple. Suppose $a(P)\ne0$. Then $h(Z)=0$. Choose points tending to $Z$ with affine $a$ equal to one in a fixed local frame. They exist by the zeros of the normalized first entry minus $\rho$, and miss $Z$. The other entries stay bounded since $F=O(r)$ and $a(P)\ne0$. Now $a^2 xyw^2/\xi^2$ diverges, and every other term of the divided equation stays bounded. Thus $a(P)=0$, again a finite set.

### Unbounded tangent component

When $F/r\to\infty$, $P$ is a flex by (1). Every zero of $h$ other than $Z$ is a zero of $f_*$. To see this evaluate at a nearby zero of $h_s$ and divide the affine equation by $(F/r)^6$. All the divided coefficients are regular there and $H(Q_0)\ne0$.

The largest index $i_0$ surviving in (2), if present, is $2$, $3$ or $6$. At contact three this follows from $H_3(0)\ne0$. At contact six use $P_s=(1,b_s,t_s)$, $Q_s=(0,1,dt_s/db_s)$. The estimates $H_2(s)\sim15 b_s^4$, $H_i(s)=O(|b_s|^{6-i})$ for $3\le i\le6$, and $H_6(0)=1$ give the assertion by comparing $|b_s|$ with $F$.

Let $T\ne Z$ be a zero of $h$ of order $e$ where $\mathscr A(P)/\xi$ is a unit. Put $d_*=\operatorname{ord}_T f_*\ge1$. We need $d_*<e$ to cancel the term of order $4e$ in (2). The largest surviving index then gives the unique smallest tangent order and
$$
                        i_0(e-d_*)=2e .
$$
For $e\le2$ this is impossible. For $e=3$ independence forces $d_*=1$, so $i_0=3$ and the contact is three. This case requires $D(T)=0$. Indeed $\xi$ is a unit and the [local cubic calculation](cyclic-twisted-limits.md#can-the-tangent-part-be-larger) applies unchanged after absorbing $\sqrt{\xi}$ in the frame. Briefly $F^3$ has order $r^2$. Use $l=f_s/\rho$ in that frame. The three nearby roots of $h_s$ have bounded $l$ by $H(Q_0)\ne0$. Factoring at those roots gives a limiting cubic $p(l)$ for $h_s/\rho$. The equation for $Pp(l)+Q_0l$ has degree twelve with simple nonzero leading solution $H_3(0)+\mathscr A(P)(T)p_3=0$. Degrees eleven and nine force $p_2=p_0=0$ respectively. Its constant term gives $D(T)=0$.

Consequently at any fixed $c$ the zeros of $h$ in both cases are supported on $R$ and a finite set independent of $R$. At fixed data the boundary is finite, proving dimension at most one. For general $R$ at fixed $c$ there can be no boundary, since the sum of those three zeros would be a fixed point plus an integer multiple of $R$, incompatible with $2b_0=R-Z$. This proves dimension at most one over each fixed $c$, allowing $R$ to vary.

It remains to exclude any boundary for **general $c$ at every fixed $R$**. In the rest of the proof $Z$ is either one of the nine simple zeros $\mathcal N$ of $D$ or a flex in $\mathcal W$ where $D$ vanishes triply.

## 2. When the quartic coefficient has a pole

If $Z\in\mathcal N$ and $h(Z)\ne0$, equation (2) forces $\mathscr A(P)(Z)=0$. The double pole of the divided equation also gives $\mathscr B(P)(Z)=0$ by multiplying by $\xi^2$, evaluating at $Z$, and taking the highest homogeneous part. This would be a radial line at $Z$, impossible by the general-$c$ line test. If $h(Z)=0$ and $F=O(r)$ we get the same radial line by taking points near $Z$ with $\xi h_s^2=\rho^2 z^2$ for a fixed $z\ne0$. The tangent and normal parts in the actual coordinates tend to zero after multiplication by $\sqrt{\xi}$. Thus for $Z\in\mathcal N$ only the case $F/r\to\infty$ needs further attention.

For every flex $P$, $\mathscr A(P)(Z)\ne0$ at $Z\in\mathcal N$ for general $c$. This follows because $x/w$ varies there and $C,J$ have no common zero. For $Z\in\mathcal W$ the same nonvanishing holds at every contact-three flex, since $C(P)\ne0$ by the [flex calculation](cyclic-twisted-limits.md#2-lines-in-a-fixed-direction-of-the-last-three-coordinates). We treat all these cases together.

Equation (2) forces $h(Z)=0$. If its multiplicity is $e$, the perturbation has order $4e-1$. Thus $d_*=\operatorname{ord}_Z f_*<e$ and
$$
                        i_0(e-d_*)=2e+1 .
$$
The only possibility is $e=1,d_*=0,i_0=3$. In particular the contact is three, $F^3$ is of order $r^2$ and $h_s$ has a nearby simple root. In a coordinate vanishing at $Z$ that root is $O(F)$. Otherwise, at the root the norm of the actual tangent part is of order $\sqrt{|\xi|}F/r\to\infty$ with leading direction $Q_0$, contrary to $H(Q_0)\ne0$.

Rescale the local coordinate by $F$ and call the new variable $z$. The normalized triple divided by $F$ tends to an affine linear vector with nonzero slope along $P$ and nonzero transverse-to-$P$ component along $Q_0$. Also $\xi F^2/\rho^2$ tends to a nonzero constant times $z$. Absorbing scales, the limiting identity is
$$
 z^2 H(U)+z\mathscr A(U)(Z)+\mathscr B(U)(Z)=0,\qquad
 U=qPz+V,\quad q\ne0 ,                                             \tag{4}
$$
where $V$ is tangent and independent of $P$. Here we used $D(Z)=0$ and divided by $z$.

At $Z\in\mathcal W$ this forces a common factor of the residual cubic and $C$ on the tangent line. Indeed $zH(U)$ is proportional to $C(U)$ and $H(U)$ has degree three. This contradicts the coprimality in the flex calculation.

For $Z\in\mathcal N$, the direction $[x:y:w]$ ranges densely on the irreducible sextic $x^6+y^6+w^6=0$ as $c$ varies. Only finitely many exceptional directions can occur in (4), as follows. Use $H_i$ for the coefficients of $H(Pz+V)$ and $\mathscr A_i$ for the corresponding coefficients of the quartic, starting at index zero. Degrees five and four in (4) give
$$
              q=-H_3/\mathscr A_0,\qquad H_4/H_3=\mathscr A_1/\mathscr A_0 .
$$
Writing $V=\mu(Q_0+\lambda P)$ with $\mu\ne0$, the two ratios change from their values at $Q_0$ by multiplying by $\mu$ after adding $3\lambda$ and $4\lambda$, respectively. Hence $[V]$ is determined by $w/x$. But $\mathscr B(V)(Z)=0$ requires $a(V)=0$ or $b(V)/a(V)=-xw/y^2$. The latter is not a function of $w/x$ on the sextic, since multiplying $y$ by a sixth root can change it.

If $a(V)=0$, $a(P)=0$ is impossible since then the tangent changes $a$. Otherwise $[V]$ is fixed and $[C:J]$ must have zero derivative on the tangent for $\mathscr A_1/\mathscr A_0$ to be constant. For $P=(1,b,t)$ with $bt\ne0$ this fails by the gcd in the replay. For $t=0$ take $Q_0=(0,0,1)$. Degree two would require
$$
        \mathscr A_0^2 H(Q_0)-H_3\mathscr A_0\mathscr A_3+
                        H_3^2\mathscr B(P)=0
$$
using $Q_0$ for the coefficients. This quartic is nonzero, as seen at $w=0$ where it is $\kappa^2 b^2 x^2 y^2(1-\kappa)$. It cannot vanish on the sextic. This completes (4).

## 3. A pole over a base flex with large tangent component

Now $Z\in\mathcal W$. If $F/r\to\infty$, only a contact-six point remains. In its frame $P=(1,0,t)$ and
$$
 \operatorname{div}(\mathscr A(P)/\xi)=\mathcal Y+\mathcal W-Z+R .
$$
Suppose first that $h$ misses $Z$. Every zero of $h$ belongs to $f_*$, forcing $h$ to have a triple zero at $T$ and $f_*$ a simple zero there. In (2) the sixth term would have order six, strictly smallest, so it is absent. The second term, if present, has order fourteen. Thus $\mathscr A(P)/\xi$ must vanish at least twice at $T$. This requires $T=R$ a flex, giving $2b_0=6T=0$ and $R=Z$, impossible.

Suppose $h(Z)=0$ with multiplicity $e$. Here $\mathscr A(P)/\xi$ is a unit, so $i_0(e-d_*)=2e$ with $d_*=\operatorname{ord}_Z f_*$. Index six is impossible by independence, since it would require $e=3,d_*=2$. Thus $i_0=2,d_*=0$. This requires $|b_s|/F\to\infty$ and $r$ of order $|b_s|^2 F$. Put
$$
                   \delta=\rho/b_s^3,\qquad
                   f_s/(\delta b_s)\longrightarrow f_0,\qquad l=f_0(Z)\ne0 .
$$
Then $\delta\to0$. Work in a frame with $w$ a local coordinate at $Z$ and $N_s=(0,0,1)$. For any fixed generic scalar $p$, at each nearby solution of $h_s=\delta p$ the affine triple satisfies
$$
  a=p/b_s^3,\quad b=(p+l+o(1))/b_s^2,\quad
  d=t_s p/b_s^3+(dt_s/db_s)(l+o(1))/b_s^2+O(r).
$$
Multiply the divided equation by $b_s^{12}$. The terms regular at $Z$ tend to a polynomial
$$
             K(p)=(p+l)^6-p^6-6p^5l+\gamma p^4
$$
for a constant $\gamma$. Indeed use $1+t_s^6+\kappa t_s^3=-b_s^6$ and its derivative for $H$, and $g=yw/\xi$ for the quartic. The transverse error after scaling is $O(r/|b_s|^3)=O(|\delta|)$. The only singular terms come from $f=xy/\xi$ and $k=y^3w/\xi^2$, both with simple poles. Together they give
$$
                (b_s/w)\big(\eta(p+l)p^3+o(1)\big),\qquad \eta\ne0 ,
$$
since $1+t^3\ne0$. The $k$ contribution inside parentheses is $O(b_s^6)$. Hence
$$
                  w/b_s\longrightarrow J_0(p)=-\eta(p+l)p^3/K(p) .
$$
The reduced rational function has degree at least three since $K(0)=l^6\ne0$. In particular the limiting values vary. Points chosen for generic $p$ miss $w=0$ by the nonzero polar coefficient.

This would give a polynomial left inverse to $J_0$. Indeed write $h_s$ as a unit times a monic degree-$e$ polynomial in $w$ near $Z$. Evaluate that polynomial at $w=b_s z$ and divide by $\delta$. Taking $e+1$ generic $p$ with distinct $J_0(p)$ gives bounded coefficients with limits by interpolation, since the unit tends to a fixed nonzero value. The limit times that unit must send $J_0(p)$ to $p$ for every generic $p$, impossible by degrees.

## 4. Bounded tangent component at a base flex

Let $Z\in\mathcal W$ and $F=O(r)$. Equation (3) requires $C(P)=0$, so $a(P)d(P)\ne0$ and $\mathscr A(P)/\xi$ has the same divisor as in Section 3.

If $h(Z)=0$, (3) requires a nonflex with $\phi(Z)\ne0$. In particular $b(P)\ne0$. Use points with $h_s=\rho z$ near $Z$. Multiply the divided equation by $w$ before taking the limit. Its polar part forces the whole line $Pz+Q_0\phi(Z)$ to lie on
$$
                     b(a^3+d^3+\nu a)=0,\qquad \nu\ne0 .
$$
This is impossible. On the line the variable $a$ is nonconstant, $b$ is not identically zero and $d$ is affine linear in $a$. Comparing the cubic and quadratic coefficients would force $d$ proportional to $a$, leaving $\nu a$.

Thus $h$ misses $Z$. Away from $R$ its zeros must be in $\mathcal W-Z$ or $\mathcal Y$ by the line test. The latter require $b(P)=0$. All are simple by (3), since at radial lines $\phi$ vanishes and at the other lines $H_2(0)=0$. At $R$ a zero is likewise simple unless $R$ belongs to one of these triples, because $\phi(R)=0$ whenever $h(R)=0$. In particular $R$ is a flex. Indeed if its multiplicity among the three zeros is zero or one, the group equation $2b_0=R-Z$ forces this, and a higher multiplicity already requires it. A triple at $R$ would force $R=Z$.

Choose $Z$ as origin. For a nonflex $P$ the three zeros must be among the two remaining points of $\mathcal W$ and $R$, allowing $R$ twice if it is in $\mathcal W\cup\mathcal Y$. For a contact-six point (3) requires a sub-divisor of $\mathcal Y+\mathcal W-Z+R$. Enumerate these divisors in the flex group $(\mathbb Z/3)^2$ subject to twice their sum being $R$. The [replay](cyclic_twisted_cubic.py) gives no nonflex case and every remaining divisor contains a simple point of $\mathcal Y$ different from $R$.

At that point the [local simple-zero test](cyclic-twisted-limits.md#at-a-zero-of-y) still applies. Here is the detail for a general degree-three bundle. Use $x=1$, take the actual coordinate $z=\sqrt{\xi}\,a$ and write $y=\lambda+\rho' z+O(r^2)$ with $|\rho'|$ of order $r$. This holds by the simple zero and inversion at the nearby root. After subtracting $b_s z,t_s z$, the other two coordinates are analytic functions of $y$ with bounded derivatives, by (1), $F=O(r)$ and the unit $\sqrt{\xi}$. Thus
$$
         \sqrt{\xi}\, b=B_0 z+g'+O(r^2),\qquad
         \sqrt{\xi}\, d=T_0 z+e'+O(r^2) .
$$
The constant and linear correction terms are absorbed in the displayed coefficients. The vertical line gives $B_0,e'\to0$, $T_0\to t$ and $g'\to g_0$ with $g_0^6=-D(1,0,w_0)\ne0$. Degrees one, two, three and five to first order in $\max(|B_0|,|e'|,|\lambda|,|\rho'|)$ have the same invertible matrix as in the [degree-two replay](cyclic_twisted_pole.py). This is the final contradiction.

We have shown finiteness at every fixed pole for general $c$, and dimension at most one over every fixed $c$. Together with failure of dominance this proves the result. This does not treat higher pole degree, ratios defined on a further cover or varying $c$ along a curve.
