# A logarithmic vector field and moving residue test

**Equivalence for review at the protected coefficient.** In three spatial variables there is a polynomial division problem with a condition on the residues at the factors of one auxiliary polynomial $H$. A solution gives the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term), through the [wedge criterion on the lines](cyclic-prym-wave-lines.md#the-product-and-the-converse). Conversely, if the protected certificate exists, one can use a single squarefree $H$ of weighted degree at most **56,337,120** for all 26 targets. This bounds only $H$ in the spatial variables. There is no bound here on extensions, base dependence, wedge witnesses or the denominator in the protected certificate.

Even unconditionally one can satisfy the polynomial identities with holomorphic residues. The remaining problem is to put the residue classes in the image of a cup product. This criterion allows one-forms moving along the line-parameter curve. It also permits constructions by differentiation in the two base variables. We give a working universal example and a partial construction at the protected coefficients. The [replay](cyclic_prym_wave_log_lift.py) checks exact specializations and signs. No protected certificate is asserted. Prepared with OpenAI Codex assistance.

## The test

Use the [Jacobian notation](cyclic-prym-wave-jacobian.md#the-test), including $K=\overline{\mathbb C(z,A)}$, $k=5/7$, $w=z^2-4$, $D=w-4ak^2$, $A=ak^2w/D$, $h=1+2k/w$, $\theta^6=a^4(1+4a)^5D^3$ and
$$
 \begin{aligned}
 q&=x^6+t^6+y^6-zR^3+kR^2xy+ktRy^3+(k^2/w)x^2t^2y^2+Ay^2(R+hxt)^2,\\
 \mu&=dz\wedge da/\theta=(\partial_Aa)\,dz\wedge dA/\theta .
 \end{aligned}
$$
For $P$ take any nonzero **constant** linear combination of the 26 polynomials $P_N$ of weight five. For instance one can try $xt^4$. Work in $K[x,t,y,R]$ with weights $(1,1,1,2)$. Use the general line on a [seed component](cyclic-prym-wave-lines.md#two-seeds), with $y=1$, $x=st+c$, $R=r(t)$, $B=b(t)$, $B^3=q$.

Take a squarefree polynomial $H$ of weight $n>0$, with restriction $H_\ell$ to the line of degree $n$, simple roots and coprime to $br$. Seek
$$
  W=\sum_{i=x,t,y,R,z,A} W_i\partial_i,\qquad
  \boxed{\qquad Wq=HP+Cq,\qquad WH\in(H).\qquad}                     \tag{1}
$$
The weights of the entries are $n,n,n,n+1,n-1,n-1$ and that of $C$ is $n-1$. Use the unique extensions of the base derivations. One may require $W_z=W_A=0$.

At $y=1$ take the vector with entries in the order $x,t,R,z,A$
$$
   v=H^{-1}(W_x-xW_y,\ W_t-tW_y,\ W_R-2RW_y,\ W_z,\ W_A).
$$
On $B^3=q$ use the four-form
$$
              \Xi=\frac{\iota_v(dx\wedge dt\wedge dR\wedge\mu)}{3B^2}.
$$
It has logarithmic poles at the general points above $H=0$ by (1). Write $\alpha$ for its residue on each such component, with the logarithmic differential on the left. Take a finite base field of definition, enlarging as needed. Use **absolute** forms over $\mathbb C$ on these four-dimensional components.

* Require each $\alpha$ to extend holomorphically to a smooth projective model.
* For each, require $[\alpha]\in H^1(E)\wedge H^2(E)$, meaning the span of products in $H^3(E)$ for the algebraic closure $E$ of the component's function field. These groups use the Kähler differential complex over $\mathbb C$.

Thus one can use closed algebraic forms with arbitrary poles and allow an exact summand in the second requirement. Alternatively it suffices to exhibit an equality of forms with a sum of wedges of closed forms after a finite cover, regular where used on the moving intersections below. We will use the two stated requirements for the equivalence.

### Testing closedness before factoring

Write $g=(\partial_A a)/\theta$ and $J_H=WH/H$. There is a single polynomial test for closedness of **all** the residues,
$$
  \boxed{\quad
  \delta=\sum_{i=x,t,y,R,z,A}\partial_i W_i
          +\frac{W_z g_z+W_A g_A}{g}-J_H-\frac23 C=0 .\quad}           \tag{2}
$$
Indeed for $\mathcal V=dx\wedge dt\wedge dR\wedge\mu/(3B^2)$ on the affine chart, direct differentiation gives
$$
                    d\Xi=\left(\frac{\delta}{H}-\frac{2P}{3q}\right)\mathcal V .
$$
The spatial affine divergence of $Hv$ differs from the homogeneous spatial divergence by $-(n+4)W_y$. The logarithmic derivatives of $H,q$ in the affine coordinates restore $nW_y+4W_y$ by Euler's identity. Residue commutes with differentiation up to sign. Since $\mathcal V$ has no zero or pole at the general points above $H$, closedness is equivalent to $H\mid\delta$. But $\delta$ has weight $n-1$. This proves (2). It tests the first differential obstruction, leaving the wedge condition and the use of the forms at moving intersections to be checked.

## Evaluation by moving points

The sum of evaluations of the residues, counting the roots of $H_\ell$ on the moving line, is **exactly** $\Omega_P$ from [the seven equations](cyclic-prym-wave-lines.md#the-seven-equations). Here evaluation pulls a form back by the moving intersection, including the variation of the root.

Indeed put $d=q_R$, $L=t+c_s$, with subscripts $s,z,A$ on the line data denoting partial derivatives at fixed $t$. Pull $\Xi$ back by the incidence. Its coefficient of $ds\wedge dt\wedge\mu$ is $G/(3b^2)$ with
$$
 \begin{aligned}
 G={}&L(v_R-r_t v_t-r_zv_z-r_Av_A)\\
     &-r_s(v_x-sv_t-c_zv_z-c_Av_A).
 \end{aligned}
$$
Euler's identity gives $vq=P+(C-6W_y)q/H$. Differentiating $b^3=q$ in $s,t,z,A$ gives
$$
                   dG\equiv L\,vq\equiv LP\pmod{b^2}.
$$
For example $d r_s\equiv-Lq_x$ and $d r_A\equiv-q_A-c_A q_x$. The sum of residues of $G\,dt/(3b^2)$ at $b=0$ therefore gives the coefficient of $\Omega_P$ by [the cylinder formula (5)](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective). There is no pole at infinity. Indeed $HG$ has degree at most $n+2$, including the term from $W_y$ since $L(2r-tr_t)-(x-st)r_s$ has degree at most two. At each root of $H_\ell$, taking the residue with $dt$ on the left gives the opposite sign to the order $ds\wedge dt$. The residue theorem proves the evaluation formula.

By [strictness and bottom weights](cyclic-prym-wedge.md#necessity-and-arbitrary-poles), the two requirements on $\alpha$ give an equality of holomorphic forms on a smooth projective finite cover in the sense of function fields. The same proof works in dimension four, using injectivity on type $(3,0)$ upon restriction to a dense open. The intersection is in the smooth locus of the component by simplicity and $b\ne0$. A resolution may be taken unchanged there, and one can lift the intersection through a proper dominating cover after finite extension by taking a closed point in the generic fiber over the intersection. This step matters since restricting from dimension four to three is not an inclusion of function fields. Pulling back the equality and summing proves the wedge test for $\Omega_P$. This proves sufficiency.

## An example with a moving elliptic contribution

Keep the weights and replace $q$ for this example by the family
$$
 H=x-\rho t-\tau y,\qquad q=y^6-zR^3+H G_5,\qquad
 W=y(\rho\partial_x+\partial_t),\qquad P=WG_5 ,
$$
where $G_5$ is arbitrary of weight five and $\rho,\tau$ are constants. Then (1) holds with $C=0$. On $H=0$ at $y=1$ the residue is
$$
               -\frac{dR\wedge\mu}{3B^2}
           =-\frac13\,e^*\eta\wedge\frac{\mu}{Z},\qquad
      Z^3=z,\quad e=(ZR,B),\quad
      \eta=\frac{dp}{B^2}\ \text{ on }\ p^3+B^3=1 .
$$
Both factors are closed. The evaluation is at $t=(\tau-c)/(s-\rho)$, with $c$ itself varying. This gives the direct sufficient form of the test wherever the line conditions hold, without imposing compactness on a choice of $\mu$ for this example.

For a nonzero trace over $\mathbb Q$ use $(\rho,\tau,z,s,c)=(1,0,3,2,0)$ and at $y=1$ use
$$
 r=t+t^2,\qquad b=1+r,\qquad G_5=4t^5+12t^4+15t^3+10t^2+6t+3 .
$$
The Jacobian determinant is $-59049$, $c_s=0$, $r_s(0)=-1/3$. The coefficient of $ds\wedge\mu$ from the intersection is $1/9$, also $-\dot r_2/(3b_2^2)$. Here $r$ vanishes at the intersection, harmless for evaluation without the square-root lift. Étaleness and nonvanishing persist for general coefficients. One can also take $\tau=0$, $\rho^6=-1$, $G_5=(x^6+t^6)/(x-\rho t)$ to include the smooth diagonal threefold. A separate étale example with $br\ne0$ at the intersection gives trace 7 modulo 37. These examples concern the evaluation identity and wedge construction in the displayed families. They give no specialization to the protected member.

### A pencil at the protected member

Write $L_0=y^2(R+hxt)^2$, $q=q_0+A L_0$. Take
$$
               H=q_0+L_0,\qquad W=-(A-1)P\partial_A,\qquad C=-P.
$$
This solves (1) simultaneously for all $P$. At both seeds $H_\ell$ has degree six and six simple roots away from $br=0$. The replay compares the moving sum to both computations at $b=0$ and by linear variation for all labels. For $xt^4$ the traces are 8 and 12 modulo 13 and 19 respectively.

There is a specific defect. At $H=0$, $B^3=(A-1)L_0$. After taking radicals the residue is a three-form in the remaining spatial and $z$ directions with $A$ dependence proportional to
$$
     P(A)\,(A-1)^{1/3} A^{-2/3}
                \left(1+\frac{4(w+k^2)}{k^2w}A\right)^{-5/6}.
$$
This follows by substituting $a=Aw/(k^2(w+4A))$ in $\mu$. Wherever nonzero, that coefficient cannot be constant in $A$ by its fractional order at zero, since $P$ is rational and $H$ independent of $A$. Thus the simple pencil field fails closedness. Corrections by fields with zero target, or a genuinely different moving divisor, are needed.

## Necessity and the spatial bound

We prove that the test with $W_z=W_A=0$ loses no solutions. There are three steps. We realize the symbols by regular forms on divisors, move those divisors away from the test lines, and solve (1) by the normal sequence. The construction up to the condition on the cup products works unconditionally.

### A common set of divisors

Work first on the ordinary smooth sextic threefold $X_0$ over $K$ defined by
$$
                    F=V^6-q(x,t,y,U^2)=0\quad\text{in }\mathbb P^4 .
$$
Use $R=U^2$, $B=V^2$. As in [the compact image theorem](cyclic-prym-wave-compact.md#symbols-and-the-correspondence), spread out and use smooth projective models of the total spaces over the two-dimensional base. We need a finite list of divisors on $X_0$ and on each a regular relative one-form on its resolution whose Gysin images sum to the class of $4UVP/F^2$ in $H^1(\Omega^2_{X_0})$. We require the forms times $\mu$ to be holomorphic absolute three-forms on projective models, and if there is a certificate, to satisfy the wedge condition.

Start with the holomorphic forms $\Omega_N$ on the threefold of lines. Pull each back to the incidence of the square-root lifts and use the transpose of the cylinder. On the general fiber this is a sum of divisor Gysin maps, tracing the forms along the maps of swept surfaces to their images. A component with lower-dimensional image gives zero, since a two-dimensional cycle mapping into a curve has zero pushforward on the relevant degree by duality. In detail, the pullback of a degree-three class from $X_0$ through the curve is zero. The forms on the divisors have two base factors. Their absolute traces are regular on smooth projective models by the proper correspondence description, and still have both base factors. If there is a certificate, the $\Omega_N$ are sums of wedges on finite covers by the [line criterion](cyclic-prym-wave-lines.md#the-product-and-the-converse). This property passes through the pullbacks and traces, since over a common finite extension the traces become sums over embeddings.

Use the same incidence for all labels. Include the normalization and sign projector of the adjoint $\Gamma^\dagger$. Use normalized trace on the base and the rotation, sheet and $\beta$ projectors of the compact image theorem. These operations still use just conjugates or translates of these surfaces with their forms. They give an **invertible constant** endomorphism of the 26 symbols, after removing the common nonzero normalization in the cylinder formula. Indeed, the input to the transpose is $\Gamma$ of the symbol. The projected result lies in the same constant span by [the compact image theorem](cyclic-prym-wave-compact.md#the-compact-product-test). At a general complex base point the action, after factoring off $\mu$, is the average of transports of $\Gamma^\dagger\Gamma$ compressed to the rotation character. The transports identify fibers by polarized isomorphisms. In this average the scalar factors from the base form cancel those in the projectors because the input is already in the prescribed characters. Each operator before compression is positive definite on the sign-invariant space by [injectivity of the cylinder](cyclic-prym-wave-jacobian.md#why-the-cylinder-is-injective), and the rotation projector is orthogonal. Thus an input killed globally evaluates to zero at all general points. The 26 symbols are independent over the constants, proving the assertion even though their rank at a point is only 20.

Taking constant combinations now gives the desired Gysin images. It is important here to take the combinations and projections with the base factors in place, so that no variable multipliers on absolute closed forms are required.

The reduced union of these swept divisors has ordinary degree at most $34,992$. For detail, take two general hyperplanes in the ordinary coordinates. On $y=1$ solve them for $U,V$ as affine linear functions of $x,t$. To the seven coefficient equations in
$$
                    s,c,r_0,r_1,r_2,b_0,b_1,b_2
$$
add $U^2=r(t),\, V^2=b(t)$ with $x=st+c$. Replace each of the six quadratic coefficients by the square of a new variable plus a general constant. Now the seven equations have degrees at most six in eight variables, and the two additional equations have bidegrees at most $(2,2)$ in these variables and $t$. Every general intersection on each swept divisor has at least one isolated simple preimage before the replacements. Indeed one can work on the étale line locus with the incidence finite étale over a smooth open of the swept divisor and take transverse hyperplane cuts there. The cuts avoid the omitted lower-dimensional sets. This also applies when there are extra components of the equations. The translations give 64 distinct simple preimages of each of the selected solutions. On $\mathbb P^8\times\mathbb P^1$ the coefficient of $X^8T$ in $(6X)^7(2X+2T)^2$ is $6^7\cdot8$. This bounds the number of isolated simple solutions even with excess components, by deformation to general equations of the same multidegrees. Divide by 64. All the conjugate and projected swept surfaces are accounted for in the same equations, including rotation of $b$ and the change $(z,t,R)\mapsto(-z,-t,-R)$.

### Putting the residues in general position

Fix one general test line over $K$ on the required component. Use its lifted curves on $X_0$ and all their translates by $G_0=\mu_2\times\mu_6$ acting on $U,V$. The bad marked points on these curves are those above $br=0$ or infinity.

For a general finite map $f\colon X_0\to\mathbb P^3$ given by four forms of degree $m$, use the residual correspondence $f^*f_*-\mathrm{id}$. It acts by $-1$ on $H^3$ since $H^3(\mathbb P^3)=0$. On a divisor, over its generic point, take the other points of the same fiber and pull and trace the supporting forms there. The map is finite flat and generically étale along each of the finitely many divisors for a general choice. Thus the residual cycle is effective and this procedure computes its action, by the fiber product description of the correspondence. It preserves holomorphicity and the wedge condition on the absolute forms, using projective models and the same trace argument. By the projection formula the degree with multiplicity is multiplied by $6m^3-1$.

First use $m=1$. The residual union $D_1$ meets each test curve in only finitely many points. Indeed for one fixed general point $x_0$ of each curve, the union of lines from $x_0$ to other points of the original divisors has dimension at most three in $\mathbb P^4$ after closure. If $x_0$ is itself on a divisor, a residual diagonal point also requires the center to lie in the tangent hyperplane. A general center avoids all these conditions.

Next use $m=3$. We give the transversality details for the reduced union $D_2$.

* Cubics separate four distinct points, by products of linear forms, and prescribe arbitrary first jets at two distinct points, by multiplying linear forms by a squared linear form vanishing at the other point. Four general cubics have no common zero on $X_0$ and give a finite map by ampleness.
* For $x_0$ on a test curve and $y_0$ on $D_1$, $x_0\ne y_0$, equality $f(x_0)=f(y_0)$ imposes three independent conditions, with $1+2$ point parameters. Thus one can avoid the finite bad set, all $x_0\in D_1$, singular points of $D_1$ at $y_0$ and the nonétale locus at either point. For the last two derivative conditions use the jet interpolation. A residual diagonal over a test point would require ramification at one of finitely many points of $D_1$ on the curves, also avoided.
* On the remaining opens the universal equality incidence is smooth by interpolation. Generic smoothness gives reduced isolated pairs or none for general $f$. Since $f$ is étale at both points this gives transverse intersections with smooth local branches. Two distinct partners for one $x_0$ would impose six conditions with at most five point parameters. Two distinct lifts $x_0,x'_0$ over the same marked parameter on the original line, including the translates, would likewise impose six conditions with at most five point parameters to have both in $D_2$. This uses interpolation at four points for distinct partners or three for a common partner.

After saturating $D_2$ by $G_0$, the reduced union therefore descends to a divisor whose restriction has simple roots on the chosen weighted line, all away from the bad points. This is an open condition and so holds on the general line. The quotient by $G_0$ has coordinates $x,t,y,R$ of weights $1,1,1,2$. Its reduced divisor has a squarefree homogeneous equation $H$ by factoriality of the polynomial ring. The pullback is reduced since no component is a branch divisor. Indeed the divisorial branch loci downstairs $R=0$ and $q=0$ would meet the line at bad points. There is no $y$ factor or degree drop. The cohomological sign changes from the two residual operations cancel. Average the supporting forms in the required characters on this union. This leaves their desired Gysin sum unchanged. Counting degrees gives
$$
                6n\le 34992(6-1)(6\cdot3^3-1)\cdot12
                    =6\cdot56,337,120 .
$$

### From regular forms to a polynomial vector field

On the general ordinary fiber discard a set of codimension at least two so that the divisors above $H$ are disjoint and smooth and the given forms regular there. Denote their union on this open by $D_2'$. Use the residue sequence
$$
      0\longrightarrow\Omega^2\longrightarrow\Omega^2(\log D_2')
        \xrightarrow{\operatorname{Res}}\Omega^1_{D_2'}\longrightarrow0 .
$$
Its connecting homomorphism is Gysin up to a fixed scalar with the chosen conventions. This may be seen locally by lifting a one-form $\gamma$ to $du/u\wedge\tilde\gamma$ for local equation $u$ of the divisor. The boundary is the usual simple-pole representative of the divisor class with coefficient $\gamma$. The normal sequence uses
$$
  0\longrightarrow\Omega^2\simeq T_{X_0}(1)
   \longrightarrow T_{\mathbb P^4}|_{X_0}(1)
   \xrightarrow{\,dF\,} \mathcal O_{X_0}(7)\longrightarrow0.
$$
The double-pole class is the connecting image of $-4UVP$ up to a common nonzero scalar, as in [the local extension argument](cyclic-prym-wave-compact.md#a-local-extension-argument). Scale all the supporting forms once so the two connecting images agree on the open.

Take regular local normal lifts and local logarithmic lifts of the prescribed residues. Under contraction with the adjunction volume the latter are meromorphic tangent fields with at most simple poles and pole numerator tangent to the divisor. The two difference cocycles agree up to a coboundary of regular tangent fields. Thus subtracting the logarithmic lifts from the normal lifts and adjusting by regular tangent fields glues a meromorphic ambient field $\widetilde W$ twisted by $\mathcal O(1)$, with
$$
                          \widetilde W F=-4UVP\quad\text{on }X_0 .
$$
Its pole part gives the desired residues up to the common sign. Multiplication by $H$ gives a regular section extending over the omitted set by normality and local freeness. The Euler sequence and the equation sequence lift this section to five polynomials of degree $n+2$, using $H^1(X_0,\mathcal O(n+1))=0$.

Average with the determinant of the volume included, then reduce powers of $V$ by $V^6=q$. The three components along $x,t,y$ are odd in $U$ with $V$ exponent one modulo six. The $U$ component is even in $U$ with the same $V$ exponent, and the $V$ component is odd in $U$ with exponent two modulo six. Thus
$$
 H\widetilde W_i=4UV W_i\quad(i=x,t,y),\qquad
 H\widetilde W_U=2V W_R,\qquad
 H\widetilde W_V=\tfrac23 U V^2 C .
$$
The normal equation is precisely $Wq=HP+Cq$, an identity since $x,t,y,R$ are independent on the affine cone. Tangency of the pole numerator gives $WH\in(H)$ since $H$ is reduced and the general points have $UV\ne0$. The Euler ambiguity contributes only a multiple of $H$ to tangency. Finally the adjunction volume in the affine chart has denominator $6V^5$ up to sign. The factor $4UV$ followed by $dR=2U\,dU$ gives exactly the denominator $3B^2$ in $\Xi$. With $\mu$ restored, the absolute residue thus pulls back to the prescribed three-form up to a common scalar. Holomorphic extension descends by normalized trace on smooth projective models and the wedge property already allows finite covers. This completes the necessity argument.

## Verification and next construction

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact wave_log_lift; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The checks concern the polynomial computations, line germs, ranks and examples. The equivalence and bound use geometric arguments requiring review. The next constructive question is to build a log field whose residue already has a closed one-form factor. The diagonal example uses a constant elliptic factor in the fiber. The [fixed part calculation](cyclic-prym-wave-jacobian.md#ranks-and-the-fixed-part) indicates why one should allow motion of the two-form along the base as well.
