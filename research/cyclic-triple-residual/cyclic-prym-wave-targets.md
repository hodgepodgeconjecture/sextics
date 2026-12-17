# Explicit compact targets for the full wave equation

**Theorem for review.** At the protected coefficients, the scalar $M$ in [equation (8)](cyclic-prym-wave.md#the-moving-term) is **nonzero** modulo the wave operator and all seven third-order adjoints, even over the algebraic closure of the coefficient field. It belongs to the [26-dimensional compact image](cyclic-prym-wave-inverse.md). We give an explicit basis of that image using just first coefficient derivatives. To obtain the certificate one may target **any nonzero constant combination** of this basis by moving contributions modulo the adjoints.

The construction deforms the equation of the fourfold in 26 directions while preserving a coordinate section. The separate [field calculation](cyclic-prym-pairs.md) allowed arbitrary poles throughout the transfer. Here it is essential to work on proper curves before allowing the moving points. The new step is to blow up the coordinate pencil **before differentiating**. Its Jacobian cancels a pole of the initial form, so the variation passes through both proper surface families.

No moving contribution giving such a target is known here. The [replay](cyclic_prym_wave_targets.py) checks the algebraic identities and a rank on the generic curve. The cohomological arguments require review. Prepared with OpenAI Codex assistance.

## The 26 right sides

Use $k=5/7$ and the notation of [the actual cover](cyclic-prym-wave-descent.md#the-space-and-the-trace). In particular
$$
 \begin{gathered}
 w=z^2-4,\quad D=w-4ak^2,\quad h=a^4(1+4a)^5,\quad
 W^6=hP,\quad P=\operatorname{disc}_R Q/D ,\\
 u=v_{\rm orig}/y,\qquad x=x_{\rm orig}/y,\qquad R=u_{\rm orig}w_{\rm orig}/y^2 .
 \end{gathered}
$$
Write $b=k(wR+(w+2k)ux)$. For each [negative label](cyclic-prym-fixed.md#labels-and-consequences) $N$ with exponents $(i,j,l,p,q,r)$ in record order put $H=R^{\min(i,r)}u^j x^p$. Use the polynomial
$$
 \dot Q_N =
 \begin{cases}
    D H & i=r,\quad l=1,\\
    2abH & i=r,\quad l=4,\\
    2kH(ux+2ak(R+ux)) & i-r=3,\\
    -zkH(ux+2ak(R+ux)) & i-r=-3.
 \end{cases}                                                        \tag{1}
$$
The last two rows necessarily have $l=1$. With $\dot P_N$ denoting the resulting derivative of $P$, the 26 targets are the classes of
$$
               dx\wedge dz\wedge da\ \otimes\
                          \left[-\frac{\dot P_N}{6P}\,\frac{du}{W}\right] .       \tag{2}
$$
Brackets indicate proper curve cohomology. Equivalently, use $m^6=1+x^6,\ Z^3=z,\ \psi=m Z\sqrt D\, h^{1/6}$ and the [wave slots](cyclic-prym-wave-system.md#slots-and-rules). Write
$$
 \frac{\dot Q_N(u=mv,\ R=m^2 r_0/Z)}{D m^6}=\sum_{i',j'}c_{i'j'} r_0^{i'}v^{j'}.
$$
Then (2) is
$$
              \frac{dx\wedge dz\wedge da}{\psi}
                     \ \otimes\ \sum_{i',j'}c_{i'j'} T^1_{i'j'} .                \tag{3}
$$
The weights $2i'+j'$ are at most five. One may use (3) directly in the first-order system, or take its scalar in $K/\mathcal I$ by integration by parts. All coefficients here use the **same** normalization.

## The deformation family

Use original homogeneous variables $(u_0,v_0,T,x_0,y,w_0)$ and
$$
         F_{\epsilon}=F+\epsilon\,yN/T .
$$
One may add the terms for all labels with independent parameters. The perturbations are invariant under the three symmetries. They vanish at $y=0$. Work with one direction at a time. In homogeneous coordinates write $U=u_0^3,\ V=w_0^3,\ R=u_0w_0$ and express
$$
 F_\epsilon=U^2+V^2+L U+E V+M_0
$$
as in [the varying pair](cyclic-prym-pairs.md#a-varying-pair). Write $x_0=xy$, using the pencil coordinate $x$. In the chart $y=1$ put $u=v_0,\ t=T^3$. The deformation adds $\epsilon Ht^{(l-1)/3}$ to precisely one of $M_0,L,E$ according as $i-r$ is $0,3,-3$.

Over $z=j_0+1/j_0,\ s=j_0-1/j_0$ use the pair equation
$$
 G=M_0-zR^3+(L^2-zLE+E^2)/w
      =A_T t^2+B(R)t+C(R),\qquad A_T=1+k^2/w .
$$
The weighted degrees in $R,u$ of $B,C$ are at most two and six with $R$ of weight two. The coefficient $B_1$ of $R$ stays nonzero generically and the top part of $C$ stays $u^6-zR^3$. In fact the variation of $C$ has weight at most five at first order and at most four at second order. These bounds include all cross terms. They follow by splitting the monomials just described. In particular neither $A_T$ nor $D$ changes. Set
$$
              Q_\epsilon=D C+aw B^2,\qquad
              P_\epsilon=\operatorname{disc}_R Q_\epsilon/D .
$$
At zero we have $wB=b$. Direct differentiation gives (1).

We use the [smooth surface models](cyclic-prym-wave-descent.md#surfaces-over-the-xz-plane) over an open in $(x,z,\epsilon)$ containing a general open of the central plane. Shrinking this open is allowed. Here are details of persistence of the models.

* The pair surface remains a smooth sextic in $\mathbb P(1,1,1,2)$ with the same three simple basepoints of the $u$-pencil. Its equation at $y=0$ is unchanged. The corresponding blowup gives the family denoted by $P_S$ at the center.
* For the family $W^6=hP_\epsilon$ write
  $$
     P_\epsilon=\sum_{j'=0}^3 D^{3-j'}(aw)^{j'}C_{j'}(u),\qquad
     C_{j'}=[\lambda^{j'}]\operatorname{disc}_R(C+\lambda B^2).
  $$
  The degree in $\lambda$ is at most three since $B^2$ is a square of a linear polynomial in $R$. Assigning $\lambda$ weight two gives $\deg_u C_{j'}\le12-2j'$. At $u=\infty,D=0$, take weights one and two on $1/u,D$. The initial polynomial for $u^{-12}P_\epsilon$ has weight six and is a cubic in $D,(1/u)^2$ with three distinct nonzero slopes, an open condition checked at the center.
* At finite $u$ translate to the root of $B$. In the [binary cubic discriminant calculation](cyclic-prym-wave-descent.md#vertical-classes-for-the-u-line) the shift of the quadratic coefficient becomes $awB_1^2/D$. The binary change remains invertible. The degree-twelve, squarefreeness and coprimality tests there persist. In particular the discriminant in $a$ is still a unit in the base times a cube with simple underlying roots. This keeps the twelve ordinary cusps and the transversality at the marks. The stated point blowups therefore work in families, étale locally separating the centers. At crossings the residual toric resolutions with the same exponents work relatively as well, using the minimal resolutions, which agree on overlaps. This gives the family denoted by $W_S$ at the center.

## The simple form on the pencil

On an affine open of the $x$-line the blowup of $X_\epsilon$ along $x_0=y=0$ has fibers
$$
           F_\epsilon(u_0,v_0,T,xy,y,w_0)=0
                 \quad\text{in}\quad\mathbb P^4_{u_0,v_0,T,y,w_0}.
$$
Use the smooth proper family over the $(x,\epsilon)$ open containing general $x$ at $\epsilon=0$. For instance at the center the reduction at five is smooth at $x=1$. Let $\Omega_j$ be projective volume on $\mathbb P^j$. Consider the top form at fixed $\epsilon$
$$
                \sigma_\epsilon=dx\wedge\operatorname{Res}
                                 \frac{T\Omega_4}{F_\epsilon}.
$$
It is regular, since the fiber canonical bundle is $\mathcal O(1)$. Up to fixed sign it is the pullback of the simple residue with numerator $T/y$, as substituting $x_0=xy$ contributes $y$ to the volume. Its covariant derivative in $\epsilon$ at zero is therefore, up to sign, the pullback of
$$
                       \alpha_N=\operatorname{Res}\frac{N\Omega_5}{F^2}.        \tag{4}
$$
Indeed differentiating on the pencil gives numerator $-yN$ in the double pole. The pullback of the original double pole has precisely the same factor $y$ up to sign. Residue commutes with this pullback because the inverse image of the divisor is smooth of multiplicity one on our open. The differentiation can be done on tube integrals.

We claim that the two surface correspondences in the direction $L'J^t$ of the [inverse theorem](cyclic-prym-wave-inverse.md#the-two-maps), applied to $\sigma_\epsilon$ starting on the pencil, give a nonzero constant times
$$
                      \frac{dx\wedge dz\wedge da\wedge du}{W}.                 \tag{5}
$$
Here the constant is independent of the deformation and its direction.

First use the pair incidence, now mapping to the pencil. Over the pair surface use
$$
             u_0 w_0=R,\qquad
             u_0^3+j_0 w_0^3+(j_0 L-E)/s=0 .
$$
These equations are homogeneous with $u_0,w_0$ of weight one. They give a finite flat family of length six over the pair surface, also at $R=0$. For example locally in the line bundle the leading forms $u_0w_0,u_0^3+j_0w_0^3$ have no common point at infinity, so the two equations give a finite complete intersection with constant length six. The map to the pencil is everywhere defined, since the pair surface avoids the weighted vertex. The equations land on $X_\epsilon$ by the pair factorization, first on the generic locus and then by closure. At the center this is the restriction of the incidence defining $J^t$, with the map lifted to the blowup.

On top forms use the ordinary trace, then the anti-projection. On $y=1$ the simple residue has numerator $T$ and the [varying-pair calculation](cyclic-prym-pairs.md#a-varying-pair) gives up to a fixed nonzero factor
$$
                  \frac{dx\wedge dz\wedge du}{s}
                        \wedge\frac{T\,dR}{G_T} .
$$
In particular it already has the anti-sign. Next apply the [remaining Prym line](cyclic-prym-traces.md#the-remaining-prym-line). With $g,d,e,\ell,p_a,U',V',\Delta,y_0$ denoting $g,d,e,\ell,p_a,U,V,\Delta,y_0$ in [the curve normalization](cyclic-prym-wave-descent.md#the-correspondence-between-the-surfaces), use $B_1$ in place of $k$ in $\ell$ and use the current $B,C$. The last relative differential with the $1/s$ factor goes to
$$
      -\frac1\rho\frac{d e^2}{gs}
                \frac{\ell y_0 p_a\,da}{2U'V'\Delta}
            =-\frac{c}{\rho}\frac{da}{W},\qquad c^6=16,\quad \rho^6=-432.
$$
The equality uses $W$ as defined by that normalization. Its sixth power remains $hP_\epsilon$ by the same identity, since $p_a=\ell^2 A_T w^2/D^2$ and $\Delta=d^6P_\epsilon/(g^4D^3)$. The auxiliary root $e$ again cancels from the incidence. The two $j_0$ sheets agree, with the normalization by two in $L'$. This proves (5).

The identity on this dense chart is an identity of regular top forms on the indicated opens of the families, including the full proper surface fibers. Indeed on a resolution of a correspondence the pullback is regular. Its proper trace on a smooth variety in equal dimension is regular and agrees with the field trace, by the trace on canonical sheaves or the local ramification orders along divisors. Components of smaller image give zero on top forms by dimension. The equality also identifies the resulting cohomology classes. One can test against compactly supported smooth forms and calculate the integrals on the dense finite locus, since the remaining analytic subsets have measure zero. In particular (5) extends over the proper surfaces. It varies regularly near the central fiber, since its rational formula has no pole along that fiber or along any divisor dominating the parameter.

## Differentiating on the proper surfaces

We detail why the derivative of (5) computes the restriction of $L'J^t\alpha_N$ up to the same conventions.

For the Prym correspondence take the closure of the curve incidence in the relative product of the two proper surface families. At $\epsilon=0$ this specializes to the required correspondence over the common smooth curve open. Indeed there we may use the finite separable algebras of the two traces, shrinking the open by nonvanishings that hold at the generic point of the center. The maps are over the same projective $u$-line. Any extra components at the center, after shrinking $S$, are thus over special $u$-values in the surface fibers. Such a surface correspondence has image on degree two in component classes of the target fibers. The [vertical calculation](cyclic-prym-wave-descent.md#vertical-classes-for-the-u-line) kills these in the primitive character of $W_S$. The same holds in degree four over the affine $S$, by the identification with $H^2(S,R^2)$ in these characters on the source and target in the inverse theorem. We can project throughout, since the simple forms have the specified characters. The first incidence is already flat as described above.

These transfers commute with covariant differentiation. Here is one justification that does not assume the entire open total spaces proper in $\epsilon$. To test a period on the central target, take a relatively compact open in $S$ containing the projection of the cycle, with closure in $S$. Take a similar open of the $x$-line containing the projected closure. For small parameter discs the proper smooth families over these opens admit differentiable identifications in the parameter direction, preserving the bases, by lifting the parameter paths on the proper families. The product correspondences act by constant maps on cohomology under these identifications. In fact their total cycles are proper over their respective targets, and pullback, cup product with the cycle class with support and proper pushforward on that support commute with restriction to a slice. The slice class is the specialization cycle class, by intersection with the parameter divisor. This can also be seen by applying the operations once over the disc to a class transported from the center and restricting the result to each fiber. In using the pencil, its base coordinate is the projection to $x$, so the first correspondence remains proper over the restricted pair family.

Thus period derivatives commute with the transfers. Any special components at zero act trivially on the central input for the derivative by the preceding argument on $S$, which can then be restricted to the smaller analytic opens. This proves the claim by (4) and (5). In particular the comparison holds in degree four on $W_S$, before deleting any moving points of the proper $u$-curves.

Now restrict to the smooth proper $u$-curves over a base open in $(x,z,a)$. The restriction of (5) uses the holomorphic differential $du/W$. Covariant differentiation of this relative class at fixed $u$ gives exactly the bracket in (2). At a simple branch point the resulting differential has at most a double pole with zero residue, as is seen using $W$ as parameter. At infinity the degree bound gives regularity. This is the usual computation of the proper connection by second-kind differentials, obtained for example by differentiating periods on loops avoiding the branch points. The base three-form is unchanged. On the normalized curves the differential $dv/Y$ has zero elliptic trace throughout the deformation, by the invariant map for cubic discriminants and the holomorphic character. Equivalently use the [trace property of the slots](cyclic-prym-wave-system.md#slots-and-rules). Thus projection away from the elliptic line leaves (2) unchanged.

We have proved that (2) represents a fixed nonzero multiple of $r(L'J^t\alpha_N)$. By [the inverse theorem](cyclic-prym-wave-inverse.md#how-to-use-the-result) these classes are a basis of the compact part in question. In particular they are independent over $\mathbb C$ modulo the full adjoint sum with algebraic inputs. A moving sum giving any nonzero combination implies exactness for the corresponding class on $X$ by the [pair transfer](cyclic-prym-pairs.md#transferring-all-the-labels), hence the certificate. Conversely the inverse theorem and the [compact test](cyclic-prym-wave-descent.md#the-space-and-the-trace) give all these combinations with moving terms if the certificate exists.

## Locating the prescribed scalar

Use the [nine-label combination](cyclic-prym-scaling.md#a-factorization-on-the-original-sextic)
$$
           y N_9=T\left(u_0 F_{u_0}-TF_T+
                     6(T^6-(u_0^3+y(u_0w_0+v_0 x_0))^2)\right)
$$
and the base vector field $V_0=-3z\partial_z-6(a+49/25)\partial_a$. Formula (1) summed with these coefficients gives
$$
              \dot Q=V_0Q+R Q_R+6Q,\qquad
              \dot P=V_0P+24P .
$$
For the second equality use $V_0 D=-6D$ and the two homogeneities of the cubic discriminant. The covariant derivative in $V_0$ of $[du/W]$ is represented by $-V_0(hP)/(6hP)$ times the differential, on the **proper** curves as above. Therefore subtracting the connection applied to the contraction of $dx\wedge dz\wedge da$ by $V_0$ times this class leaves a multiplier
$$
       -4-\operatorname{div}V_0+\frac{V_0h}{6h}
           = 5-(a+49/25)h'/h
           = -\frac{400a^2+1739a+196}{25a(1+4a)} .
$$
Consequently the combination (2) for $N_9$ gives exactly $-M/25$ under (3) and scalar reduction. The combination is nonzero by the box basis. This proves $M\notin\mathcal I$.

## Size of the family on one curve

The distinction between relative and total ranks is useful for computations. Over $K$ the 26 vectors in (3) span **eight** relative classes. Indeed (1) uses only the ten coefficients
$$
        u^j\ (0\le j\le4),\quad Ru^j\ (0\le j\le3),\quad R^2 .
$$
For $j=1,3$ the coefficients of $u^j$ and $Ru^{j-1}$ occur in the ratio $(1+2ak)x:2ak$, giving an upper bound of eight. For the lower bound take $x=1,z=3,a=1$ modulo 1009. Work directly with $P$ in $u$ and differentiate the discriminant by interpolation. The three exact columns $6(u^i)'P-u^i P'$ for $0\le i\le2$ have rank three. Adjoining the 26 variations gives rank eleven. The same pole argument as for [the nine derivatives](cyclic-prym-wave.md#the-ten-relative-classes) shows these are all the exact columns at this order. Adjoining the extra variation $\dot Q=D R u^4$ gives rank twelve, filling the trace kernel modulo exacts. Thus the relative rank is eight while the 26 outputs are independent over the constants in the top connection quotient.

## Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs wave_system wave_descent wave_inverse wave_targets; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new replay uses the fixed record to check the nine-label identity, all the first and second order degree bounds, the two coefficient ratios and the relative ranks $3,11,12$. The earlier checks cover the normalizations, the two proper models at the center and the inverse theorem.
