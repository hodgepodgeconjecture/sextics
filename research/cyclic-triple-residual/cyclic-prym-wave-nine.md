# Nine prescribed graphs for the part with zero residues

**Universal lemma for review.** Use the [two charts and first-order system](cyclic-prym-wave-moving.md#the-equations) over $K=\overline{\mathbb C(I,J,z)}$. In the direct coordinate $p$ write
$$
 Y^6=p^2 Q(p)^5,\qquad Q(p)=1+p+Ip^2+Jp^3,\qquad
 \Omega=dI\wedge dJ\wedge dz,\qquad \phi_0=dp/Y,\quad\phi_1=p\,dp/Y.
$$
Suppose $(F+Gp)\Omega\wedge dp/Y$ has a field primitive with **zero relative residues**. This means the three coefficients of its components with two base differentials and a fiber differential are of the second kind on the proper curve. Then $(F,G)$ is a sum of outputs of the first-order system on just
$$
          p=z+i\quad(1\le i\le5),\qquad p^{-1}=z+i\quad(1\le i\le4).
$$
The residues used on these graphs are exact on the point fields. The converse holds too.

We prove the lemma by producing **all** differential equations of order at most two on the relative periods as adjoints of operators from these graphs. The rank check uses a single rational minor of size 17. The arbitrary-residue case still allows further moving points, as in the [full test](cyclic-prym-wave-moving.md#why-moving-poles-suffice). The [protected instance](../../data/cyclic-triple-residual/instance.rec) remains open. Prepared with OpenAI Codex assistance.

## The contact calculation

On either chart use $x,Y_x,Q_x,m,P_1,\ell$ as in the first-order system. Temporarily treat $x$ as independent of $I,J$. Write the two parameters as a column $v$, either $(e,d)^t$ or $(f,d)^t$. Define matrices $M,N$ by
$$
          (A_1,B_1)^t=Mv,\qquad
           \text{output in the }p\text{ frame}=N(r)v .
$$
Here $N$ already includes the reciprocal change when appropriate. Put
$$
  T=NM^{-1},\qquad P_1(x)=\psi_I(x)A_1+\psi_J(x)B_1,\qquad
  U_i=\partial_i+\psi_i\partial_x \quad(i=I,J).
$$
Direct substitution in both charts gives
$$
 \begin{aligned}
  [U_I,U_J]&=\kappa\partial_x,\qquad
      \Delta=4I^3-I^2-18IJ+27J^2+4J,\\
  \kappa&=\frac{x Q_x}{\Delta}\quad\text{direct},&
  \kappa&=-\frac{x Q_x}{J\Delta}\quad\text{reciprocal}.
 \end{aligned}                                                                  \tag{1}
$$
The [replay](cyclic_prym_wave_nine.py) checks the inverses and (1) over the rational function field. All nine graphs meet the nonvanishing open generically.

On a graph use coordinates $I,J,x$ with $x=z+i$, so $\Omega=dI\wedge dJ\wedge dx$. Put $\vartheta=dx-\psi_I dI-\psi_J dJ$. In particular $\vartheta\wedge d\vartheta=-\kappa\Omega$. For $\tau=\tau_I dI+\tau_JdJ$ define
$$
          \widehat\tau=\tau+H_\tau\vartheta,\qquad
          H_\tau=\frac{U_I\tau_J-U_J\tau_I}{\kappa}.
$$
Then $d\widehat\tau(U_I,U_J)=0$. This follows by the bracket formula, and is equivalent to $\vartheta\wedge d\widehat\tau=0$. Thus
$$
                     \iota_R\Omega=Y_x\,d\widehat\tau
$$
gives a solution of the two first-order equations. Indeed the first is $\vartheta(R)=0$ and the second is $\operatorname{div}(R/Y_x)=0$ given the first. The graph residue at $Y_x$ is exactly $d\widehat\tau$. Denote the resulting operator from $(\tau_I,\tau_J)$ to the output by $E$. It has order at most two and is linear. Coefficients, including the value $Y_x$ at the graph, are algebraic in the three base coordinates.

This proves the converse. Given these outputs, start with their pole primitives and subtract exact forms to remove their exact residues as in the [residue adjustment](cyclic-prym-wave-moving.md#adjusting-the-residue-at-a-moving-position). The same reasoning works for any graph solutions with exact residues.

## The adjoint test

Take a column $w=(w_0,w_1)^t$ of test functions. The formal adjoint $E^*$ uses $\Omega$. Write
$$
             \lambda=\lambda_I dI+\lambda_J dJ,\qquad
             (\lambda_I,\lambda_J)^t=Y_x T^t w .
$$
Then
$$
   (w^t E\tau)\Omega=\lambda\wedge d\widehat\tau
      =\widehat\lambda\wedge d\widehat\tau
      \equiv d\widehat\lambda\wedge\tau\pmod{\text{total derivatives}}.
$$
Indeed adding the $\vartheta$ term in the middle has no effect, and one can drop the same kind of term on the right after integration by parts. The two adjoint rows, up to order and sign, can therefore be taken as
$$
        \boxed{\qquad
       \frac{\partial_x\lambda_i-U_i H_\lambda-(\partial_x\psi_i)H_\lambda}
            {Y_x}\qquad(i=I,J).
        \qquad}                                                                 \tag{2}
$$
These are the $dx\wedge di$ coefficients of $d\widehat\lambda$, divided by a nonzero scalar function. For the adjoint itself restore that function. In a row span over $K$ either choice works. In particular the rank calculation needs no radical evaluations.

### Why three dimensions are reserved

Take ordinary local period functions $w_a=\int_\gamma\phi_a$ on a small base open, for locally transported cycles $\gamma$ on the proper curves. Use a common simply connected open where the finitely many algebraic data are single valued and regular. We claim every adjoint just computed annihilates these periods.

Indeed use the [pole primitive (6)](cyclic-prym-wave-moving.md#the-equations) for $E\tau$. On any sufficiently small open, represent a cycle by paths avoiding the finitely many poles and branch points, with the projected paths held fixed. The sheet lifts vary analytically and still close. Integrating the derivative of the primitive over the cycle gives an ordinary base divergence for $w^t E\tau$. More explicitly integrate the three components with a fiber differential and differentiate in their missing base coordinates. The pure base term contributes a relative derivative whose integral is zero. This works for arbitrary analytic $\tau$ on that open, with fixed paths independent of $\tau$. The resulting divergence is linear differential in $\tau$. Taking the formal adjoint of this identity of operators on $\tau$ and applying it to $1$ gives $E^* w=0$.

The vectors of second-order jets of these periods span dimension **at least three** generically. In fact the classes
$$
              \phi_0,\quad\phi_1,\quad
              \partial_I\phi_0=-\frac{5p^2}{6Q}\phi_0                              \tag{3}
$$
are a basis for the indicated character in the proper curve cohomology. Its dimension is three by the [five-point calculation](cyclic-prym-wave-reflection.md#the-three-shapes). For independence suppose a linear combination, with last coefficient $c$, is $d_p(h/Y)$ after character projection. At a finite nonbranch point $h$ cannot have a pole. At $0$ and the simple roots of $Q$ a pole of $h$ would also give excess order since the logarithmic weights are nonintegral. Thus $h$ is polynomial, divisible by $p$ at zero. At infinity $h$ of degree $n$ gives leading derivative coefficient $n-17/6$ after removing $1/Y$, so $n\le2$. Write $h=p(a+bp)$. Comparison at $Q=0$ gives
$$
                    (a+bp)Q'-cp=3b Q.
$$
Indeed the left side vanishes at those roots and the leading coefficient determines the multiple. Hence $a=3b$ and $(9J-I)b=0$, and all coefficients vanish generically. These are second-kind differentials by inertia at the branch points. De Rham comparison and differentiation of the periods now give the assertion about jets, already using the entries in (3).

There are twenty entries in the jets of two functions in three variables through degree two. Thus the $K$-space of row operators of order at most two annihilating all the periods has dimension **at most 17**. To use this bound for any finite list of algebraic operators, take a common open as above and evaluate a generically nonzero minor there. The three independent period jets lie in its kernel pointwise.

### An exact minor

Evaluate (2) at $I=2,J=3,z=0$. Use the direct graphs in order and then the reciprocal graphs, in each case taking the $I$ row before the $J$ row. Use as inputs the ten monomials of degree at most two in $I-2,J-3,z$, ordered by total degree and then lexicographically by the nondecreasing words in these three letters. Use these first in $w_0$, then in $w_1$. With **zero-based** indices omit row 9 and columns 14, 15, 17. The determinant is
$$
              \frac{4385687810398312833823203125}
                   {41158047334303348008439525333950120768}.
$$
The replay evaluates the rational derivatives exactly. For instance, in $H_\lambda/Y_x$ differentiate $Y_x$ by its logarithmic derivative and keep the coefficients of $w_a,\partial_Iw_a,\partial_Jw_a,\partial_xw_a$ separately. The resulting derivatives at the center give (2) using the ordinary product rule. All denominators are nonzero at this evaluation. The rational minor proves the lower bound over the generic field and every algebraic extension. No assertion on a singular fiber follows from this argument.

Consequently **every** row operator of order at most two annihilating the periods is a $K$-linear combination of the rows of the nine $E^*$.

## Recovering the entire proper contribution

Suppose a primitive as in the lemma exists. Project to the $1/Y$ character. Express the vertical differentials multiplying the three base two-forms $\iota_{\partial_i}\Omega$ in the primitive, modulo relative exact forms, in the basis (3). This is possible precisely because they are of the second kind, using the description of proper de Rham cohomology of a smooth projective curve by second-kind forms modulo exact ones. Write their coefficients as $a_i,b_i,c_i$ for $i=I,J,z$. On integrating over cycles the pure base term again gives zero after differentiation. Hence the operator
$$
   D(w)= Fw_0+Gw_1-
       \sum_{i=I,J,z}\partial_i\big(a_i w_0+b_i w_1+c_i\partial_I w_0\big)
$$
annihilates the periods. It has order at most two. Thus $D=\sum_j \tau_j^t E_j^*$ for some algebraic pairs $\tau_j$ on the nine graphs. Take formal adjoints and apply to $1$. The divergence terms on the left disappear and we obtain
$$
                         (F,G)^t=\sum_j E_j\tau_j.
$$
This is constructive once a proper primitive is known. The coefficients in the row expansion can be found by solving a linear system over the base field. In particular no integration is needed to make its poles move. This does not construct a proper primitive for the protected source or determine the additional residue classes needed in the full test.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_nine.py
~~~

Use Python 3.10 or later with SymPy. Expect the two curvatures, the rational determinant above, and its reductions $97,736$ at $1009,1013$. The adjoint and period arguments are mathematical proofs for review.
