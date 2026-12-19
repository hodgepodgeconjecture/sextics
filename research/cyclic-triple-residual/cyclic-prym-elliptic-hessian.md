# Ten elliptic traces generate every rational divergence

**Theorem for review.** On the [protected fourfold](../../data/cyclic-triple-residual/instance.rec), trace ten second derivatives on the elliptic curves through a variable point, weighting each by one middle coefficient. The ten symbols form a basis of the symmetric tensors of order two. The operators are self-adjoint and the sum of their images on rational functions is **exactly** the space of rational divergences. The recovery uses one differentiation of the ten outputs and duality. Each of the three separate symbols for $uw,vx,vy$ is nonsingular as well.

This gives (6) below, a test for the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) on the original fourfold. There is one representative of the protected test for which **every linear spatial multiple is exact**, with primitive obtained by the same elliptic trace. Higher powers reduce by (7)–(8). I have no propagation proving field exactness of the starting form.

This uses the isotrivial curves credited to `benediamond`, the incidence work credited to `rbajaj5`, the [frame product](cyclic-prym-frame-product.md) and the [unframed calculation](cyclic-prym-frame-mark.md). The [replay](cyclic_prym_elliptic_hessian.py) and argument were prepared with OpenAI Codex assistance.

## The second derivatives

Work over $\mathbb C$. In the [notation of the product](cyclic-prym-frame-product.md#a-normalized-frame) write $z=(u,v,x,y,w)$ on $T=1$ and use
$$
 F_*=1+L+M,\qquad \Xi=\operatorname{Res}_{F_*=0}
              \frac{du\wedge dv\wedge dx\wedge dy\wedge dw}{F_*}.
$$
Use the 120 weighted lines through a general point of the quotient $Z=T^3$ and frame each with $Z=r^3+s^3$ in homogeneous binary variables. This rescales the earlier frame by a constant. On the elliptic curve at $T=1$ put
$$
 r^3+s^3=1,\quad z=h_0 r+h_1 s,\quad
 D=-s^2\partial_r+r^2\partial_s,\quad
 W=Dz,\quad U=rs,\qquad D^2z=-2Uz .
$$
Here $D$ is at fixed frame. It pairs to one with the elliptic differential $r\,ds-s\,dr$. Thus on the framed incidence it is divergence free for the pullback of $\Xi$. Indeed the pullback over an open of the frame base is regular on the entire smooth elliptic fiber and factors as in the product calculation.

For a constant spatial quadratic form $Q$, expand
$$
 Q(z)=q_0r^2+b_Qrs+q_2s^2 .
$$
Use angle brackets for the normalized sum over the lines and define
$$
 S_Q=\langle b_Q U\rangle,\qquad
 A_Q=\langle b_Q W\otimes W\rangle,\qquad
 P_Q f=\langle b_Q D^2 f\rangle .                                   \tag{1}
$$
All summands are independent of the 18 choices of frame. Under a change of the pair $(r,s)$ preserving the Fermat cubic with determinant $h$, the differential scales by $h$, $D$ by $1/h$, $U$ by $1/h^2$ and $b_Q$ by $h^2$. These follow by permutations and diagonal cube roots. Thus the brackets are rational, and can equally be computed by the normalized trace of the entire framed incidence.

Use $[g]$ for the class of $g\Xi$ in de Rham cohomology of the function field. Then
$$
                 [S_Q]=[Q],\qquad [P_Q f]=0 .                       \tag{2}
$$
In fact $Q-b_QU=D(q_0s-q_2r)$ upstairs, $D b_Q=0$, and the primitive for a derivative is obtained by multiplying the contraction of the volume with $D$ by the differentiated function. Trace commutes with $d$. The same calculation, or the product rule before tracing, gives the operator identity
$$
        P_Q f=\operatorname{div}_{\Xi}\big(A_Q(df,-)\big).
$$
In particular $P_Q$ is formally self-adjoint. Divergence commutes with the indicated trace of vector fields by contraction with the volume.

## A connection common to all the lines

On a dense open the position vector $z$ is transverse, and the symmetric form $B$ below on the tangent space is invertible. Both facts are checked below. Split ordinary ambient differentiation by
$$
 d_XY=\nabla_XY-B(X,Y)z,\qquad
 B(X,Y)=\frac{(\operatorname{Hess}F_*)(X,Y)}{dF_*(z)}                 \tag{3}
$$
for tangent vector fields $X,Y$. The denominator means the radial derivative. This follows by differentiating $dF_*(Y)=0$. The induced connection is torsion free. All the elliptic curves above are affinely parametrized geodesics for it, since their accelerations are purely radial. Hence
$$
 B(W,W)=2U,\qquad S_Q=\tfrac12 A_Q:B,\qquad
 P_Q f=A_Q : \nabla df.                                               \tag{4}
$$
The colon contracts both indices.

Take the ten quadrics $Q_i$ given by the first ten products with repetition in the displayed coordinate order, starting with $u^2,uv,ux,uy,uw,v^2,vx,vy,vw,x^2$. The [trace calculation below](#full-trace-calculation) proves that $A_{Q_i}$ form a basis. We claim
$$
   \boxed{\displaystyle
    \operatorname{div}_{\Xi}\mathfrak X_{\rm rat}
         =\sum_{i=1}^{10} P_{Q_i}\,\mathbb C(X) .}                  \tag{5}
$$
Here $\mathfrak X_{\rm rat}$ denotes all rational vector fields.

Indeed, given the ten $P_{Q_i} f$, reconstruct $H=\nabla df$ by inverting (4). Taking the tangential part of ambient flatness in (3) gives
$$
 R(X,Y)Z=B(Y,Z)X-B(X,Z)Y
$$
for the convention $[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$. The curvature on covectors therefore gives
$$
 \nabla_i H_{jk}-\nabla_j H_{ik}=-B_{jk}f_i+B_{ik}f_j,\qquad
 f_i=-\tfrac13 B^{jk}(\nabla_i H_{jk}-\nabla_j H_{ik}),
$$
with $B^{jk}$ the inverse form. Thus $d=\mathcal D\circ(P_{Q_i})_{i=1}^{10}$ for an explicit first-order rational operator $\mathcal D$. Take formal adjoints relative to $\Xi$ and the evaluation pairing of one-forms with vector fields. This gives $-\operatorname{div}_{\Xi}=\sum_i P_{Q_i}(\mathcal D^*)_i$, proving (5) with the reverse inclusion already in (2).

Consequently the following is equivalent to existence of a protected certificate.
$$
   \boxed{\displaystyle
      S_{vx}=\sum_{i=1}^{10}P_{Q_i} f_i,\qquad f_i\in\mathbb C(X).}    \tag{6}
$$
Indeed every rational three-form is a contraction with $\Xi$, so use (2), (5) and the [quadratic test](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates). One can also take any nonzero constant linear combination of $uw,vx,vy$ on the left. The equivalence with the full wave equation is through field exactness. It retains the freedom of all seven third-order adjoints and moving poles of arbitrary degree. There is no assertion that a term of one equation corresponds to an individual term of the other or that the functions in (6) have controlled poles.

## A first cancellation and the powers that follow

For a nonzero homogeneous linear function $\lambda$ of $z$ put $K_Q=A_Q(d\lambda,d\lambda)$. We have $P_Q\lambda=-2\lambda S_Q$ exactly. More generally
$$
       2[\lambda^n S_Q]=(n-1)[\lambda^{n-2}K_Q]\quad(n\in\mathbb Z) .  \tag{7}
$$
Trace $b_Q D(\lambda^{n-1}D\lambda)$ to see this, including $n=0$ without using a logarithm. For $Q=vx$, $S_Q\Xi$ comes from a compact class on an open by (2) and the quadratic test. Thus the [polynomial moment criterion](cyclic-prym-wave-powers.md) applies. That criterion requires a recurrence with **constant** coefficients on a tail, or for example vanishing of all positive moments.

Explicitly set $\lambda=a r+c s$ in the frame. In the following table reduce on the elliptic factor modulo $D$ before multiplying by $b_Q$ and tracing.
$$
\begin{array}{c|ccccc}
 n&0&1&2&3&4\\ \hline
 U\lambda^n\bmod D&
 U&0&(a^2s+c^2r)/3&(a^3+c^3)U/2&3a^2c^2/5
\end{array}                                                        \tag{8}
$$
For $i,j\ge0$ use $r^3+s^3=1$ and $D(r^{i+1}s^{j+1})$ to reduce $r^{i+3}s^j$ to $(i+1)r^is^j/(i+j+2)$ and $r^is^{j+3}$ to $(j+1)r^is^j/(i+j+2)$. Exponent two in either variable gives an exact term directly. At $n=2$ one can have residues at infinity on the elliptic curve. At $n=3$ the elliptic class returns with a varying weight, and at $n=4$ one gets the holomorphic elliptic differential. These are relative computations. They do not decide exactness of any of these three full traces.

## Full trace calculation

To evaluate (1) without splitting the frames, represent the point by $(P,T)$ with $t=T^3\ne0$ and the spatial line by $P+\xi d$. Let
$$
 Z=t+l\xi+n\xi^2+q\xi^3,\qquad
 \Delta=l^2 n^2-4l^3q-4tn^3-27t^2q^2+18tlnq,
$$
$$
 (H_0,H_1,H_2)=\tfrac19(3tn-l^2,9tq-ln,3lq-n^2),\qquad
 d_\perp=d-\frac{l}{3t}P ,
$$
$$
 C_Q=2Q(P)H_2-([\xi]Q(P+\xi d))H_1+2Q(d)H_0 .
$$
Use the homogeneous binary cubic $Z=R^3+S^3$ in the ordered variables homogenizing $1,\xi$. If the pair of linear forms $(R,S)$ has determinant $h$, then
$$
  \Delta=-27h^6,\quad H=h^2 RS,\quad C_Q=-h^4 b_Q,\quad
  U=H_0/(h^2 T^2),\quad W=(T/h)d_\perp .
$$
The first three follow by the discriminant, the binary Hessian divided by 36 and the second transvectant, as in the [moving direction computation](cyclic-prym-frame-mark.md#calculation-of-the-pairing). For the last identity use $(r,s)=(R,S)/T$ at the marked point. Differentiating along the projective line gives $(r\,ds-s\,dr)/d\xi=h/T^2$ and $dz/d\xi=d_\perp/T$. In particular
$$
 S_Q=\frac{27}{120T^2}\sum_{\ell}\frac{C_Q H_0}{\Delta},\qquad
 A_Q=\frac{27T^2}{120}\sum_{\ell}\frac{C_Q\,d_\perp^{\otimes 2}}{\Delta}.
$$

The [script](cyclic_prym_elliptic_hessian.py) uses $P=(1,1,1,0,2)$ modulo 1009, both values of $t$, and $d=(a,0,b,1,c)$. Since $2t+L(P)\ne0$, solve the coefficients of $\xi,\xi^2,\xi^3$ in $Z^2+LZ+M$ successively for $l,n,q$. The remaining polynomials have degrees $4,5,6$ in $a,b,c$. Their multiples through degree 13 have pivots on every monomial of degree 13 in descending total degree. Thus the leading forms have no common projective zero. This checks the omitted direction chart, since the equations before normalizing $d_y$ are homogeneous in the four directions with $d_v=0$.

The script finds and checks by substitution a separable polynomial $f(a)$ of degree 120 and representatives of $b,c$ modulo $f$. Thus all $4\cdot5\cdot6$ solutions are simple by Bézout. It checks that $\Delta$ is a unit and uses $[a^{119}](g f'\bmod f)$ for the sum of the values of $g$, by Lagrange interpolation. Use the four components $u,x,y,w$ for the tangent vectors, since $F_v=6$ at the unscaled point. Omit the common factors in front of the sums. In the ten columns use entries on and above the diagonal, without doubling.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_hessian.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. The columns are $t$, the spatial radial derivative and the determinant of the restricted spatial Hessian before division at $(P,T)$, the ten-row determinant, the individual four-row determinants for $uw,vx,vy$, and the scalar sum for $vx$.

~~~text
804 251 177 147 808 616 560 978
925 222 806 573 183 88 989 911
~~~

Rescaling to $T=1$ involves only units. Fix the spatial point, lift the simple $t$ root and the 120 simple solutions to characteristic zero, extending the residue field as needed. Absence of directions at infinity persists by the pivot minor. The normalized traces specialize since the fibers are finite étale there with all indicated denominators invertible. Nonzero determinants therefore prove the asserted ranks on a dense open of the fixed smooth fourfold. The same argument gives (1)–(5) on a nonempty Zariski open of the family $T^6+T^3L+M$ with variable cubic and sextic. One can use the locus of simultaneous good points in the smooth universal hypersurface, whose projection to the smooth parameter locus is open. For this generalization use all components of the framed incidence dominating the fourfold, and the regular product pullback over the open of smooth framed cubics. The equivalence to the protected target in (6) uses the fixed-member theorem separately.
