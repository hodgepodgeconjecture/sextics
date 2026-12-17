# An elliptic curve behind the two first integrals

**Results for review at $k=5/7$.** The [two-point invariants](cyclic-prym-wave-poles.md) give an elliptic curve and a function of degree 24 on it. The geometric generic surface over the two invariants is a cover with group $S_{24}$. This remains true over each curve in the parameter surface chosen independently of the second invariant and meeting a specified open. The elliptic curve itself has just one generator for its group of sections, even after adjoining the two twists on the parameter surface. A [multisection calculation](cyclic-prym-multisections.md) treats algebraic points varying with the elliptic parameter. No protected certificate is known. Prepared with OpenAI Codex assistance.

## A holomorphic relative representative

Return to the coordinates of the [pair test (3)](cyclic-prym-pairs.md#two-short-tests), over $\mathbb C$. Put
$$
 \begin{gathered}
 z=Z^3,\quad w=Z^6-4,\quad D=w-4ak^2,\quad s^2=D,\quad
 \xi^6=a^4(1+4a)^5,\qquad L(a)=\frac{400a^2+1739a+196}{a(1+4a)},\\
 b=\frac{ak^2w}D,\qquad c=\frac{ak^2(w+2k)}D,\qquad
 d=\frac{k^2(1+a(w+4k))}D,\\
 A=\frac{kxy+b y^2}{Z^2},\qquad B=\frac{ky^3+2cxy^2}{Z},\qquad
 C=1+x^6+y^6+d x^2y^2 .
 \end{gathered}
$$
Write $\mathcal B$ for the surface with function field $\mathbb C(Z,a,s,\xi)$. We work generically, in particular with nonzero denominators. With $r_0=ZR$, the cubic $Q/D$ of the pair test becomes $-r_0^3+A r_0^2+B r_0+C$. Set
$$
 U=A^2+3B,\quad W=3UA-A^3+27C,\quad Y^6=(4U^3-W^2)/27 .
$$
These are precisely the earlier $U,W$ since $(A,B,C)=(\alpha/v^2,\beta/v^3,(v^6+\gamma v^2+1)/v^6)$ in the [wave coordinates](cyclic-prym-wave.md#normalization). Thus the pair polynomial $P$ is $Z^6D^3Y^6$.

At fixed $U,Z,a$ set
$$
 h=3cZ/k,\quad \ell=(3k-6bc/k)/Z,\quad H=A+hy .
$$
Completing the square gives the elliptic curve
$$
 E\colon\quad H^2=f(y)=U+h^2y^2-\ell y^3,\qquad
 x=\frac{Z^2(H-hy)/y-b y}{k}.                                        \tag{1}
$$
The origin is infinity. Since $U_x=2kyH/Z^2$, the protected exactness test, up to constant scale, is for the four-form
$$
        \frac{3 Z^3 L(a)}{2k s\xi}\,
        dU\wedge dZ\wedge da\wedge\theta,\qquad
        \theta=\frac{dy}{y^2 H Y}.                                   \tag{2}
$$
All extensions are finite, so normalized trace recovers exactness on the original field.

On $E$ the function $W$ has two poles of order six at $y=0$ and one of order twelve at infinity. Indeed $x$ has a simple pole at each of the first two. At infinity $x/y$ tends to $-b/k$, with $1+(b/k)^6\ne0$ generically. The 48 points over $W=\pm 2U^{3/2}$ are simple by the check below. The cyclic curve above $E$ obtained by adjoining $Y$ is connected of genus $1+48\cdot5/2=121$. Its holomorphic forms transforming as $1/Y$ have basis
$$
                  (1,y,y^2,y^3,y^4,H,yH,y^2H)\,\theta .
$$
In fact $dy/H$ is regular without zeros on $E$. At the 48 ramification points $\theta$ has order four, hence a coefficient from $E$ can have no pole there. At the two points over $y=0$ on $E$ the orders from $y^{-2}$ and $Y^{-1}$ cancel upstairs. Above infinity the order is eight. The coefficients thus lie in $H^0(E,\mathcal O(8\infty))$, giving the list. The trace of this space to the curve in $(W,Y)$ vanishes. A holomorphic form of that character there would have to be a polynomial in $W$ times $dW/Y$, which has a pole at infinity.

## Monodromy in two directions

For the degree-24 map to $W$, take the open where the cubic in (1) has simple roots, the indicated poles are distinct of the stated orders, $U\ne0$, $Z D\ne0$, and the 27 finite ramification points are simple with distinct values avoiding $W^2=4U^3$. This is nonempty. Write $W=(P_0+H P_1)/y^6$ by reducing (1), and put
$$
 E_0=2f(yP_1'-6P_1)+yf'P_1,\quad E_1=2(yP_0'-6P_0),\quad
 N=E_0^2-f E_1^2 .
$$
Then $2H y^7\,dW/dy=E_0+H E_1$. At $Z=2,U=2,a=1$ modulo 1009, $N$ has degree 27, is squarefree and prime to $y f E_1$. The values of
$$
                 (P_0 E_1-E_0 P_1)/(y^6 E_1)\pmod N
$$
have squarefree characteristic polynomial of degree 27 prime to $W^2-4U^3$. The [replay](cyclic_prym_fibers.py) checks these nonvanishings also at $a=2$. This certifies the open in characteristic zero. The pole profiles already contribute 21 to ramification, so Riemann–Hurwitz accounts for every point. Over algebraically closed constants the finite branch loops are transpositions and generate, since the loop at infinity is determined by them. The transitive group is $S_{24}$.

Now fix $K=\overline{\mathbb C(U)}$. Let $D_1$ be **any** integral curve over $K$ in $\mathcal B_K$ on which $(Z,a)$ varies and whose generic point is in the open above. The group on the 24 sheets over
$$
                 \overline{K(W)}(D_1)
$$
is still $S_{24}$. The same holds with the entire $\mathcal B_K$ in place of $D_1$.

To prove it, first observe that the branch set must vary. Otherwise the marked cover $(E,W)$ is constant after algebraic extension. Indeed there are only finitely many degree-24 covers with a given finite branch set, by the description by permutations of branch loops. This argument can be made over the complex numbers after descending to a finitely generated field and embedding it in $\mathbb C$. Equivalently the Hurwitz fiber over the fixed branch configuration is finite. The pole of order twelve marks the origin. The divisor of $y$ is the sum of the two other poles with multiplicity one, minus twice the origin. Thus $y=\lambda y_0$ with $y_0$ a fixed function. The function $H$ is odd under negation with only a triple pole at the origin, so $H$ too is fixed up to a factor. Its square at the two marked zeros of $y$ is $U$, fixing that factor up to sign.

In the variable $y_0$ write
$$
              x=\frac{Z^2}{k\lambda}\frac{H}{y_0}
                        -\frac{Z^2h}{k}-\frac{b\lambda}{k}y_0 .
$$
At either zero the three leading Laurent coefficients of $W$ are those of $27x^6$. They determine the three displayed coefficients of $x$ up to finite choices, by taking a sixth root of the leading term and proceeding through order one in $x$. At the origin of $E$, $W-27x^6$ has leading term $27\lambda^6 y_0^6$ since $A$ has pole order at most three. Thus $\lambda^6$ is fixed. This forces $Z,b$ constant and then $a$ constant wherever $w\ne0$. On $w=0$, $b=0,c=-k/2$ and $d=-k-1/(4a)$. Constancy of $W$ with the other terms fixed forces $d$ constant as well. This proves variation.

Over $K(D_1)(W)$ the total group is $S_{24}$ by the first direction. Extending constants from $K(W)$ to $\overline{K(W)}$ gives a normal subgroup. A moving simple branch divisor dominates the $W$ line and its transposition survives this extension. Indeed at its generic valuation the extension of constants is unramified, since the valuation is trivial on $K(W)$ and the characteristic is zero. The normal closure of a transposition is the whole group. This also proves the assertion for the surface. In particular adjoining $Y$ over $K(W)$ causes no further splitting here.

## The group of sections

Use $S^2=U$ and
$$
 q=k/c,\qquad a=\frac{w}{k((w+2k)q+4k)},\qquad
 \sigma=\frac{\ell}{h^3}=\frac{k}{9Z^4}
            \left(q^3-\frac{2wq}{w+2k}\right),\qquad \delta=S\sigma .
$$
In $r=hy/S,\ T=H/S$ and then $X_1=-\delta r,\ Y_1=\delta T$, (1) becomes
$$
          T^2=1+r^2-\delta r^3,\qquad
          Y_1^2=X_1^3+X_1^2+\delta^2 .                               \tag{3}
$$
We claim
$$
               E(K(\mathcal B))=E(K(\delta))=\mathbb Z(0,\delta)
$$
in the last coordinates.

First the geometric generic curve of $\sigma$ on $\mathcal B$ is integral. The cubic for $q$ over $\overline{\mathbb C(\sigma)}(Z)$ has no root by valuation at $Z=\infty$, as a pole would have order $4/3$. On that curve
$$
                  D=\frac{w(w+2k)q}{(w+2k)q+4k}.
$$
There are simple zeros at $w=0$, since the three roots for $q$ are distinct units away from the denominator there. At $1+4a=0$ the substitution $q=-4(k^2+w)/(k(w+2k))$ gives a nonconstant rational function $\sigma(Z)$. Its generic fiber is simple, with $D$ a unit there. Thus adjoining $s$ and then $\xi$ gives degrees two and six by valuations.

This geometric generic curve is defined over $\overline{\mathbb C(\sigma)}$. It has no nonconstant map to (3) even after extending to $\overline{K(\delta)}$. In fact the $j$-invariant of (3) is nonconstant in $\delta$ and transcendental over $\overline{\mathbb C(\sigma)}$ since $S,\sigma$ are independent. A map would make the target an elliptic quotient of the fixed Jacobian. To see the contradiction directly, spread out such a map with nonzero degree and varying $j$ over a finitely generated field, and embed its field of definition for the fixed data into $\mathbb C$. On a complex open this gives uncountably many elliptic quotients up to isomorphism of a single Jacobian. There are only countably many, by rational subspaces of its first homology and finite isogenies. Hence a section is constant on the geometric generic curve, giving descent to $K(\delta)$ by geometric integrality.

Finally remove the origin and $(0,\delta),(-1,\delta)$ from (3). Put $u=Y_1-\delta$, so $2\delta=X_1^2(X_1+1)/u-u$. The coordinate ring over $K(\delta)$ is the localization of $K[u,u^{-1},X_1]$ inverting nonzero polynomials in $\delta$. It is factorial. Each $\delta-\delta_0$ for $\delta_0\in K$ is prime there before localization, by the nonsquare cubic $X_1^3+X_1^2+\delta_0^2$. The units after localization are $K(\delta)^*u^{\mathbb Z}$. Thus the three missing points generate the Picard group with only the relation
$$
                  2(0,\delta)+(-1,\delta)-3O=\operatorname{div}(u).
$$
Taking degree zero proves the claim.

## Verification and scope

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_pairs.py"
python3 -B "$d/cyclic_prym_wave_poles.py"
python3 -B "$d/cyclic_prym_fibers.py"
~~~

The last replay uses SymPy. The two monic polynomials of critical values modulo 1009 have coefficients $(677,719)$ and $(279,224)$ in degrees 26 and zero. The arguments about monodromy, differentials and sections are for mathematical review. The group calculation does not control pullbacks of arbitrary curves chosen over the field of both invariants.
