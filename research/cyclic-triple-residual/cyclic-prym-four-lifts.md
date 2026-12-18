# Four lifts of a line give the moving weights

**Construction for review at the protected coefficient.** The [period weights](cyclic-prym-compact-periods.md) have a description using just interpolation and a line cutting a plane quartic. There are two traces. Take four points above the line and add their differentials to get the weight. Go in the other direction by holding one lifted point fixed. The sum over eight choices gives **eight times the original differential**. The two directions are explicit, including the choices of roots.

This gives holomorphic two-forms directly from a surface with genus-seven fibers. There is no need for an auxiliary double cover of the weight parameter. With just polynomial coefficients, one can get 67 independent outputs on a single moving point before the trace to the spatial field. This uses the complementary sheet and the [full compact correction](cyclic-prym-triangle.md#two-unrestricted-equations). We have **no nonzero final trace** yet. In particular the eightfold multiplier here is internal to the construction. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

The use of moving relations and their derivatives is inspired by the [off-paired proof](https://github.com/hodge-computer/sextics/pull/325) by `fqlx`. For a different two-way transfer of curve classes see the [wave contact calculation](cyclic-prym-wave-contact.md). [Exact replay](cyclic_prym_four_lifts.py). Prepared with OpenAI Codex assistance.

## The two directions

Work at general values in characteristic zero. In this note $u$ is a curve coordinate. Write
$$
 G(u)=\prod_{i=1}^3(u-\lambda_i),\qquad
 C\colon h^6=G(u)/u,\qquad
                       \gamma=\frac{du}{u h} .
$$
Use smooth projective models. The exponents at $0,\lambda_1,\lambda_2,\lambda_3,\infty$ are $5,1,1,1,4$ modulo six. Thus $C$ has genus seven and $\gamma$ is holomorphic. The equation in $u,h^2$ is a plane quartic.

Take the first sheet $Z$ and the second sheet $W$ as in the [potential](cyclic-prym-potential.md). Use
$$
 p=4ZW,\qquad q=-(Z-W)^2,\qquad
 c=-2Z(Z-W),\qquad d^3=p-2c=4Z^2,\qquad C_0(u)=u-c .
$$
In particular $C_0^2=u(u-p)+(u-q)d^3$. Solve
$$
             B^2=(u-p)G+(u-q)A^3,\qquad \deg B=2,\quad\deg A=1 .       \tag{1}
$$
An elliptic construction of the solutions is given below. Put $R=A/B$, $m=A/d$. Use the four roots of $K=G-u m^3$ and the indicated lifts
$$
              h_i=\frac{B(u_i)}{C_0(u_i)m(u_i)} .                       \tag{2}
$$
Indeed
$$
                 B^2-C_0^2 m^3=(u-p)K
$$
so $h_i^2=m(u_i)$ and $h_i^6=G(u_i)/u_i$.

Hold the $\lambda_i$ fixed in differentials. Then
$$
 \boxed{\quad
   \sum_{i=1}^4\frac{du_i}{u_i h_i}
     =-\frac{R(p)\,dp-4Z R(q)(dW-dZ)}{d}
     =-\frac{6}{\sqrt[3]4}\,\alpha .
 \quad}                                                                 \tag{3}
$$
Here $d=\sqrt[3]4\, Z^{2/3}$ in the denominator and $\alpha$ is [the first-sheet form (2)](cyclic-prym-compact-periods.md#from-periods-to-closed-forms) with entries $A_p=R(p), A_q=-R(q)$. We verify the period equations below.

**Inverse.** Take a general line $h^2=m(u)$ and choose either sign of each lift independently. Solve the four linear equations
$$
                          B(u_i)=(u_i-c)h_i^3                              \tag{4}
$$
for $B,c$. Then $B^2-C_0^2m^3$ vanishes at all four roots. Its quotient by $K$ is monic linear, say $u-p$. Set
$$
       4Z^2=p-2c,\qquad W=p/(4Z),\qquad q=-c^2/(p-2c).
$$
This recovers the two sheets up to simultaneous sign and gives (1) with $A=dm$. Thus, starting with one point of $C$, take a general line through its image. Sum the middle expression in (3) over the eight remaining sign choices. The result is
$$
                            \boxed{\ 8\,du/(u h)\ } .                    \tag{5}
$$
This follows since each other point occurs equally with both signs. The line can move as well. Equations (3) and (5) still hold after wedging with $d\xi$ when the $\lambda_i$ depend on $\xi$.

### Solving (1) and checking the open set

On the elliptic curve $Y^2=(u-p)G(u)$ use the branch at $p$ for origin. Choose either point $Q$ above $q$ and solve $3P=-Q$. For each of the nine choices of $P$, the function $Y-B$ with zeros $3P+Q$ is obtained by taking the Taylor polynomial of $Y$ at $P$ through order two in $u$. Indeed the pole bound is twice each infinity, a divisor linearly equivalent to four times the origin. Its section space has basis $1,u,u^2,Y$. The prescribed zero divisor cannot come from a polynomial in $u$ alone. Normalizing the coefficient of $Y$ gives exactly the stated interpolation. Taking the norm now gives (1) up to choosing a cube root of the leading coefficient of $B^2-(u-p)G$. Conversely, at general data the zero of $A$ is the coordinate of $P$, so these are all 54 choices. For fixed $d$ this construction uses a degree-nine equation for the coordinate, one square root and one cube root.

The calculations take place where all points involved are distinct as required, the divisions are defined and (4) is invertible. To see genericity in the inverse construction one can start with four arbitrary lifts $h_i$ and the slope $s\ne0$ of $m$. Write
$$
   m=su+b,\quad b=\sum_i h_i^2-1/s^2,\quad u_i=(h_i^2-b)/s,\qquad
   G=u m^3-s^3\prod_i(u-u_i).
$$
This makes $G$ monic cubic and parametrizes the ordered lifted data for general $G,m$. The replay checks the open conditions for all signs at $(1,2,3,4)$ and $s=1$, including the two-dimensional differential rank of $(p,q)$ at fixed $G$. This gives dominance over the five coefficients of $G,p,q$, counting the three nonleading ones of $G$. The forward open conditions also hold for general elliptic data. At fixed general $G,p$ one varies $P$ on the elliptic curve. Adjoining the cube root of the leading coefficient is connected since this coefficient has a simple zero where $-3P$ is one infinity, with $P$ finite and not a branch point. Indeed the function $Y-B$ then loses just one pole order there, and $u(Q)$ has a simple pole by étaleness of tripling. Equivalently compare the next coefficient in (1). To test (2) the choice of $d$ matters only through $d^3$, fixed by $c$. For generic $G$ and varying $p,P$, the two choices of $c$ give a connected double cover since $q(q-p)$ has simple zeros above $q=0$. The cube root extension cannot contain this quadratic extension. Simultaneous sign of $Z,W$ and choice of cube root for $d$ do not affect these open conditions.

## The calculation of the trace

In this paragraph $\partial$ denotes the parameter differential at fixed $u$, to distinguish it from the scalar $d$. At the roots of $B$, differentiating (1) gives $3\partial A/A=-\partial p/(u-p)+\partial q/(u-q)$. Interpolating the linear polynomial gives
$$
 3\partial A=\frac{R(p)B-A}{u-p}\,\partial p+
                      \frac{A-R(q)B}{u-q}\,\partial q .                \tag{6}
$$
The two quotients are polynomials. On the other hand
$$
 3\partial d/d=-\partial p/(c-p)+\partial q/(c-q)
$$
by the equation for $C_0$. Evaluating (6) at $c$ thus gives
$$
  \frac{-3(c-p)(\partial m)(c)}{B(c)}
      =-\frac1d\left(R(p)\partial p-\frac{c-p}{c-q}R(q)\partial q\right).
$$
This is the middle of (3), since $(c-p)/(c-q)=2Z/(Z-W)$. At each root of $K$ one has
$$
        \frac{du_i}{u_i h_i}
           =\frac{3 B(u_i)(\partial m)(u_i)}{C_0(u_i)K'(u_i)} .
$$
Sum by residues in $u$. The differential $3B(\partial m)\,du/(C_0 K)$ has zero residue at infinity by degree. The other pole is at $c$, with $B(c)^2=(c-p)K(c)$. This proves (3).

### The period entries

Allow all five branch coordinates to vary. For each simple root $j$ of $F=(u-p)G$ take $A_j=R(j)$ and take $A_q=-R(q)$. These entries have sum and first moment zero. Here the subscripts on $A$ denote entries of the column and $A$ without a subscript is still the linear polynomial. Indeed take residues of
$$
           u^e R(u)\left(\frac{F'}F-\frac1{u-q}\right)du,\qquad e=0,1 .
$$
At the roots of $B$ the residues equal those of $3u^e A'/B$ by (1), and this holds also at infinity by the leading terms. The remaining residues give the asserted identities.

For the differential equations, (6) holds for variation of any simple root $j$ in place of $p$, by symmetry. At a simple branch $i$ of $F$ we have $B(i)^2=(i-q)A(i)^3$, while $B(q)^2=F(q)$. Logarithmic differentiation gives
$$
 \partial_j R(i)=\frac{R(i)-R(j)}{6(i-j)},\qquad
 \partial_q R(i)=\frac{2R(i)+R(q)}{6(i-q)},\qquad
 \partial_i R(q)=\frac{2R(i)+R(q)}{6(q-i)}
$$
for distinct simple indices in the first equation. Simultaneous translation fixes the evaluations. These are precisely [the period equations (1)](cyclic-prym-compact-periods.md#a-definite-character-and-algebraic-derivatives), hence the entries give a constant linear combination of local period columns. In particular $\alpha$ is one of the [closed weights from the potential](cyclic-prym-potential.md#an-arbitrary-endpoint), before taking the exterior product with the parameter differential.

## A compact surface and polynomial weights

Let $N\ge1$. Choose the $\lambda_i(\xi)$ to be general polynomials of degree $6N$. On the surface with relative curve $C$ all the forms
$$
                 \xi^j\frac{du}{u h}\wedge d\xi,\qquad
                              0\le j\le 2N-2                            \tag{7}
$$
extend holomorphically to smooth projective models. In the finite $\xi$ chart require simple zeros of the $\lambda_i$ and of their pairwise differences, with no two of these six polynomials vanishing together. The branch curves are then normal crossings in the ruled surface. Near each branch the differential has positive order in a logarithmic frame. The orders at $u=0,\lambda_i,\infty$ are respectively $1/6,5/6,1/3$. These estimates imply regularity on a resolution. Locally write the form as logarithmic volume times fractional powers of the crossing parameters and a regular factor, allowing a root of a unit. At any divisor lying above the branch there is positive total order from the powers, and pulled-back logarithmic volume has at most a simple pole. Away from the branch use ordinary regularity. At $\xi=\infty$ replace $u,h$ by $u/\xi^{6N},h/\xi^{2N}$, with the leading coefficients of the $\lambda_i$ distinct and nonzero. The new factor against $d(1/\xi)$ is $-\xi^{j+2-2N}$, regular by the bound. This proves the assertion.

Consequently
$$
                       \sigma_j=\xi^j\alpha\wedge d\xi                  \tag{8}
$$
are holomorphic on the finite threefold cover of $Z,W,\xi$ given by the choices for (1)–(3). Indeed they are sums of pullbacks from (7) on a splitting cover. Resolve rational maps there and descend regularity by trace. This also proves regularity after pullback to further covers. No separate radical in $\xi$ is needed.

## Independent contributions before the spatial trace

Use the actual [triangle chart](cyclic-prym-triangle.md#shape-variables) at $k=5/7$. Write the original coordinates as $u_0,v,T,x,y,w$ with $u_0 w=1$. Put
$$
 r=k(y+vxy),\qquad s=kvxy,\qquad
 e=v^6+x^6+y^6+k(xy+vy^3).
$$
At position $t$ require
$$
                  Z+W=-r-kt,\qquad
                  ZW=e+st+t^2+t^{-2} .                                  \tag{9}
$$
Use the weights (8) on the **complementary** point $(t,W^{1/3})$. For a suitable branch the first $N$ contributions
$$
                 \Theta(t,W^{1/3})\wedge\sigma_j,\qquad 0\le j<N,
$$
are independent over the constants modulo all compact connection images over $\overline{\mathbb C(r,s,e)}$. Here $\Theta$ is the [third-kind derivative (6)](cyclic-prym-triangle.md). First use $\xi=t=s-r$. We then move these two parameters apart.

### A degeneration using the polynomials themselves

Take $J(\xi)=\prod_{a=1}^N(\xi-c_a)$ for distinct general $c_a$. With independent general polynomials $H_i$ of degree $6N$ and an independent constant $\delta$, take
$$
      \lambda_1=\delta H_1,\qquad
      \lambda_2=1+\delta H_2,\qquad
      \lambda_3=-J^6/\delta^6+\delta H_3 .
$$
These satisfy the general conditions for (7). In (1) divide $G$ by $(J/\delta)^6$, $B$ by $(J/\delta)^3$ and $A$ by $(J/\delta)^2$. Then the original $R$ is $\delta/J$ times the new one. As $\delta$ goes to zero this normalized $G$ becomes $u(u-1)$. Thus the leading weights after dividing out $\delta$ have the factor $\xi^j d\xi/J$. We give the branch for the remaining ratio explicitly.

In the limit let $F=(u-p)u(u-1)$ and set $p=l^3$. Take the interpolation point with $u$ coordinate $r_0=l^2 b$, and use the square root at $r_0$ beginning with $i b l^2$ for $i^2=-1$. The quadratic Taylor polynomial $B$ of the square root has
$$
 B(u)\big|_{l=0}= i u+c_* u^2,\qquad
 c_*=\frac{4b^3+1}{8i b^3},\qquad
                 B(p)=i l^3/2+O(l^4).
$$
Here $b$ in a leading coefficient denotes its limiting value. Indeed for fixed $b$ the value at $r_0$ is $i b l^2-i l^3/2+O(l^4)$, the first derivative is $i+O(l^2)$ and the second Taylor coefficient is $(2F''F-(F')^2)/(8F^{3/2})$ at $r_0$. The remaining zero of $B^2-F$ away from the triple root has limiting coordinate
$$
                       q=\frac{1-2i c_*}{c_*^2}.
$$
This is nonconstant in $b$, so at general $q$ the implicit equation lifts in $l$. It lifts also in $\delta$ at the generic point with $l\ne0$, using the normalized polynomials. The limiting linear polynomial $A$ in the cubic model has the form $a_*(u-r_0)$ with $a_*^3$ the square of the quadratic leading coefficient of $B$. Thus $R(q)$ stays bounded at $l=0$ and
$$
                  \left(\lim_{l\to0} l R(p)\right)^3
                      =(-2a_* b/i)^3\big|_{l=0}=2i/q .
$$
This gives a nonzero constant residue of $\alpha$ at $Z=0$. Indeed $p=4ZW$, $q\to-W^2$, and the cube of the coefficient of $dZ/Z$ in the limit is $-4i/27$. All these local lifts only require generic $W$, so they work along the general lines used next.

### The two residues and the point field

Assume a constant dependence modulo the compact connection. Take the leading coefficient in $\delta$ in the identity, first normalizing the scalar coefficients by their least order as in the [independent-parameter argument](cyclic-prym-transverse.md#moving-the-parameter-independently). One may use algebraic closures of the indicated parameter fields. An identity with arbitrary extra constants descends by spreading the finite data and specializing the extra constants, retaining a nonzero coefficient. The compact connection in $r,s,e$ is independent of $\delta$, and Puiseux coefficient extraction commutes with the spatial derivatives. One obtains the limiting form with numerator a nonzero polynomial of degree $<N$ in $\xi$. Choose $c_a$ where this polynomial does not vanish.

Take the two residues at $Z=0,\ \xi=c_a$. They give a nonzero constant multiple of the marked derivative along
$$
      s=r+c_a,\qquad e=-s c_a-c_a^2-c_a^{-2},\qquad W=-r-k c_a .
$$
Indeed $Z,\xi,r$ are local coordinates at the general point, and the complementary root is a unit. The [two-residue and collision calculation](cyclic-prym-compact-periods.md#limits-of-the-weight) applies. The connection can be trivialized in the two normal directions at the general point, so a connection image gives a connection image along the line. The marked derivative is outside that image by the calculation at $c_a=1$ and its open conditions as [detailed here](cyclic-prym-transverse.md#moving-the-parameter-independently). This proves independence.

Finally use a primitive element $f$ for the finite data over $\mathbb C(Z+W,ZW,\xi)$, including $W^{1/3}$. Arrange $df\wedge\alpha\wedge d\xi\ne0$ by adding a general linear combination of $Z+W,ZW$. With another independent constant $\eta$ use instead
$$
              \xi=s-r+\eta v t,\qquad t=\xi+\eta f .                    \tag{10}
$$
These equations together with (9) lift at $\eta=0$ by the identity linearization in $\xi,t$ of the two differences in (10) on the generically étale branch. Taking a leading coefficient first in $\eta$ proves independence again. The point field over $y,x,v$ now contains all the data, since it recovers $\xi$ and $f$. The weights also restrict independently on a generic $t$ fiber over the algebraic closure of its coefficient field, since $dt\wedge\alpha\wedge d\xi\ne0$ and $\xi$ is nonconstant there.

## What to construct next

The traces (3) and (5) identify a surface on which to seek a correspondence. In (7) one may also try a cubic $G$ with unordered roots, checking the branch and extension conditions again. A correspondence from that surface to the protected fourfold, given by a family of curves with nonzero protected pairing on (7), would suffice by [single support](cyclic-prym-single.md). In the other direction, a nonzero protected contribution of (8) would already give such a correspondence by (3) and closure of the four lifted points.

The branch exponents have another interpretation. On the [wave family](cyclic-prym-wave-descent.md#the-space-and-the-trace), fix $x,z,u_{\rm wave}$ and view $P$ as a cubic in $a$. Set $u=(1+4a)/a$. Then
$$
 (W_{\rm wave}(u-4)^2)^6
             =u^5 (u-4)^3 P(1/(u-4)).
$$
This is the same curve presentation after a constant rescaling on the geometric fiber, since $(u h)^6=u^5G$. When varying the coefficients one must track the leading coefficient twist.

For an actual construction one still has to get a nonzero sum over the **physical** conjugates. Holding one lift fixed in (5) is an extra condition. Summing over both signs of that lift gives zero. Likewise the [principal divisor cancellation](cyclic-prym-compact-periods.md#putting-the-weight-in-the-point-field) can apply to an entire implicit incidence. The independence proved above does not settle either cancellation.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_four_lifts.py"
python3 -B "$d/cyclic_prym_compact_periods.py"
~~~

Use Python 3.10 or later with SymPy. The first program inverts all 16 choices for the displayed rational line, differentiates the interpolants, compares (3) and (6) and checks both components of (5). Their sum with the first sign fixed positive is $(-28/15,1/15)$ in slope and intercept. It checks the limiting Taylor and residue identities symbolically. The second replays the earlier checks including the smooth fibers and the collision. The geometric proofs are for review.
