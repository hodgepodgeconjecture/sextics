# Double lines and moving secants

The [reduced pair computation](conic-pair-census.md) and the [smooth census](pointed-source.md) leave double lines. A rank-one plane quadratic over the prime field of 13 elements is the square of a rational line equation up to a unit. There are 918 rational support lines and 684 double lines on the sextic. Of the latter, 198 have a nonzero connecting class for the target. All 198 have zero alternating pairing.

Consequently, among all **28,782 plane conics defined over this field**, 5,202 have a nonzero source obstruction and 1,764 have a nonzero dualizing pairing. Every pairing-nonzero case fails the simultaneous second-order test. This is a test at the specified point of the incidence scheme. It does not exclude a family with zero pairing at its special fiber and nonzero pairing elsewhere, or arbitrary conics over the algebraic closure.

## Ribbons

Generate every rational support line from its rational points and quotient by the diagonal group. If the line is spanned by $P,R$, an extension vector $I$ gives a plane double line precisely when $dF(zP+sR)I=0$ identically. Six affine evaluations determine the homogeneous quintic. Enumerate projective directions in this kernel modulo the support line; keeping an echelon complement removes repetitions. This also gives an independent incidence check: the conjugate scanner's rational line tallies at point orbits give 918 lines after dividing by 14 and 25,938 unordered intersecting rational line pairs.

The ribbon equation is $t^2=0$ in the plane $zP+sR+tI$. Use $s=1$ and retain constant and linear coefficients in $t$. If $F=Ht^2$, the first two coefficients of $H$ are the second and third coefficients of $F$. The normal map uses all plane and factor motions. For the trace computation use the two quintic pivots described in the pair note. In the algebra of dual numbers solve the residue-weight system to first order, taking the linear coefficient of the result: this is the dualizing residue for $dt/t^2$. Equivalently the dual of the rank-two algebra with basis $1,t$ is generated over that algebra by the functional extracting the $t$ coefficient. The pivot unit and coprimality tests take place on the reduced support. The code normalizes the sextic consistently with the reduced-pair drivers.

## A characteristic-zero obstruction on a two-dimensional family

Take $P=(0,1,0,r,0,0)$ with $r^6=-1$. The endpoints are unordered pairs on the smooth irreducible plane sextic
$$
 \Gamma:\quad s^6+u^6+ks^3u^3+B^6=0,\qquad k=5/7 .
$$
Joining each endpoint to $P$ gives a pair of lines on the protected fourfold. Varying the endpoints in this family sweeps a fixed surface. The question here is whether deformations *out of* that family can carry a nonzero pairing.

Use the chord chart $B=cs+eu$ and the plane $(X,x,w,y,a,b)=(s,z,u,rz,0,B)$. Its binary sextic $f$ factors as $gh$, with $g$ selecting the two endpoints. Work first with distinct finite endpoint slopes $u/s$, simple selected roots of $f$, and $f_1=s^3+u^3$ nonzero at both. The normal columns for $y,b,a$ are
$$
6r^5 z^5,\qquad 6B^5,\qquad k(rz^2 f_1+rzs^2B^2+su^3B).
$$
In the binary complete intersection $(g,h)$ the Hilbert function is $(1,2,2,2,1)$. The $y$ motion must vanish by binary degree zero and one. The $b$ motion $W$ is arbitrary since its image has binary degree at least five. The $a$ motion has no $z$ part since $f_1$ is nonzero mod $g$. Its binary part is a scalar $\alpha$ times the unique linear $\ell$ normalized by
$$
 f_1\ell=h+gC_2.
$$
Indeed on $s=1$ take $\ell=(h/f_1)\bmod g$ and homogenize the degree-four equality. In particular $C_2$ is a binary quadratic.

Using the $y,h$ pivots, the dualizing trace on $W=z$ and $a=\ell$ equals, up to sign, $1/(6r^2)$ times the coefficient of $u$ in $1/f_1\bmod g$ on $s=1$. This follows by the same branch residue at the vertex as in the reduced-pair note; the terms for binary $W$ have zero residue. Thus it is nonzero exactly when the two values of $(u/s)^3$ differ. On the entire four-dimensional tangent space the alternating form is a scalar multiple of $W_0\wedge\alpha$, where $W_0$ is the $z$ coefficient of $W$.

The $z^2$ coefficients of the two first-order factor corrections are $kr\alpha$ and $kr\alpha C_2$. The protected plane's second ambient variation has $z$-degree at most two, since $F_{aa}=0$ there and $F_{ab}$ has $z$-degree at most one. Hence the residual at $z^4$ is $-(kr)^2\alpha^2 C_2$. The binary-degree-two part of the normal cokernel only quotients out multiples of $g$. If $C_2\bmod g\ne0$, any tangent extending to order two has $\alpha=0$.

For a concrete characteristic-zero lift take $B=2s-u$ and select the two simple roots reducing to 0 and 1 at 13. With $r$ reducing to 5 the trace reduces to 12, while $C_2$ reduces to $-1\bmod g$. The script verifies the derivatives in characteristic zero and both unit computations from the protected data. The chord is transverse at the selected points. These unit tests give **a nonempty Zariski-open subset of the irreducible secant parameter surface** where the pairing is nonzero and the participating motion is obstructed. On this chart the exceptional ordinary-pair test $C_2\bmod g=0$ is the exact binary-sextic identity $f=g f_1\ell+c_0 g^3$ for some constant $c_0$.

## Endpoint exceptions on this chart

If exactly one endpoint is a root of $f_1$, take $\ell$ vanishing at the other endpoint. Then $f_1\ell=g C_2$, with $C_2$ nonzero at the first endpoint because that root is simple. Write $6B^5=hL+gM$ with $L$ linear. At the first endpoint $L\ne0$ since $B^6=k-2\ne0$ in the normalization $s=1$. The $z^3$ residual there has a nonzero $W_0\alpha$ coefficient $-krLC_2$ and its remaining term is a scalar times $\alpha^2$. The available $z^3$ normal corrections vanish at that endpoint (they are multiples of $g$ or $f_1$). Thus $W_0,\alpha$ cannot be independent on an extending plane. The pairing only uses their wedge.

If both distinct slopes are roots of $f_1$, write $L_0=f_1/g$; it is nonzero at the two endpoints. There are 108 such affine unordered endpoint pairs, before the six choices of $r$. Each endpoint has $B^6=k-2$. All are simple selected roots, and $s^2B^2$ is not proportional to $h$ modulo $g$; the script verifies the latter units simultaneously in the split residue field $\mathbf F_{169}$. These checks lift: the endpoint slopes and $B$ coordinates range over simple roots of the two fixed equations in characteristic zero. The degree-four condition from $rzs^2 B^2$ consequently excludes a $z$ coefficient in the $a$ motion. The remaining $a$ motion is binary, with endpoint values $E_i$. The $z^2$ factor correction on the $h$ side is $kr L_0 E$, and that on the $g$ side vanishes. At the endpoints the $z$ coefficient on the $g$ side is $(6B_i^5 W_0+kr B_i^2 E_i)/h_i$. Again there is no ambient $z^3$ term. The resulting obstruction requires
$$
 E_i(6B_i^5 W_0+kr B_i^2 E_i)=0
$$
identically on any extending plane, at each endpoint. Both $E_i$ are therefore proportional to $W_0$ there. The branch traces involve only $W_0$ wedged with the binary $a$ motion, so the pairing vanishes on that plane. This treats **648 characteristic-zero seeds**, separate from the constant-slope rank-four family in the earlier note.

The extension-field search checks all 12,090 unordered pairs of the 156 affine points of $\Gamma(\mathbf F_{169})$ with $s=1$. Of these, 8,325 satisfy the generic nonzero-trace and nonzero-$C_2$ test, 762 have zero trace in the ordinary chart, 2,412 have one cubic root, and 108 have two cubic roots. The [exceptional secant calculation](exceptional-secants.md) treats the remaining 375 constant-slope pairs and 108 nonsimple selected-root pairs. No ordinary trace-positive pair in this sample satisfies the exceptional identity. This last census is over a quadratic field and a specific endpoint family, not a geometric emptiness proof for the exceptional locus.

## Reproduction

```sh
python double_line_census.py < centers > double-lines
python ribbon_gate.py < double-lines
python secant_pair_obstruction.py
python secant_extension_screen.py
```

The file of centers is generated as in the reduced pair note. These tests exclude specified local constructions; the global image and certificate remain open. Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
