# Reduced discriminant on the threefold of weighted lines

**Result for review on the [fixed member](../../data/cyclic-triple-residual/instance.rec).** Let
$$
 W\colon Z^2+LZ+M=0,\qquad D=L^2-4M,\qquad h=2Z+L,\qquad h^2=D
$$
in the [frame notation](cyclic-prym-frame-product.md#a-normalized-frame). Let $\mathcal M$ be the component of weighted lines used there. Its points are spatial lines with a binary cubic $Z$ satisfying the equation identically. Use the closed model in the total space of binary cubics over $\mathrm{Gr}(2,5)$. The projection to the Grassmannian is finite. Indeed it is proper by homogenizing in the cubic variables, since at infinity the square of a nonzero cubic cannot be zero. It has finite fibers by the square-root equation for $h$. Write $H$ for the ample Plücker class.

On this model the cubic discriminant $\Delta=\operatorname{disc}(Z)$ is a section of $6H$. It is generically nonzero by the [open frame calculation](cyclic-prym-frame-product.md#a-normalized-frame). We obtain the following.

* Every surface component of $\Delta=0$ has multiplicity **one**. At its general point the full weighted line scheme is smooth, the cubic has one ordinary double root and its discriminant is a local parameter. The assertion holds also on normalization.
* The full weighted line scheme is integral of dimension three. Only finitely many weighted lines have $Z$ identically zero. No spatial plane has $D$ equal to the square of a cubic on it.
* The locus of points of $\mathbb P^4$ on projected weighted lines with $\Delta=0$ has a reduced hypersurface equation of degree **8928**. A general point of each hypersurface component comes from just one such weighted line.

Here the last locus uses all weighted lines. The proof of equality with the hypersurface is given below. We make no assertion of smoothness along every curve in the discriminant surface. That distinction matters in the [test on the two twists](cyclic-prym-delta-twists.md). Prepared with OpenAI Codex assistance.

## A resultant over a spatial point

Work first over characteristic zero. At a spatial vector $b\ne0$ choose four complementary columns such that the determinant with $b$ is one. Let $d$ range over the complement in those coordinates. Write
$$
       D(b+t d)=\sum D_jt^j,\quad L(b+t d)=\sum L_jt^j .
$$
For $h^2=D_0\ne0$ let $A(t)=h+a_1t+a_2t^2+a_3t^3$ be the square root through degree three. Thus
$$
  2h a_1=D_1,\qquad 2h a_2=D_2-a_1^2,\qquad 2h a_3=D_3-2a_1a_2.
$$
Define $f_j=[t^j](D(b+t d)-A(t)^2)$ for $j=4,5,6$ and put
$$
  g=3\operatorname{disc}\big(A(t)-L(b+t d)\big),\qquad
  B(b,h)=h^{1320}\operatorname{Res}_d(f_4,f_5,f_6,g).                \tag{1}
$$
The degrees in $d$ are $4,5,6,6$. We take the ordinary homogeneous resultant normalized to one on the corresponding pure powers. The last equation is a nonzero scalar times the discriminant of the line cubic.

For regularity at $h=0$, introduce three additional coordinates $z_1,z_2,z_3$ and use $a_i=z_i^i$ in $A$. Take all six coefficients of $D-A^2$ in orders one through six, together with $g$. Their seven-variable resultant is, up to a constant sign,
$$
             (2h)^{4320+2160+1440}
                        \operatorname{Res}_d(f_4,f_5,f_6,g)^6 .       \tag{2}
$$
Indeed with $h$ invertible the first three polynomials have leading terms $-2h z_i^i$ in succession. After removing these leading scalars, use addition of homogeneous multiples to substitute the solved powers in later equations, including the discriminant. The scalars have exponents given by the product of all degrees except the corresponding one. With the last four equations independent of the three extra variables, the three monic equations can be replaced by pure powers without affecting the resultant. For example vary their lower coefficients with the last four forms having no common root. The resultant is then a polynomial without zeros in the lower coefficients, hence constant. Multiplicativity for the powers gives (2).

It follows that $B$ extends by normality on the punctured cone of $W$, smooth by the [quotient description](cyclic-prym-contact.md#the-datum). Its sixth power is the seven-variable resultant times a fixed unit. In that system $d=0$ forces $A(t)^2=h^2$ and all three additional variables vanish. Thus the extended zero condition at **every** point is precisely the existence of a weighted line with $\Delta=0$ through it. Every required $a_i$ has an $i$-th root over an algebraically closed field.

Changing $d$ by a linear form in its coordinates times $b$ makes the triangular binary change of variables on the truncated square root, by uniqueness through degree three. It leaves $g$ unchanged and adds earlier multiples in the last coefficients of the residual sextic. A change of complement basis acts on the resultant by the determinant to power $4\cdot5\cdot6\cdot6=720$. This proves independence for normalized complements. Scaling $b$ by $c$ and $h$ by $c^3$ with the complement temporarily fixed gives weights $2,1,0,6$ on the four forms. The determinant correction for renormalizing the complement is $c^{-720}$. Hence the degree of $B$ is
$$
         3\cdot1320+2\cdot180+144+6\cdot120-720=4464 .
$$
The product
$$
                          N(b)=B(b,h)B(b,-h)                           \tag{3}
$$
descends to a homogeneous polynomial of degree 8928. Its vanishing is equivalent to the required spatial incidence. The seven-variable construction above also proves integrality of the coefficients of (3) on any integral affine chart at primes other than two and seven. Indeed its sixth power is integral by (2) and the norm, and the polynomial ring over the localized integers is normal.

## One line of test points

Use $p=65519$ and vary
$$
              b=(0,1,3,7,4)+s(1,0,5,17,11).
$$
Take the complement with second coordinate zero and the standard remaining columns. Its determinant sign is immaterial since the power is even. For $0\le s<18600$ with $D_0$ a nonzero square, compute (1) on the two sheets. A single failed choice of elimination basis at $s=671$ is omitted. The [replay](cyclic_prym_delta_norm.py) gives 9246 values. Interpolating from the first 8929 gives

| Quantity | Reduction |
|---|---|
| Degree, leading coefficient | $8928,\ 53042$ |
| Values at $0,1,2,3,-1$ | $10781,\ 9917,\ 42614,\ 16200,\ 7121$ |
| $\gcd(N,N')$ on the line | $1$ |
| $\gcd(N,D)$ on the line | $1$ |
| Further values agreeing | $317$ of $317$ |

The reduction computes the characteristic-zero norm modulo $p$ by (1) wherever $D_0$ is a unit. Thus in characteristic zero the homogeneous restriction has full degree, is squarefree and is coprime to $D$ on the projective line. A repeated hypersurface factor, or one in common with $D$, would restrict to a nonconstant homogeneous factor or vanish identically, both impossible. This proves the global squarefreeness and coprimality, including after extending constants.

### Calculating the norm

Set the last direction coordinate to one. For the three equations of degrees $4,5,6$ check the ternary resultant at infinity is nonzero. Use the classical Macaulay formula in degree $\sum(d_i-1)+1$. Index both rows and columns by the monomials of that degree. A row uses the first pure power $x_i^{d_i}$ dividing its index, replacing that power by the form $f_i$. Divide the determinant by the principal minor on indices divisible by at least two of the pure powers, checking that the denominator is nonzero.

In the affine chart the algebra has length 120 by the complete intersection formula. Use the 440 monomials outside the $4\times5\times6$ box in degree at most 13 as pivots, with the same first-divisor rule. Check all these pivots and hence that the box spans, since all degree-13 monomials reduce to degree at most 12. This gives a basis by the length. The reductions of products with the three variables suffice for all further products. Compute the determinant of multiplication by $g$ in this basis and multiply by the sixth power of the resultant at infinity. This is the Poisson product formula for the resultant in (1), valid with multiplicity. The two signs use the same direction algebra. In the second sign one may negate the whole cubic before computing its discriminant.

As an independent check at $s=0,4062,9990,14126,18598$ the replay also uses the full four-variable Macaulay matrices of order 1330 with extraneous minors of order 766 on **both** sheets. It builds $g$ there with the expanded discriminant formula, independently of the multiplication-matrix identity
$$
  3\operatorname{disc}(a,b,c,d)
      =4(b^2-3ac)(c^2-3bd)-(9ad-bc)^2 .
$$
Here the four coefficients are in increasing order. All interpolation and determinant operations are in the prime field.

## From the hypersurface to the weighted line scheme

Over a general point of any hypersurface component, the spatial double cover is étale by coprimality. Exactly one of the two sheet resultants vanishes, and it vanishes simply. We recall why a simple resultant zero suffices scheme-theoretically.

In the affine coefficient space of four forms of the given degrees the incidence with their common projective root is a vector bundle over $\mathbb P^3$, hence smooth and integral. It maps to the resultant hypersurface. Over a dense open there is a unique simple root, by taking the first three forms transverse and the last through only one intersection point. Varying coefficients there, the gradient of the resultant in each coefficient block is proportional to the evaluations of the corresponding monomials at this root. Indeed perturbations of the block vanishing at the root are tangent to the hypersurface. At a smooth resultant point some block is nonzero. Its projectivization lies on the appropriate Veronese by closedness, so recovers a root by a morphism. These inverses agree on overlaps by density. Their compositions are the identities by density and reducedness on the smooth hypersurface and on its inverse image in the incidence. This proves the incidence is an isomorphism there. A simple zero after substitution lands in this smooth locus.

Consequently the incidence with one moving point on the weighted line and with $\Delta=0$ is smooth over the general hypersurface point, with a unique solution. Locally in the point and direction chart this is just substitution into the universal incidence, since the first three equations solve for the cubic coefficients. Removing the discriminant equation leaves a smooth fourfold there by independence of the four differentials. These incidences are also projective line bundles over the corresponding line schemes, locally on the line base.

Every surface of weighted lines sweeps at least a spatial threefold, by finiteness over spatial lines and the absence of a plane with $D$ a square proved below. In detail, if the family sweeps a surface, through a general smooth point infinitely many directions fill its tangent plane, making the surface a plane. All lines of that plane then occur, by properness and dimension. A nonzero sextic on the plane restricting to a square on general lines has even multiplicities along all its prime curves, by transverse intersection. Thus it is a square, and the identically zero case is a square as well. For a discriminant surface the swept threefold is therefore a hypersurface component in (3). The preceding smoothness test applies at the generic point of this surface. A triple root or zero cubic cannot occur there since every first derivative of the discriminant vanishes at either. This proves the multiplicity and smoothness statements, which persist at all divisors of the finite normalization over this locus.

### No extra component of the line scheme

Every component of the full weighted line scheme has dimension at least three by the seven equations on a smooth tenfold. A component that does not sweep $W$ must sweep a spatial hypersurface. Its spatial image cannot have dimension two, since even a plane has a space of lines of dimension only two. Here we use finiteness of the weighted lines over their spatial lines, and finiteness of $W$ over spatial projective space.

Through a general weighted point of that swept hypersurface there would be a positive-dimensional projective family of weighted lines. This family must meet $\Delta=0$ by ampleness, so the spatial hypersurface is a component of $N=0$. At a general point there the resultant test above gives just one reduced incidence with $\Delta=0$, also upon fixing the point. Take any reduced integral projective curve in the family. If $\Delta$ is identically zero there we already have a contradiction. Otherwise the zero scheme on the curve has length $6\deg H\ge6$ and embeds into that one reduced point, again impossible.

Thus all components sweep $W$. Over a general point with $h\ne0$ the direction scheme is finite, since $N\ne0$ there rules out positive-dimensional families by the same ampleness argument. Its three equations in $\mathbb P^3$ give length 120. All 120 sheets already come from the selected component. Indeed the [marked zero calculation](cyclic-prym-root-lines.md#recovering-the-selected-frame-and-the-volume) gives 120 distinct lines through a general point over $Z=0$, each on this component, with evaluation étale at those marks. One can see the latter directly by taking the finite étale marked cover and adding the parameter along the line, where $Z$ has derivative one. Each sheet then contributes to the generic evaluation degree, for example by lifting over a strict henselian neighborhood. Consequently there is just one component, of dimension three, generically reduced. The seven equations have the expected codimension, so the scheme is locally a complete intersection and has no embedded components. This gives integrality.

## Two boundary tests at five

We give details for the [finite replay](cyclic_prym_delta_planes.py). Use the [divided equations for spatial lines](cyclic-line-dimension.md#divided-equations) $E_j(P,Q)$, $j=2,3,4$, computed from $7M(P+tQ)$ by dividing coefficient $j$ by five before reduction. The coordinates are in record order with $T=0$. Write $H_5(P,Q)=P^{[5]}\cdot Q$. Work over the geometric residue field, lifting an integral basis of a spatial subspace over a valuation ring. The divided coefficients are integral polynomials and depend only on the reductions. The special finite-field encoding is $a+5b$ for $a+b\eta$ with $\eta^2=2$ over $\mathbb F_5$.

### No plane with a square restriction

Suppose on a spatial vector three-plane we have $M=-A^2+L^2/4$ for a cubic $A$. After lifting a basis, $A$ has integral coefficients by the multiplicative Gauss norm. Modulo five its reduction cannot be zero, since a totally isotropic three-plane for $H_5$ in five variables is impossible by dimensions. Its reduction is a pure cube. Indeed each partial of the square is a fifth power of a linear form, and some partial is nonzero. Thus the plane has a two-dimensional kernel $U$ in the sense that its restricted Fermat form is a sixth power up to scale with this kernel. Polarization shows that the plane is both the right and the left perpendicular of $U$ for $H_5$. In particular $U^{[25]}=U$ by taking perpendiculars for the ordinary dot product, so $U$ is defined over $\mathbb F_{25}$.

Over the valuation ring lift coordinates so the reduced cube is in the first coordinate $t$. Remove the two $t^2$ cross coefficients of $A$ by translation of $t$, using the unit leading coefficient. The terms $t^4$ times a binary quadratic and $t^3$ times a binary cubic in $A^2$ are divisible by five, since this holds integrally in $M$ and $L$ is divisible by five. It follows that
$$
                     A=a t^3+5t B_2+5B_3
$$
with integral binary forms. This argument works also under ramification. On any two vectors in the kernel the three divided equations must vanish, by choosing lifts in $t=0$. Also $E_4(P,Q)=0$ for **any** $P$ in the plane and $Q$ in the kernel. Indeed the terms linear in $5B_j$ in the square have binary degree at most three, and the remaining cross terms are divisible by 25.

Enumerate reduced row bases of all isotropic $U$ over $\mathbb F_{25}$. For each pivot pair impose norm $-1$ on the free triples of the two rows, their prescribed earlier zeros and mutual orthogonality. The count is 393876. Just 270 pass the three divided equations on the basis. Test $E_4$ by lifting each of the first four spatial coordinate directions in turn to the perpendicular, correcting the two pivots and taking zero for a pivot direction. Test also its sums with each row. Use for $Q$ the two rows and the first row plus one, two or three times the second. The successive survivor counts are $162,162,108,0$. This excludes every plane.

### Only finitely many zero cubics

The equations here are simply those for a line on $M=0$. Use the spatial vectors
$$
       r=(20,15,15,12,23),\quad s=(22,18,3,3,9),\quad u=(6,4,0,0,1).
$$
Their span is the perpendicular of $U=\langle r,s\rangle$ and has restricted norm the sixth power of the $u$ coefficient. A line meeting a characteristic-zero lift of this projective plane must reduce to a line meeting $\mathbb P(U)$ at a point $P$. For each of the 26 points defined over $\mathbb F_{25}$ take $Q$ in $P^\perp/P$ represented by setting one coordinate to zero. The three divided equations and the norm in the three remaining variables have degrees $2,3,4,6$. Their multiples span all 45 monomials of degree eight, checked by rank 90 over the prime field. Thus no direction survives over the algebraic closure.

Otherwise $P=r+\lambda s$ with $\lambda^{25}\ne\lambda$. The two polar equations force $Q$ into the perpendicular of $U$, since the multipliers $\lambda^5$ and $\lambda^{1/5}$ are distinct. The norm forces the reduced line to be $\mathbb P(U)$ itself, already excluded at the rational points. Thus no line meets the lifted plane. Meeting a projective plane in $\mathbb P^4$ is a Plücker hyperplane condition, so every positive-dimensional projective family of lines would meet it. This proves finiteness. All reductions can be made over finite extensions since the incidences have algebraic coefficients. The test plane lifts over the quadratic number field obtained by lifting $\eta^2=2$.

## Replay

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint 0.9.0. From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_delta_planes.py"
python3 -B "$d/cyclic_prym_delta_norm.py" --jobs 3
~~~

The second program accepts a different positive process count. For an interrupted calculation, a split replay uses `--part i` in place of `--jobs 3` for each $i=0,\dots,23$, saving the two-column output separately. Repeat any incomplete part. Then use `--merge` followed by all 24 output filenames in one invocation to check interpolation. The merge checks the table supplied to it. Verification from the protected polynomial requires generating the parts or running the unsplit command. The computations certify finite assertions. The resultant and geometric arguments require review.
