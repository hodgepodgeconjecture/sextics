# The unique first direction at 4902984

Any characteristic-zero denominator reducing to the binary point 4902984 has first direction
\[
 [a:b]=[1:1]
\]
in the [physical first plane](nonic-first-order-parity.md). This holds at every ramification index and over every residue extension. The equal direction remains a necessary condition. On the normalized square chart below, its only nonzero first coordinate is \(Y_{11}\).

## Passing to the normalized square coordinates

Use \(v(2)=1\) and let \(r\) be the least valuation of the original physical displacements. The previous local calculation gives \(0<r<1/6\). Choose \(\pi^2=2\) in the algebraic closure. For each of the nine binary square forms \(L_j\) of the original 28 quadrics, form \(H_j=(L_j^2-P_j)/2\), with \(P_j\) an integral sum of quadrics. Replace one pivot coordinate per form by \(Y_j=L_j/\pi\), retaining the other physical coordinates and the anchor \(z_3=1\). Every lift gives integral \(Y_j\), and its residue is the square root of \(H_j(p)\). These residues are binary.

Choose \(t\) of valuation \(r\) so that \((z-p)/t\) reduces to \(ad_0+bd_1\). Put \(\tau^2=t\). On the new chart the displacements have valuation at least \(\lambda=r/2\). For a normalized pivot, the square of its displacement divided by \(t\) reduces to \(dH_j(p)(ad_0+bd_1)\). Indeed the even constants and the cross term from subtracting the binary center have valuation at least one, and higher physical displacement terms have valuation at least \(2r\). The other coordinates have displacement valuation at least \(r\). Thus the leading vector after division by \(\tau\) has coefficients \(A=\sqrt a\), \(B=\sqrt b\) in a binary plane. The checked differential matrix has rank two, so this vector is nonzero.

## The degree-eight equation

The replay transforms the physical quadrics exactly, forms all cubic and quartic monomial multiples, and divides dependencies by \(\pi\) until their binary ranks reach 700 and 8722. It retains both coefficient digits modulo \(\pi^2\). Since \(\pi^2=2\), these digits multiply in \(\mathbb F_2[\pi]/(\pi^2)\).

Center the equations and choose an invertible Jacobian minor to eliminate 13 dependent displacements. The other 11 are free coordinates \(x\). To track both digits through this substitution, write each equation as \(f+\pi g\) modulo \(\pi^2\). Let \(E\) be the linear tangent parametrization with identity free block. Solve for the dependent constant correction \(\pi c\) using the selected minor. Before the dependent slope correction, the coefficient of \(\pi x\) is \(dg(0)E+B_{f_2}(c,E)\), where \(B_{f_2}\) is the polarization of the quadratic part of \(f\). A second solve with the same minor gives the dependent slope correction and hence the divided slopes for every equation.

Cancel all ordinary terms of degree below eight in the full eleven free variables. Track the divided constant and all eleven divided slopes during elimination. Multiplying an equation by \(x_i\) carries its divided constant into the \(i\)-th divided slope. Restrict the eighth homogeneous part to the two-dimensional leading plane after canceling the lower terms. The resulting row space contains
\[
     (A^8+B^8,\ 0,\ 0^{11}).
\]
Consequently there is an integral relation in the completed local chart whose constant and linear coefficients are divisible by \(\pi^2\), whose degree-two through degree-seven coefficients are divisible by \(\pi\), and whose eighth-degree restriction is the displayed polynomial. The unit Jacobian minor justifies formal substitution over the complete valuation ring. The series converge on displacements of positive valuation.

The constant and linear terms have valuation at least one. Terms of degrees two through seven have valuation at least \(1/2+2\lambda\), and terms above degree eight have valuation greater than \(8\lambda\). The established inequality \(r<1/6\) gives \(8\lambda<1/2+2\lambda\) and \(8\lambda<1\). Dividing by \(\tau^8\) and reducing therefore gives \(A^8+B^8=0\). In every residue field of characteristic two this implies \(A=B\), hence \(a=b\ne0\).

## A parameter in the original denominator field

Set \(g=(z_{11}-z_1)/z_1\). The [physical square identity](nonic-first-order-parity.md) gives \(\overline{g^2/t}=b\). Since \(a=b\ne0\), every possible denominator on this factor satisfies
\[
 v(g)=r/2,\qquad \overline{(z-p)/g^2}=d_0+d_1 .
\]
Thus the next local calculation can use a single parameter in the original field. The nonzero physical coordinates of this normalized first displacement are \(0,6,7,17,19,20,22\).

For \(V=z_6+z_{12}\), the constant is two and the first displacement has coefficient one. Thus \(V/g^2\) has residue one. The [affine-scale identities](nonic-affine-nilpotence.md) now give three further conditions on this same chart. With \(W=V+z_7+z_{13}\), the residue of \(W/g^4\) is one, the residue of \(z_{23}/g^4\) is zero, and \(v(z_0-z_7)=3/2-r\).

The [exact replay](nonic_split_direction.py) runs from the repository root with

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_split_direction.py
~~~
