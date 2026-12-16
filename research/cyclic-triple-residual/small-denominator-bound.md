# No homogeneous support of degree at most six for the protected class

For the fixed cyclic-triple-residual sextic over the complex numbers, any homogeneous certificate denominator has degree at least seven. This includes arbitrary coefficients and denominators with no diagonal symmetry. Equivalently, the target cannot be supported on the intersection with any ambient hypersurface of degree at most six meeting the sextic properly, by the repository's [prescribed-support theorem](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity). The bound concerns the degree of the ambient equation. It does not bound the degree of a resolution of a divisor.

## Reduction to a projective system in 35 variables

Write $R=\mathbb C[Z_0,\ldots,Z_5]/J(F)$ and $A=X_0^3Y_0^3$. Multiplying both numerator and denominator by a homogeneous factor leaves the rational field unchanged, so it suffices to examine degree six. For the [normalized ordinary equations](../../docs/05-computation.md), any certificate has a numerator $N$ of degree seven satisfying
$$
 N(F)=AD,\qquad D\operatorname{div}N-N(D)=F C
$$
for a polynomial $C$. The right side of the second equation is retained throughout.

Multiplication by $A$ from $R_6$ to $R_{12}$ is injective. The [replay](small_denominator_bound.py) computes image dimension 426 at 101, using monomial multiples of the six partials and appending all degree-six multiples of $A$. The source has dimension $462-36=426$. For the lift in characteristic zero the ranks of the Jacobian spaces must also be controlled. The six partials are a regular sequence in characteristic zero by smoothness (also seen by reducing the integral model at 5). In degrees 6 and 12 their dimensions therefore follow from the Hilbert series $(1+t+\cdots+t^4)^6$. The replay checks the Jacobian ranks in both relevant degrees at 101 against these dimensions. Hence the quotient matrices are defined with unit pivots over the integers localized at 101, and a unit minor proves injectivity over the rationals and over the complex numbers.

Consequently $D=L(F)$ for a linear vector field $L$. Euler's identity allows one diagonal coefficient of $L$ to be set to zero. In detail, replacing $D$ by $D+cF$ and $N$ by $N+cA E/6$ preserves the first equation and the second modulo $F$, where $E$ is the Euler vector field. This change cannot turn a denominator coprime to $F$ into zero. There are 35 remaining coefficients. Any lift of the first equation has the form $N=A L+K$, where $K(F)=0$. Koszul generation for the regular sequence of partials implies each entry of $K$ belongs to $J(F)$.

Reduce the second equation modulo $J(F)$. Both $D$ and $F$ vanish there. Only $-A L(D)$ remains. Since $L(D)$ has degree six, the same injectivity gives $L(D)\in J(F)$. The derivatives of the coefficients of $L$ contribute multiples of first partials. This yields the necessary quadratic condition
$$
 \sum_{i,j}F_{ij} L_i L_j=0 \quad\text{in }R_6.
$$
This deduction uses only a necessary consequence of the ordinary equations and allows arbitrary $C$ and all Koszul corrections.

## Exact projective emptiness check

The integral form $7F$ is used for arithmetic. In degree six its Jacobian space has the 36 independent columns $Z_j(7F)_i$. They remain independent at 101. Reduction of the Hessian condition modulo these columns gives 301 independent quadratic equations at that prime. The computation groups monomials by the three weights $(m_{X_2}\bmod 3,(m_{X_0}+2m_{Y_2})\bmod 3,(m_{Y_0}+m_{Y_1}+m_{Y_2})\bmod 2)$. All 35 unknowns remain in the same system: products between different weights are included.

Multiplication of the quadrics by the 35 variables and row reduction in two cubic weight spaces give the individual cubes of all 30 off-diagonal coefficients. All must vanish over the algebraic closure of the finite field. Substitution leaves five diagonal variables. For the remaining homogeneous ideal a Gröbner basis has pure leading powers with exponents $2,2,2,3,5$ on the five variables. Thus its affine zero set has dimension zero and contains just the origin. The projective special fiber is empty.

The original homogeneous quadratic system defines a closed subscheme of projective 34-space over the integers localized at 101. Independence of the Jacobian columns ensures the reductions above are its quotient equations. The image of a projective scheme is closed, so emptiness of this special fiber excludes any characteristic-zero projective solution. This use of a prime certifies all complex denominators at once. Testing only rational finite-field points would not give the bound.

Run `python research/cyclic-triple-residual/small_denominator_bound.py`. The checks use the hash-bound instance and exact integer, finite-field and symbolic polynomial arithmetic. Prepared with OpenAI Codex assistance for the research branch.
