# First displacement order and the index-fourteen obstruction at 4902984

Every characteristic-zero denominator over the binary point \(p=4902984\) has even absolute ramification index \(e\ge16\). This concerns the three-hyperplane ordinary degree-nine construction. The [affine-scale calculation](nonic-affine-nilpotence.md) puts any such denominator on the required affine chart. The existence of a denominator remains open.

## Two square identities detect the full first plane

Use the original physical coordinates on \(z_3=1\). Normalize \(v(2)=1\), and put \(r=\min_i v(z_i-p_i)\). The [local-factor calculation](nonic-local-factors.md) proves \(0<r<1/6\). For any \(t\) of valuation \(r\) in the denominator field, the residue of \((z-p)/t\) is \(a d_0+b d_1\) for some residue-field coefficients \((a,b)\ne(0,0)\). The nonzero indices of the two binary vectors are
\[
 d_0:\ 0,7,12,17,22,\qquad d_1:\ 6,12,19,20.
\]

Let \(q_i\) denote the original primitive physical quadrics in replay order and put
\(P=q_9+q_{10}+q_{11}+q_{12}+q_{13}+q_{14}+q_{18}+q_{25}\).
The following polynomials have integral coefficients:
\[
 J=(z_1^2-P)/2,\qquad H=(z_{16}^2-q_{18})/2,\qquad
 K=((z_{11}-z_1)^2-q_{17}-P)/2 .
\]

| Polynomial | Value modulo two at \(p\) | Differential on \(a d_0+b d_1\) |
| --- | ---: | --- |
| \(J\) | 1 | \(a+b\) |
| \(H\) | 0 | \(a+b\) |
| \(K\) | 0 | \(b\) |

On the denominator, \(z_1^2=2J\), hence \(v(z_1)=1/2\) and \(e\) is even. The two ratios \(f=z_{16}/z_1\), \(g=(z_{11}-z_1)/z_1\) belong to the same field as the denominator. Their squares are \(H/J\) and \(K/J\). In their first-order expansions, the even constant terms have valuation at least one, and every quadratic displacement term has valuation at least \(2r\). Thus
\[
 \overline{f^2/t}=a+b,\qquad \overline{g^2/t}=b .
\]
At least one residue is nonzero. Consequently \(\min(v(f),v(g))=r/2\), and the first displacement order \(er\) is a positive even integer. This excludes indices 8, 10 and 12. At index 14 the bound \(r<1/6\) forces \(r=2/14\).

## A single chart excludes index fourteen

Write \(L_i\) for the 25 integer linear forms in the [weight table and identity](nonic-index-fourteen-witness.json), and \(w_i\) for their listed orders. Their matrix has odd determinant. Every putative index-fourteen denominator satisfies \(14v(L_i)\ge w_i\). The anchor has weight zero. Centered physical forms have order at least two, and those whose differentials kill both first directions have order at least three. For every row of weight 7, 8 or 9 the replay constructs an integral \(H_i\) such that \(L_i^2=2H_i\) on the denominator. For weight 7 its residue is one. For weights 8 and 9 it vanishes at the center, so \(v(H_i)\ge r\). For weight 9 its first differential also vanishes on the whole plane, so \(v(H_i)>r\). Discreteness of the original field gives the displayed integer orders before extending scalars.

Choose \(\pi^{14}=2\) in an algebraic closure. Substitute \(L_i=\pi^{w_i}y_i\). Each \(y_i\) is integral. The residues of the anchor and of \(z_1/\pi^7\) are both one, the latter because its square reduces to one. This argument permits every residue field and every unit part of the original field's ramification.

Transform the 28 quadrics by the inverse matrix of linear forms. For degrees two and three, take their weighted monomial multiples and divide each by its smallest common power of \(\pi\). Reduce the resulting polynomials coefficientwise. When an integral combination has zero reduction, divide by \(\pi\) again. The verified binary ranks are 28 and 700. Digits are carried in steps of 14 since \(\pi^{14}=2\). Every retained reduction vanishes at the residues of any putative lift.

The stored identity selects ten quadrics and two cubics from these spaces. After setting the two unit residues to one, their displayed polynomial multiples sum to \(1\) over \(\mathbb F_2\). The replay verifies membership of each selected polynomial and multiplies out the identity. This excludes the entire index, including all extensions of the binary residue field.

From the repository root, the two checks can be run with

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_first_order_parity.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/nonic_index_fourteen.py
~~~

The [weighted tests in degrees three and four](nonic-weighted-denominator.md) subsequently exclude indices 16 through 26.
