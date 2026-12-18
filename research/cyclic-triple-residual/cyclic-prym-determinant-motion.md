# Four motions with six independent alternating traces

**Construction for review.** One determinant and two products give four actual local parameters of motion on a general sextic with the symmetries of the [protected member](../../data/cyclic-triple-residual/instance.rec). The six alternating traces are independent in cohomology. In particular **every tangent plane in this four-space works** for the invariant summand $W$. For each such plane we construct a first-order displacement of the sextic out of the cubic pullback locus preserving both tangents to first order.

This is a moving relation in a universal family. It differs from the [fixed quadric example](cyclic-determinant.md), where the trace is zero. The new construction so far works for actual surfaces only in the cubic family. There it detects $W$, on which the rotation of $T$ is trivial. To apply [propagation and specialization](cyclic-prym-cubic-locus.md) to the protected pair $V^+,V^-$ we still need a surface off that locus, or a different source of a supported class. **The protected certificate remains open.** Prepared with OpenAI Codex assistance.

## A family and a slice for its motions

Give $u,v,T,x,y,w$ weights $2,0,0,3,3,1$ modulo six. Write $G$ for this order-six action and $\delta$ for rotation of $T$ by a primitive cube root. For $e=0,1,2$ let $P_e$ be the sextics of weight zero with $T$-exponent $e$ modulo three. Use the map
$$
           \Phi(M,f)=\det M+f_0 f_1+f_2 f_3.
$$
Take quadrics for the entries of $M$ with the displayed weights, and cubics for the $f_i$ with the following weights,
$$
   \begin{pmatrix}0&2&4\\2&4&0\\4&0&2\end{pmatrix},\qquad
                          (0,0,3,3).
$$
Let $E_e$ be the space of these thirteen entries with $T$-exponent $e$ modulo three. The dimensions for the three residues in order are
$$
    \dim E_e=59,20,9,\qquad \dim P_e=49,27,16 .
$$
Take a general point $p\in E_0$. Let $J_e:E_e\to P_e$ denote the differential of $\Phi$ there. The [replay](cyclic_prym_determinant_pair.py) gives
$$
              \operatorname{rank}(J_0,J_1,J_2)=(49,20,9)                \tag{1}
$$
where the ranks are taken separately. Thus $\Phi$ on $E_0$ dominates $P_0$, which contains the entire [original line](cyclic-prym-line.md). In particular the general sextic here is smooth. The fiber in $E_0$ is smooth of dimension ten near $p$.

Freeze one nonzero coefficient in each of $M_{00},M_{01},M_{02},M_{10},f_0,f_2$ with indices starting at zero. In each slot take the first monomial in descending lexicographic order among the allowed terms in $E_0$. These fix the four independent row and column scalings preserving the determinant and the two independent inverse scalings of factor pairs. Indeed the row and column infinitesimal scalings have sums zero in the first row and the first column's second entry once the chosen coefficients are fixed. The determinant condition then gives zero in the last entry of that column as well, so they act trivially. This slice in the fiber is smooth of dimension four near $p$. Write $K_0$ for its tangent space.

## Independence of the six classes

Apply the [determinant test (1)](cyclic-prym-determinant-pair.md#the-small-test). In the quotient by the four cubics take quartic unknown $B_{ij}$ of weight $-l_i-l_j$ for $l=(0,2,4)$. This restriction suffices even for inconsistency. Indeed decompose a general solution by the excess of its entry weights over these ones. Multiplication on the left by $M$ then gives weights $l_i-l_j$ with the same excess, and multiplication on the right gives $l_j-l_i$ with that excess. The right sides in the test have zero excess. We allow **all** powers of $T$ in solving for $B$.

The four cubics are a regular sequence generically since one may choose $u^3,v^3,x^3,y^3$. For weights $0,2,4$ the dimensions of the quotient in degree four are $20,17,17$ and in degree six are $42,42,42$. These follow by counting monomials with the Koszul resolution. The number of quartic input coordinates is therefore $3\cdot20+6\cdot17=162$. The rank of the left sides is **at most 161** since $B=\operatorname{adj}M$ is a solution of the homogeneous equations, nonzero in the quotient generically. For example with the displayed regular sequence one can take $M_{00}=v^2$, $M_{21}=x^2$ and all other entries zero. One of the minors is $v^2x^2$.

Use the four tangent directions in the slice and adjoin the six right sides for their unordered pairs. The finite ranks are
$$
  \begin{array}{c|rr}
     &1009&1013\\\hline
  \text{left sides alone}&161&161\\
  \text{including the six pairs}&167&167 .
  \end{array}
$$
In the replay one can keep all 198 quartic monomials before quotienting in the domain. For each matrix output we remove the scalar part by subtracting its last diagonal entry on the other two diagonal positions and dropping the last entry. The matrix then has $16\cdot42=672$ rows. The replay also checks the squares and symmetrized products against the same boundary space.

All rank lower bounds hold at the generic point in characteristic zero. To see this for the varying quotients take monomial bases using minors for multiplication by the cubics. The dimensions at the test points agree with the generic dimensions, as the replay checks. Thus one can use these minors as local frame denominators. The slice tangent basis likewise lifts rationally using a unit maximal minor. Changes of tangent basis act invertibly on the six alternating pairs modulo the left sides. Hence the rank 167 gives six additional dimensions over the generic point, by the upper bound 161.

By the trace proof these are six independent supported classes. They are $G$-invariant and fixed by $\delta$. For instance each monomial term in the determinant factor trace before spatial derivative extraction has the total weights of two determinant products, using the adjugates. The other factors have weight zero in pairs. All entries are fixed by $\delta$. The two spatial volume shifts in the residue identification, or equivalently cancellation of the extracted spatial differential weight against the residue volume, give the stated characters. Thus they are in $W^{1,3}$, with $W$ of types $(13,66,13)$ in the order $(3,1),(2,2),(1,3)$. The same spread and specialization argument as for the [enlarged family](cyclic-prym-cubic-locus.md#from-one-moving-relation-to-the-fixed-member) applies to $W$ alone over $P_0$, using its irreducibility on the line. This construction supplies no direct trace in the other two summands.

### Direct calculation in the spatial Jacobian

There is an [independent check](cyclic_prym_determinant_direct.py) of the six classes. This uses the full supertrace in the spatial variables. It does not need the complex (2) in the test.

Use $Z=T^3$ on $E_0$. Write $F$ as a quadratic in $Z$ with constant leading coefficient $\lambda\ne0$, let $Z_*$ be the zero of $F_Z$, and set $Q=F|_{Z_*}$ in the five other variables. Each trace coefficient has the form $3T^2 G(Z)$ by changing the spatial differential from $dT$ to $dZ$. For any such expression lying in the six-variable gradient ideal, projection to $T$-exponent two modulo three followed by division by $3T^2$ and evaluation at $Z_*$ puts $G(Z_*)$ in the five-variable gradient ideal of $Q$. Indeed $F_T=3T^2 F_Z$ and $Q_i=(F_i)|_{Z_*}$ for each other variable. The coefficients $G(Z_*)$ have degree sixteen and weight three. Generically $Q$ is smooth, by dominance and the Fermat example. In that degree and weight there are 819 monomials and the quotient has dimension thirteen by the regular gradient sequence, or by counting Fermat box labels.

The independent calculation uses the same coefficients but solves for the four motions by evaluating the differential at points. Its rank 49 is already the maximum. It evaluates
$$
      \operatorname{tr}\big((dM\wedge dP)^2\big)
                   \wedge df_0\wedge df_1\wedge df_2\wedge df_3,
             \qquad P=\operatorname{adj}M,
$$
which differs from the full supertrace by a nonzero numerical factor. All derivatives are taken before substituting $Z_*$. At each of the two primes, evaluation of the spatial gradient multiples at 840 points gives rank **806**. Adding the six traces raises the rank to **812**. Only the lower bounds use evaluation. The generic upper bound $819-13=806$ for the gradient multiples gives the independent characteristic-zero check.

## Moving the ambient sextic as well

Let $a,b$ span **any** plane in $K_0$. For $e=1,2$ write $C_e=P_e/J_e E_e$, of dimension seven in both cases. Use the second derivative of $\Phi$ to form the linear map
$$
       D_{a,b,e}: E_e\longrightarrow C_e\oplus C_e,\qquad
 n\longmapsto \left([\Phi''_p(a,n)],[\Phi''_p(b,n)]\right).              \tag{2}
$$
For $e=1$ the kernel has dimension at least six. There are only five independent directions in $P_1$ tangent to the [cubic pullback locus](cyclic-prym-cubic-locus.md#exactly-where-the-cubic-projection-stays-hodge) at a general $\Phi(p)$. In fact write $Z=T^3$. Those directions are generated by
$$
       T\,\partial_v F,\qquad T h\,\partial_Z F
$$
with $h$ in the four-dimensional space spanned by $v^2,x^2,xy,y^2$. In $P_2$ the cubic locus gives just $T^2 v\,\partial_Z F$. These are the derivatives of the cubic parametrization. Together with $P_0$ they have the full dimension 55 generically, already by independence at Fermat. Here and below use the branch of cubic pullbacks from the given $T^3$ parametrization. Near Fermat its image locally agrees with the smooth analytic Hodge locus of the transported projector onto $W$, by the cited proof. We can take general points of $P_0$ in this neighborhood.

All six trivial displacements lift to the entries by the corresponding substitutions. They satisfy (2) since the same substitution works along every vertical motion. By injectivity of $J_1$, we can choose $n\in\ker D_{a,b,1}$ with $H=J_1 n$ outside the tangent space to the cubic locus. For $a'=a$ and $a'=b$ there is then a unique $m_{a'}\in E_1$ with
$$
              J_1m_{a'}=-\Phi''_p(a',n).
$$
Consequently at $p+s n$ above $F+s H$ both $a+s m_a,b+s m_b$ are vertical modulo $s^2$. The trace remains nonzero modulo $s$. This construction uses no condition on the two-plane beyond its dimension.

For a general two-plane the choice of $n$ is unique up to scaling and the five trivial displacements. For three independent general tangents together only the five trivial choices remain. The replay gives ranks $7,14,15,15$ with one through four general tangents in (2) for $e=1$, and $7,8,8,8$ for $e=2$. The trivial displacements and the sizes bound these ranks above. The finite checks on subsets of one tangent basis give the lower bounds for general tuples.

## An equation for continuing

On the slice near $p$, solve 78 of the output coefficients, taking all 49 from $P_0$ and full column minors of $J_1,J_2$ for the other 29. Keep four local coordinates on the vertical fiber. These are étale implicit equations by (1). Fourteen remaining output equations must hold on a surface in those four coordinates **for the same ambient polynomial**. Their first variations in direction $H$ are the two seven-dimensional cokernel tests along the central fiber. In particular (2) solves the value and two first derivatives of these tests for a nontrivial displacement. It does not solve them along a surface.

One constructive goal is to find such a surface by choosing the ambient deformation together with its two vertical coordinates. Near a point where the six traces are independent, any plane in the four free coordinates will still give nonzero trace if it is tangent to an actual smooth surface in the fiber. Indeed the Jacobian class calculation varies regularly, and one can use the four implicit tangent vectors before imposing the remaining equations. To apply propagation, require an irreducible coefficient family containing the original line in its closure, escaping the cubic pullbacks, with the surface on a very general fiber.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_determinant_pair.py"
python3 -B "$d/cyclic_prym_determinant_direct.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. The replay checks the explicit ranks over the two primes. The complex, support, deformation and specialization arguments are mathematical arguments for review.
