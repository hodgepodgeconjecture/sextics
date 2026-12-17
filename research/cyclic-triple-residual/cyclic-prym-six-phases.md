# Changing the three phases on six components

**Example over $\mathbb C$ on a different field.** A single discriminant, a single holomorphic three-form upstairs, and the same six double components give opposite answers to the [double-cover test](cyclic-prym-double-interpolation.md). This construction gives arbitrarily many independent nonextensions. Its role is to test a mechanism for finding a mark. No map to the protected weighted-line field is asserted. Prepared with OpenAI Codex assistance.

## Choosing the two quartics

On $Y=\mathbb P^1\times\mathbb P^2$ take $H=\mathcal O(2,n)$ with $n\ge1$. Use affine coordinate $z$ on the line. Put $s=\sqrt{-3}$ and write
$$
 \phi_\pm=z^4\pm2sz^2+1,\qquad Q=z(z^4-1)
$$
in degrees four and six, so $Q$ has its sixth zero at infinity. Then
$$
               \phi_+^3-\phi_-^3=12s Q^2 .                           \tag{1}
$$
For a way to find (1), seek two quartics with different cube-root ratios to first order at prescribed points. In the degree-minimal case of six simple points, the difference of cubes has degree twelve. Allocate two points to each phase. Each difference $\phi_--\zeta\phi_+$ must be a multiple of the squared quadratic for its pair. Take the pairs $0,\infty$ and $z^2=\pm1$. Their squares are dependent by $(z^2+1)^2-(z^2-1)^2=4z^2$. This gives (1), with ratios $1,\omega^2,\omega$ in that order for $\omega=(-1+s)/2$.

For plane coordinates $[U:V:W]$ put
$$
       d=W^{2n},\quad R=U^{6n}+V^{6n}+W^{6n},\qquad
       P_\pm=d\phi_\pm,\qquad
       \delta=P_+^3+Q^2R=P_-^3+Q^2(R+12s d^3).
$$
Both residual plane curves are smooth. The two pencils $t_\pm=-P_\pm^3/\delta$ are nonconstant. Both multiplier ideals for $C_\pm=\delta-P_\pm^3$ at coefficient one half are exactly $(Q)$, even though the pencil has common zeros. No component of $Q=0$ lies in $\delta=0$.

## A regular input

Choose any nonzero homogeneous form $g$ of degree $3n-3$ on the plane. In the affine chart $W=1$ write $du\wedge dv$ for the plane volume in $u=U/W,\ v=V/W$. Suppress the volume $dz\wedge du\wedge dv$ in twisted top forms. Use
$$
 \Lambda_0=d\left(\tfrac23\phi_- Q'-Q\phi_-'\right)g
                         =-\tfrac23 d\phi_+^2 g .
$$
Its coefficient has bidegree $(8,5n-3)$ as required for $K_Y+5H$. The three-form $\Omega=\rho\Lambda_0/\delta$ with $\rho^6=\delta$ is regular on a smooth projective cover. To see this set $R_-=R+12s d^3$. On a further cover write
$$
            x=-P_-/\rho^2,\qquad y=Q\sqrt{R_-}/\rho^3 .
$$
Then $y^2=1+x^3$ and
$$
           \Omega=\frac{dx}{y}\wedge
               \frac{g\,du\wedge dv}{\sqrt{R_-}} .
$$
Indeed the $dz$ coefficient of $dx/y$ is obtained by differentiating $P_-^3+Q^2 R_-=\delta$ with the plane fixed. The plane factor is a regular canonical form on the smooth double plane, by adjunction. The identity proves regularity on a simultaneous resolution, and normalized trace gives regularity of the three-form on the original sixth-root model. All differential tests here can therefore use the same input $\Omega$.

## Two interpolation problems

The candidate $\beta$ has coefficient of bidegree $(4,3n-3)$. For $P_+$ take
$$
                         \beta=-\tfrac23\phi_+ g .
$$
It already gives $\Lambda_0/P_+$ identically, so the pairing vanishes.

For $P_-$ the six required values are those of $\frac23 Q'g$ at the simple zeros of $Q$, using the derivative of the local equation in each regular chart. This follows from the first display for $\Lambda_0$. Fix a plane point where both $d$ and $g$ are nonzero. Along that line, $\beta/Q$ after trivializing the plane factor is a meromorphic differential on $\mathbb P^1$ with possible poles only at those six simple zeros. All six residues would be the same nonzero value $2g/3$. This contradicts the residue theorem. Thus the pairing for $P_-$ is nonzero. In the other direction the six residues sum to zero because each cube root of unity occurs twice.

This works for every nonzero $g$. The rank of the obstruction for the minus sign is
$$
                         \binom{3n-1}{2},
$$
also the dimension of $H^1(Y,\mathcal O(-2,3n-3))$ by Künneth. For example $n=5$ gives $91$. These dimensions belong to the example and carry no information by themselves about the protected Hodge structure.

## Verification

Run `python3 -B research/cyclic-triple-residual/cyclic_prym_double_interpolation.py` with SymPy. Besides checking the identities, the [replay](cyclic_prym_double_interpolation.py) uses both line charts to enumerate all $3^6$ phase assignments on the six doubled points. It solves for a quartic meeting the prescribed jets relative to $\phi_+$, and for a possibly different quartic meeting the prescribed values of $\beta$ with $g=1$. Exactly 90 assignments pass the quartic value test, and just six pass the jet test. They are the three constant multiples of each of the two displayed choices. All three multiples of the minus choice give nonextension.
