# Two vertical lines in the genus-28 family

Use the [multisection notation and replay](cyclic-quartic-multisection.md). There is an actual limit at which $D$ and $J$ have two common roots. The horizontal source has genus 26 and there are two vertical lines, each attached twice. In the pencil $F_{\rm I}-\tau kE$ the marked stable map still has just two tangent parameters and both come from reflection I. In particular this degeneration gives no branch toward the protected member.

We consider maps to the weighted base times the pair parameter line, with the pair identity on the open where it is defined. At simple zeros and poles of $a$ require $R=0$, and at simple preimages of $\pm1$ require $K=0$. These conditions on actual maps follow from the poles in the identity. They are closed on the simple-mark open, so they apply to the reduced germs under consideration. Only the marks explicitly used below need be tracked. The vertical components occur inside the boundary of the pair chart, and we do not use an inverse map from there to the distinguished root.

## The limit

Impose $J=0$ at the moving root of $D$ near $(1,0)$ exactly. The rank 20 test in the preceding calculation, with the simple root lifted, gives this by Hensel. The paired root near $(0,1)$ has the same property by reflection. There are no further common roots by reduction. Both zeros of $J$ are simple by reduction. The forced change of $U$ modulo 25 still applies, so $R$ is squarefree.

Write $D=D_2 D_4$ and $J=D_2 J_{16}$ according to the degrees, with $D_2$ the common factor. In the cubic
$$
              (a^2-1)(W a+B)+K a^2=0
$$
remove $D_2$ to obtain the horizontal curve of bidegree $(16,3)$. There are two vertical components over $D_2=0$. At each such point the horizontal curve has three separate unramified sheets
$$
      a=0,\qquad a=r_+,r_-,\qquad
         (D_4 Y)(a^2-1)+kJ_{16}a=0\quad\text{for }a=r_\pm .
$$
The latter two are distinct by reduction and avoid $0,\infty,\pm1$ in characteristic zero. The zero sheet is simple as a zero of $a$ because $B/D_2$ has a simple zero. The remaining four roots of $D$ have ordinary nodes at $a=0$ as before. Away from $D$ the same discriminant analysis applies: the discriminant of the horizontal cubic is the original one divided by $D_2^4$. At the roots of $X^2-Y^2$ the separating perturbation is unchanged up to a unit, and at the four unshared roots of $D$ the previous local scaling still applies. These give 48 and 8 simple branch points respectively, exhausting the residual degree 56. The four nodes cannot account for intersections between horizontal components of a reducible cubic, by the same bidegree argument. The normalization $\Sigma_0$ therefore has genus 26.

In the original family separate the nodes at $D=a=0$ by blowing up the moving centers and taking the strict transform. This works also when $K=0$ at such a point. The tangent cone there is now $-D(Ya+U^3D)$ with two distinct directions. Thus at each vertical line the intersection at zero is separated, leaving exactly the two attachments $r_+,r_-$. These intersections are ordinary nodes, since the horizontal map to the first line is unramified there. Locally before separation the only factor removed by the blowup is the square of the exceptional coordinate, by the nondegenerate quadratic term. The construction is flat near this fiber, with the two remaining crossings per line smoothed when the corresponding value of $K$ becomes nonzero. Indeed at a crossing the first variation of the defining equation at the moving root is $r_\pm^2$ times that change. The resulting stable source has genus $26+2=28$, with degree $16+2=18$ over $a$. Each vertical component is mapped isomorphically to the parameter line at a constant weighted base point.

## The horizontal motion still descends

Write $g$ for the immersion of the first line in the weighted base and $\pi_0$ for the trigonal map of $\Sigma_0$. The horizontal direct image has generators
$$
           1,\quad (W/D_2)a,\quad B/(Da),
        \qquad \pi_{0*}\mathcal O_{\Sigma_0}
           =\mathcal O\oplus\mathcal O(-16)\oplus\mathcal O(-12).
$$
This follows by the same local basis test. Over a root of $D_2$ the last generator is nonzero on the zero sheet and zero on the two nonzero sheets, which are distinguished by the middle generator. The collision divisor $H$ still avoids $D$. The injectivity test on $N(-12)$ and the bound $h^0(N(-12))\le 2$ also imply $H^0(N(-16))=0$, by multiplication by the five independent quartics.

Allow arbitrary first-order smoothings of the four attachment nodes. The projection to the weighted base factors on the central fiber through the first line, constant on each vertical component. Its normal variation in $N$ is regular even at the nodes. Locally choose coordinates straightening the immersion at the indicated parameter value. The transverse coordinates vanish identically on the central fiber, so their first changes are functions on the nodal curve by flatness. They agree on its two branches. This argument is local on the source and hence also works for an immersed image. Equivalently, for a smoothing $uv=\epsilon h$ the possible pole in the change on the horizontal branch is controlled by the base derivative of the vertical branch, which is zero.

Apply the two-sheet subtraction on $H$ to this horizontal normal section exactly as in the smooth-source proof. The normal variation must descend, and on each vertical line it is constant, with the value at the attachment. Lift it to a change of $g$. After this change the map factors to first order through the deformed first line on the whole source. Locally this amounts to retaining the longitudinal coordinate in the straightened chart. The lifts glue by the uniqueness of the infinitesimal factorization through an immersion with the specified central lift.

At each root of $D$ there is still a simple zero of $a$ on the horizontal curve where the trigonal projection is étale. At the two shared roots use the zero sheet separated from the vertical line. Thus the divisibility by $D^2$ in the residual argument persists. Equation (2) of the multisection note gives the factor $H$ as well. Splitting the deformed $R$ and adjusting its scalar again gives the binary equation, so the rank 37 test excludes a nonzero derivative of $\tau$.

## No extra motion at an attachment

It remains to check the kernel when the descended binary motion is fixed. Take a tangent with zero such motion modulo frames. At one vertical line write $b$ for a local coordinate on the first line centered at its constant value. The first change of $b$ on the vertical component is a rational function $\zeta(a)$ with at most simple poles at $r_+,r_-$ and no other poles. Indeed at a node use a horizontal parameter $u$, a vertical parameter $v$ and $uv=\epsilon h$. Since $b$ on the horizontal branch is $c u+O(u^2)$ for a unit $c$ and vanishes on the vertical branch, the possible principal part is $ch/v$ up to a choice of local trivialization. In particular vanishing of this principal part forces $h=0$.

The four simple marks on the vertical line have
$$
         \zeta(0)=\zeta(\infty)=\zeta(1)=\zeta(-1)=0 .
$$
Use $R=0$ at the first two and $K=0$ at the second two. Both base functions have simple zeros, the descended variation is zero and changing the marked points has no effect on the constant central projection. The four distinct zeros force $\zeta=0$. This kills both smoothing parameters at each line.

With no smoothing, the horizontal map still satisfies the fixed horizontal cubic by the generic factor argument. Its lift to the normalization is fixed up to isomorphism, separating the remaining four nodes as before. The horizontal attachment points cannot move because their projections are fixed and unramified. The degree-one maps on the vertical components with their attachment values fixed have no change modulo source isomorphism. This proves the kernel statement.

The tangent bound is thus two. The actual family obtained by the simultaneous separation has a two-dimensional image through this point, since the nearby smooth members have nonzero trace on the two motions. Hence the reduced germ is smooth of dimension two and is contained in $\tau=0$. The conclusion concerns this particular limit. Other incidence degenerations require their own evaluation and smoothing checks.
