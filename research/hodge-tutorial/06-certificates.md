# 6. The certificate equation

We now have targets: odd $A$ with nonzero classes $\operatorname{Res}(\omega_A)$. The
conjecture asks for a divisor $X\cap V(D)$ on which these classes are supported. This
chapter turns "supported on $V(D)$" into a polynomial identity.

## 6.1 The idea in one variable

On the line, $f(z)\,dz$ with a pole at $0$ can be made pole-free at $0$ by subtracting
$d(g)$, where $g$ is a rational function allowed to have poles *elsewhere*. This works
exactly when the obstruction (the residue at 0) vanishes.

In our setting we subtract $d\beta$ from $\omega_A$, where $\beta$ may have poles along an
auxiliary hypersurface $V(D)$ but must remove the pole along $X$. Choosing $D$ is
"deleting $X\cap V(D)$". The obstruction is now the cohomology class of
$\operatorname{Res}(\omega_A)$ on $X\setminus V(D)$.

## 6.2 The equation

Let $v=(v_0,\dots,v_5)$ be a vector of rational functions, all homogeneous of degree
$6q-5$, with a common denominator $D$ not divisible by $F$. Define two operations, both
just partial derivatives:

$$dF(v)=\sum_{i}v_i\,\frac{\partial F}{\partial Z_i},\qquad
\operatorname{div}(v)=\sum_i\frac{\partial v_i}{\partial Z_i}.$$

**Key identity** (Griffiths; book chapter 1). With
$\beta=-\iota_v\Omega/F^q$, the 4-form obtained by "plugging $v$ into $\Omega$",

$$\omega_A-d\beta=\frac{K_A(v)\,\Omega}{F^{q+1}},\qquad
K_A(v)=A-q\,dF(v)+F\operatorname{div}(v).$$

The proof is a short computation with Cartan's formula and Euler's identity. Its only
input is the degree $6q-5$ of the $v_i$.

**Definition.** $v$ is a **certificate** for $(F,q,A)$ if $F^{q+1}$ divides $K_A(v)$.
Here "divides" means divides after clearing the denominator, which is allowed because
$D$ is coprime to $F$.

## 6.3 What a certificate proves

If $F^{q+1}\mid K_A(v)$, the right side of the key identity has no pole along $X$. So on
$\mathbb P^5\setminus V(D)$,

$$\omega_A=d\beta+(\text{a form with no pole along }X).$$

Residues of exact forms are zero in cohomology, and forms without a pole along $X$ have
zero residue. Hence **$\operatorname{Res}(\omega_A)$ vanishes on $X\setminus V(D)$**: the
class is supported on the divisor $X\cap V(D)$.

**The converse is also true** (Diamond 2026; book chapter 1). If the class vanishes on
$X\setminus V(D)$, then a certificate exists with poles only along $V(D)$. The proof uses
two standard tools:

- **Pole reduction on the affine set $\mathbb P^5\setminus V(D)$.** Some power of $D$ lies
  in $J(F)$ by the Nullstellensatz, because $X$ is smooth.
- **Grothendieck's algebraic de Rham theorem.** On the affine variety $X\setminus V(D)$,
  cohomology can be computed with algebraic forms.

Putting it together, using that every divisor of $X$ has the form $X\cap V(D)$:

> **Theorem (Diamond).** For a smooth even sextic $F$, the generalized Hodge conjecture
> for $H^4(X,\mathbb Q)^\tau$ holds $\iff$ every odd $A$ of degree 12 has a certificate
> with $q=2$. Equivalently, every odd $A$ of degree 6 with $q=1$ and every odd $A$ of
> degree 12 with $q=2$.

It suffices to treat a basis: $208+866=1074$ targets. Certificates for a linear
combination can be built from certificates for the summands by taking a common
denominator.

## 6.4 Clearing denominators: the form a computer checks

Write $v=N/D$ with polynomials $N_i$ of degree $\deg D+6q-5$. Multiplying $K_A(v)$ by
$D^2$ gives the polynomial

$$E=A\,D^2-q\,D\sum_iN_i\,\partial_iF+F\Big(D\sum_i\partial_iN_i-\sum_iN_i\,\partial_iD\Big),$$

and the certificate condition becomes a **polynomial identity**

$$E=F^{q+1}\cdot Q\quad\text{for some polynomial }Q,\qquad\text{with }F\nmid D .$$

This is word for word what the project's Lean statement checks
(`formal/lean/HodgeComputer/Verify.lean`). It is checkable by exact division, the
multivariate division algorithm of IVA chapter 2.

**For a fixed $D$ the problem is linear.** The unknowns are the coefficients of $N$ and
$Q$, and the equation is linear in them. Deciding whether a given $D$ works is "just"
linear algebra. It can be large: for $\deg D=10$ and $q=1$, each $N_i$ has
$\binom{16}{5}=4368$ coefficients. Symmetry reduces this a lot.

**Over unknown $D$ the problem is hard.** $D$ multiplies $N$, so the system is bilinear,
and **no bound on $\deg D$ is known**. For one of the project's sextics (`cycle-three`) it
is known that $\deg D\ge7$. The problem is verifiable but not known to be decidable.

## 6.5 Three examples you can check

Run `python3 scripts/check_certificates.py` (about 2 seconds). All use the Fermat sextic.

1. **The trivial target $A=X_0^5Y_0$, $q=1$.** Take $D=1$ and $v=(Y_0/6,0,0,0,0,0)$. Then
   $dF(v)=\tfrac{Y_0}{6}\cdot6X_0^5=A$ and $\operatorname{div}(v)=0$, so $K_A(v)=0$. No
   divisor is needed, because the class is already zero (chapter 5).
2. **A genuine class, $A=X_0^3X_1^3X_2^3Y_0Y_1Y_2$ with $q=2$** (exponents $\le4$, so the
   class is nonzero). Let $D_X=X_0^6+X_1^6+X_2^6$, and let $\epsilon_X$, $\epsilon_Y$ be the
   Euler fields of the two blocks (for example $\epsilon_X=(X_0,X_1,X_2,0,0,0)$). Then
   $$v=\frac{A\,(F\,\epsilon_X-D_X\,\epsilon_Y)}{12\,D_X^{2}}$$
   satisfies $K_A(v)=0$ exactly, a **strict** certificate. So this class is supported on
   the divisor $X\cap\{X_0^6+X_1^6+X_2^6=0\}$, which on $X$ is also
   $\{Y_0^6+Y_1^6+Y_2^6=0\}$.
3. **The same target with denominator $D_X$ instead of $D_X^2$.** The script checks the
   natural candidate and finds a nonzero defect. The book proves, using symmetry, that
   *no* numerator over $D_X$ works. Pole multiplicity matters at $q=2$.

## Exercises

1. Verify example 1 by hand.
2. **Euler freedom.** Let $\epsilon=(Z_0,\dots,Z_5)$. Show that $dF(\epsilon)=6F$ and that
   $\operatorname{div}(\varphi\,\epsilon)=(\deg\varphi+6)\varphi$ for homogeneous
   $\varphi$. Deduce that $v$ and $v+\varphi\,\epsilon$ have the same $K_A$ when
   $\deg\varphi=6q-6$.
3. Expand $E$ to check that $E=D^2K_A(N/D)$, using the quotient rule for
   $\operatorname{div}(N/D)$.
4. Count the unknowns of the linear system for $\deg D=6$, $q=2$, ignoring symmetry.
