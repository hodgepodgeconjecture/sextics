# Exclusion of the binary quadratic residue plane at five

Let the denominator be a fully diagonal-invariant octic for the protected cyclic triple residual target. In the 36-coordinate integral model, normalize its first unit coordinate to one. Over the five-adic rationals its projective reduction cannot have the form
$$
  Y_0^6(aY_1^2+bY_0Y_1+cY_0^2),\qquad [a:b:c]\in\mathbb P^2(\mathbb F_5).
$$
Higher digits may use all 36 coordinates, and the numerator may have a pole of arbitrary order after normalization. Combining this with the [two-coordinate census](octic-two-coordinate-residues.md) excludes all 2,556 reductions supported on at most two coordinates. It also excludes the 16 three-coordinate points in this plane. These are local restrictions over $\mathbb Q_5$ and apply in particular to rational denominators.

## Leading numerators and denominator digits

For each of the 31 projective points $p$ the ordinary numerator matrix $M(p)$ gains one rank modulo five when the residual $r(p)$ is adjoined. An integral normalized numerator is therefore impossible. A numerator with a pole would have a nonzero leading vector $u$ after the [universal column reduction](octic-shear-pole-tests.md). Use the two ordinary identities together and project off both the base columns and $r(p)$, allowing also a simple pole. This gives bilinear necessary equations in $u$ and the first correction $w$ to the denominator. Impose these jointly with the denominator quadrics through 125.

Except at $Y_0^8$ the replay enumerates the projective leading vectors directly. At $Y_0^8$ the leading space has dimension nine. Two digit slices suffice: they are the kernels in the digit variables at the fourth and sixth unit vectors of the computed leading basis. The replay proves coverage independently of the denominator quadrics. On each normalized projective chart, it eliminates linear combinations of the bilinear equations that involve any free variable on one side, retaining their linear consequences on the other side. When neither side shrinks, it splits a free numerator coordinate into its five possible values. Of the terminal charts, 39 map into one of the two digit slices and two are inconsistent. This proves that testing the union of those two slices covers every possible solution.

## The next digit

Put $s=p+5w$ and let $Q$ denote the 62 integral denominator quadrics. At every remaining first correction, the next denominator test is exactly the existence of a solution $t$ to
$$
    Q'(s)t=-Q(s)/25\pmod{25}.
$$
Indeed, $Q(s+25t)=Q(s)+25Q'(s)t+625Q(t)$. First solve modulo five and write the result as $v+Kz$, with $K$ a basis of the derivative kernel in the normalized chart. For an integer lift $L$ of a basis of the left kernel modulo five, the remaining test is solvability of
$$
   L\big(Q'(s)K/5\big)z = L\big((-Q(s)/25-Q'(s)v)/5\big)\pmod 5.
$$
The verifier groups equal left-hand matrices across different first corrections. All matrix products return integers. For accelerated products it checks that the sum of absolute terms in each entry is bounded by less than $2^{53}$ before using binary64.

| Residue $[a:b:c]$ | First corrections after the joint test through 125 | First corrections admitting a denominator through 625 |
| --- | ---: | ---: |
| $[1:1:0], [1:2:0]$ | 1,125 each | 0 |
| $[1:3:0]$ | 1,625 | 0 |
| $[1:4:0]$ | 625 | 0 |
| $[1:0:0]$ | 32,625 | 0 |
| $[0:1:0]$ | 476,525 | 125 |
| $[0:0:1]$ | 3,225 | 0 |
| Other 24 points | 0 | 0 |

For each of the 125 corrections over $[0:1:0]$, reconstruct the full affine space of possible residues of $t$ with the scalar denominator solver. Apply the [fraction-field column test](octic-rational-shear-exclusion.md) with the undivided residual. After dividing column dependencies, the augmented matrix would need rank at most 378 for an ordinary numerator to exist. The projected dependence equations fail throughout each of the 125 affine spaces. Thus every lift of every point of the displayed plane fails at least one necessary equation.

Run from the repository root with assertions enabled.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_binary_residue_plane.py
```
