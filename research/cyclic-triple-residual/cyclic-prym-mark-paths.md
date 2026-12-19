# A path test for paired elliptic marks on an incidence graph

**Theorem for review on the fixed fourfold.** Allow any finite diagram of distinct weighted lines and incident points. Keep the whole sum over independent rotations at the lines and at the points. On this sum the Hermitian matrix (2) is positive semidefinite in every dimension. In particular one can cut to dimension four by arbitrary elliptic sums of the marks and still get no negative eigenvalue in the summed partial transpose. The uncut case in dimension four has the explicit kernel described below.

This addresses a possible extension of the [successive moves](cyclic-prym-elliptic-steps.md). The common-point test and its phase cancellation are from `kejace` in [Discussion 155](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20497988). See also the [simultaneous frames](cyclic-prym-simultaneous.md) and the [degree criterion](cyclic-prym-degree.md). For many marks at many points the phase test alone leaves combinations with loops or with counts differing by three. A dimension bound forces a single path for the part connecting the two lines. This lets one rewrite the entire pairing using just one line at a time.

We require generically locally finite evaluation at every chosen incidence and include full orbits as specified below. The argument leaves open a selected component of a cut, a relation breaking the phase symmetry, and the use of a zero-norm class which is nonzero in cohomology. No protected certificate is claimed. Argument and [finite examples](cyclic_prym_mark_paths.py) prepared with OpenAI Codex assistance.

## The data

Work over $\mathbb C$ on a smooth projective model $Y$ of dimension $n\ge4$, possibly a disjoint union. The two kinds of vertices of a finite simple bipartite graph are line labels $i$ and point labels $p$. Use maps to the [frame product and the fourfold](cyclic-prym-frame-product.md)
$$
      r_i:Y\dashrightarrow B,\qquad x_p:Y\dashrightarrow X,\qquad
      q_{ip}:Y\dashrightarrow E,\qquad x_p=e(r_i,q_{ip})
$$
for each edge $ip$. Require at the general point of every component that the framed cubics be smooth, their images distinct for different line labels, and the evaluation of marked frames quasi-finite locally at the given marks. The latter holds for example on the étale branches of the [successive construction](cyclic-prym-elliptic-steps.md#five-branches). In particular the data on an incident line at a specified point require at most algebraic extensions once that point is known. Extra parameters on $Y$ are allowed.

Use $\Omega_i=c\,r_i^*\Omega$ and $\eta_{ip}=q_{ip}^*\eta$, with the constants of [the compact identity](cyclic-prym-elliptic-steps.md#geometry-of-the-steps). Resolve maps. In compact cohomology
$$
        \Omega_i\wedge\bar\eta_{ip}=x_p^*\gamma
                    =\Omega_j\wedge\bar\eta_{jp}.                    \tag{1}
$$
Include independent order-three operations of both kinds.

* At a line $i$ change the frame and all its marks compatibly, fixing the points. Its $\Omega_i$ and every incident $\eta_{ip}$ acquire the same phase $\omega$, a primitive cube root. For the form this follows from the [simultaneous frame identity](cyclic-prym-simultaneous.md#simultaneous-coordinates).
* At a point $p$ rotate $T$ by $\omega$ and rotate its incident marks on $E$ accordingly. The $\eta_{ip}$ there acquire phase $\omega$ and the frames are unchanged.

Other forms are fixed. It suffices that the pairings below are invariant under these operations. For example one can explicitly sum over the transforms of the data with equal weights, using disjoint copies, or work on a model where all the operations act birationally. No assumption about a monodromy group of an arbitrary diagram is made.

## The matrix

Write $k=n-3$. For a $k$-element subset $A$ of edges use the wedge $\eta_A$ in a fixed order. Form the classes
$$
        v_{i,A}=\Omega_i\wedge\bar\eta_A\in H^{3,k}(Y),\qquad
        H(v,w)=(-1)^k\mathrm i^{\,n^2}\int_Y v\wedge\bar w .
$$
Then
$$
 \boxed{\displaystyle
   H(v_{i,A},v_{j,B})=
       \mathrm i^{\,n^2}\int_Y
          (\Omega_i\wedge\eta_B)\wedge\overline{(\Omega_j\wedge\eta_A)}
       \quad\text{is positive semidefinite as a matrix in }(i,A),(j,B).} \tag{2}
$$
The sign in the integral identity is from reversing blocks of lengths $k,3,k$. Thus the matrix interchanges the two sets of marks in the Gram matrix of the holomorphic forms. For a single line label the assertion follows from the squared norm of a holomorphic $n$-form, conjugating the coefficients of the linear combination of $\eta_A$.

### Why the two labels must be connected

Suppose $i\ne j$ and the entry in (2) is nonzero. In the symmetric difference $A\triangle B$ color an edge $+$ for $A$ and $-$ for $B$. At each vertex write $d$ for the sum of the signs. By phase invariance
$$
   d(p)\equiv0,\qquad d(l)\equiv{\bf1}_{l=i}-{\bf1}_{l=j}
                                             \pmod 3 .               \tag{3}
$$
Here $p$ is any point label and $l$ any line label. In each connected component of this difference the sum over its line vertices equals the sum over its point vertices. Thus $i,j$ occur and belong to the same component $C$. Every point vertex of $C$ has degree at least two. So does every line vertex other than $i,j$.

### Why this component is a path

Let $s,t$ count the lines and points of $C$, and $a,b$ count its positive and negative edges. Since (2) is nonzero, the two holomorphic factors are simultaneously nonzero at a general point of some component of $Y$. In particular the dimension of the data on $C$ alone is at least
$$
                           3+\max(a,b).
$$
Indeed $\Omega_i$ and the $b$ mark differentials of negative edges in $C$ have nonzero wedge. The other factor uses $j$ and the $a$ positive edges. These lower bounds concern the dimension of the image in the data space, even when the original parameter space has extra variables.

There are two upper bounds.

1. The data have dimension at most $3+t$. Start with a line. Each new incident point takes at most one parameter and each new line through a known point costs none by local quasi-finiteness. Use connectedness.
2. They also have dimension at most $3+s-1$. Connect the lines by a spanning tree, using adjacency at a common point. Starting with one line, each further line costs at most one parameter by choosing such a point on a known line and then a line through it. Once the lines are known every point is determined up to finitely many choices. It lies on at least two distinct irreducible curves, which have finite intersection.

Now
$$
                  2t\le a+b\le 2\min(t,s-1).
$$
Consequently $a=b=t$, every point has degree two with opposite signs, and $t\le s-1$. Connectedness gives $2t\ge s+t-1$, so $t=s-1$ and $C$ is a tree. Its only possible leaves are $i,j$. Hence it is a path with the two indicated ends. The first edge at $i$ is positive by (3) and the signs alternate.

### Moving the label

At the first point $p$ of the path, replace $\Omega_i\wedge\bar\eta_{ip}$ in $v_{i,A}$ by the right side of (1) for the next line. This changes the order of the wedge at most by a sign. Continue along the path. At each step the incoming positive edge belongs to the current wedge and the negative one is available for insertion. The result is
$$
                  v_{i,A}=\pm v_{j,(A\setminus C)\cup(B\cap C)}
$$
in compact cohomology, using $C$ also for its edges. There is no need to identify the sets of marks on other components.

Group the rows into blocks connected by nonzero entries of (2). In each block start from one row and keep its line label. Convert adjacent rows to that label by the preceding argument, leaving already converted rows unchanged. Continue along a spanning tree of the block. The converted rows are signed classes of the same kind and every pairing with them is unchanged, so the argument applies at every step. The entire block thus has the single-label positivity proved above. This proves (2), including any zero rows.

## Consequences for construction

In dimension four the two distinct labels in any nonzero cross term are incident to the same point $p$ and their single marks are the respective marks at $p$. Their classes are already equal by (1). For a fixed line, two different single marks are orthogonal by the phase test. Thus the kernel on formal combinations is generated by

* differences in (1), which are already zero in cohomology, and
* the rows for which $(r_i,q_{jp})$ is nondominant on every component.

Indeed a diagonal entry is the squared norm of $\Omega_i\wedge\eta_{jp}$, positive exactly under dominance on some component. A row of the second kind can give a certificate if its cohomology class is nonzero. The evaluation $e(r_i,q_{jp})$ then has image of dimension at most three, and one applies (1) for that evaluation and the [single-support criterion](cyclic-prym-single.md). In particular if $r_i$ is dominant one needs a mark algebraic over the frame field on the relevant component. The [three-move correction](cyclic-prym-elliptic-steps.md#the-three-dimensional-term) is of this nature after adjoining a free fourth parameter and expanding the increment as a difference of marks.

For general $n$, take $n-4$ elliptic sums of the marks and let $\alpha$ be the product of their pulled-back invariant one-forms. Normalize the area on $E$ to have integral one. On the sum over the full general fiber of the resulting map to $E^{n-4}$ the four-dimensional pairing of $\Omega_i\wedge\bar\eta_e$ is, up to a positive constant, (2) applied to
$$
                    \Omega_i\wedge\overline{\eta_e\wedge\alpha}.
$$
Indeed the product of the point classes pulls back to a positive constant times $\mathrm i^{(n-4)^2}\alpha\wedge\bar\alpha$, and the phase factor in (2) agrees since $n^2-(n-4)^2$ is a multiple of four. Take a smooth general fiber after resolution, allowing disconnected fibers. For a nondominant map the general fiber is empty. By multilinearity the new rows lie in the span in (2). Thus even a cut involving many marks can retain positivity in the sum. This calculation uses the whole fiber class. It gives no positivity assertion for an independently selected component.

The criterion only controls this Hermitian form. A zero block after cancellations can still require a separate cohomology test. When looking for a negative entry on a linear combination, the path proof suggests retaining a relation between the phases **before** the trace, for example by selecting a component on which different marks transform together.

## Finite examples

The [script](cyclic_prym_mark_paths.py) uses just Python 3.10 or later.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_mark_paths.py
~~~

It enumerates connected signed components with the two end labels fixed. Columns are $s,t$, the number passing (3), and the number also passing the dimension bound $\max(a,b)\le\min(t,s-1)$. The script compares the entire surviving sets with directly generated paths.

~~~text
2 1 1 1
2 2 1 0
3 2 6 2
3 3 54 0
3 4 450 0
4 2 12 0
4 3 534 12
4 4 16000 0
~~~

These small counts illustrate the combinatorial step. The general proof uses the geometry in the two dimension bounds and the compact identity separately.
