"""Line star on the protected sextic, with two surface derivatives.

Requires C++17 and the dependencies of cyclic_prym_star_ring.py and
cyclic_prym_contact_pair.py. Prepared with OpenAI Codex assistance.
"""
from itertools import combinations
from math import comb

from cyclic_prym_contact_pair import labels
from cyclic_prym_star_ring import Ring, N, b, model


SPATIAL = (0, 1, 3, 5)
TERMS = [tuple(j for j,h in enumerate(e) for _ in range(h)) for e in labels()]
ZERO = [Ring() for _ in range(6)]
ONE = Ring(1)


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def scale(c,u):
    return [c*x for x in u]


def add(u,v):
    return [x+y for x,y in zip(u,v)]


def fifth(u):
    return [x**5 for x in u]


def H(u,v):
    return dot(fifth(u),v)


def restrict(u):
    return [u[i] for i in SPATIAL]


def scalar(x):
    assert x.size() <= 1
    return x.reduce()[0]


def extend(u):
    a = ZERO.copy()
    for i,x in zip(SPATIAL,u):
        a[i] = x
    return a


def vanishes(x):
    return not x.reduce()


def eliminate(matrix, cols, required=True):
    # Simultaneous elimination on every sheet, using only unit pivots.
    g = [row[:] for row in matrix]
    piv = []
    i = 0
    for j in range(cols):
        k = next((l for l in range(i,len(g))
                  if g[l][j].reduce().gcd(Ring.mod.reduce()).degree() == 0), None)
        if k is None:
            continue
        g[k],g[i] = g[i],g[k]
        g[i] = scale(g[i][j].inv(),g[i])
        for h in range(len(g)):
            if h != i:
                g[h] = add(g[h],scale(-g[h][j],g[i]))
        piv.append(j)
        i += 1
        if i == len(g):
            break
    if required:
        assert len(piv) == cols
    return g,piv


def binary(x,y,term):
    # Ascending in u on x*u+y.
    values = [ONE]
    for i in term:
        values = [a*y[i]+b*x[i] for a,b in
                  zip(values+[Ring()], [Ring()]+values)]
    return values


def divided(x,y):
    # E4, E3, E2 and their first derivatives. The entries J_j are
    # coefficients of the gradient of F divided by 5 at positions 1..4.
    assert all(vanishes(H(u,v)) for u in (x,y) for v in (x,y))
    e = {}
    J = {j: [] for j in range(1,5)}
    mixed = [binary(x,y,m) for m in TERMS]
    for j in (2,3,4):
        pure = sum(a**j*c**(6-j) for a,c in zip(x,y))
        e[j] = (pure*(comb(6,j)//5)+3*sum(g[j] for g in mixed)).residue()
    for i in range(6):
        grad = []
        for m in TERMS:
            if i in m:
                k = m.index(i)
                grad.append((m.count(i),binary(x,y,m[:k]+m[k+1:])))
        for j in range(1,5):
            pure = (comb(5,j)//5)*x[i]**j*y[i]**(5-j)
            J[j].append((pure+3*sum(h*g[j] for h,g in grad)).residue())
    assert vanishes(e[2]) and vanishes(e[3])
    e[4].inv()
    return e[4],J


def direction_matrix(x,y,J):
    return [restrict(u) for u in (fifth(x),fifth(y),J[2],J[1])]


def center(a,q,e,J):
    g = direction_matrix(a,q,J)
    for row,k in zip(g,[Ring(),Ring(),e,Ring()]):
        row.append(k)
    h,_ = eliminate(g,4)
    v = extend([row[4].residue() for row in h])
    assert vanishes(H(v,q)) and not vanishes(H(v,a))
    assert not vanishes(H(v,v))
    for row,x in zip((fifth(a),fifth(q),J[2],J[1]), (0,0,e,0)):
        assert vanishes(dot(row,v)-x)

    # Tangents to the incidence of sixfold contact. The mark q is allowed
    # to move on the line. Its T-coordinate is the last variable.
    rows = [(fifth(a),ZERO), (ZERO,fifth(q)), (fifth(q),ZERO), (ZERO,fifth(a)),
            (J[2],J[3]), (J[1],J[2]), (ZERO,fifth(v))]
    mat = [restrict(u)+restrict(w)+[w[2]] for u,w in rows]
    h,_ = eliminate(mat,7)
    ts = []
    for j in (7,8):
        dx = [-row[j] for row in h]+[Ring(int(j == k)) for k in (7,8)]
        da,dq = extend(dx[:4]),extend(dx[4:8])
        dq[2] = dx[8]
        assert all(vanishes(dot(u,da)+dot(w,dq)) for u,w in rows)
        ts.append((da,dq))

    # A perturbation at fixed q splitting off the six contacts at q.
    g = direction_matrix(a,q,J)
    for row,k in zip(g,[0,0,0,1]):
        row.append(Ring(k))
    h,_ = eliminate(g,4)
    w = extend([row[4] for row in h])
    assert not vanishes(H(w,q))
    print("smooth marked surface, contact velocity", [scalar(x) for x in v])
    print("order-six coefficient", scalar(H(v,a)), "transverse", scalar(H(w,q)))
    return ts


def leaves(a,d,p,s,J,ts):
    # Differentiate H(d,p)=0 first, then the four equations determining d.
    g = direction_matrix(d,p,J)
    res = []
    hinv = H(d,a).inv()
    for da,dq in ts:
        dp = add(dq,scale(s,da))
        ds = -H(d,dp)*hinv
        dp = add(dp,scale(ds,a))
        assert vanishes(H(d,dp)) and vanishes(H(p,dp))
        for row,x in zip(g,[Ring(),Ring(),-dot(J[3],dp),-dot(J[2],dp)]):
            row.append(x)
        res.append(dp)
    h,_ = eliminate(g,4)
    out = []
    for j,dp in enumerate(res):
        dd = extend([row[j+4] for row in h])
        assert vanishes(H(p,dd)) and vanishes(H(d,dd))
        for k in (2,3):
            assert vanishes(dot(J[k-1],dd)+dot(J[k],dp))
        out.append((dd,dp))
    return out


def trace(x,y,ts):
    # Convention of cyclic_prym_line_trace.py. Always x_T = y_y = 1,
    # x_y = 0 even when y_T is not zero.
    def minor(u,v,i,j):
        return u[i]*v[j]-u[j]*v[i]

    def determinant(u,v):
        ans = Ring()
        for i,j in combinations(SPATIAL,2):
            k,l = [h for h in SPATIAL if h not in (i,j)]
            sign = (-1)**(SPATIAL.index(i)+SPATIAL.index(j))
            ans += minor(x,y,i,j)*minor(u,v,k,l)*sign
        return ans

    (dx,dy),(ex,ey) = ts
    density = [determinant(dy,ey), determinant(dx,ey)+determinant(dy,ex),
               determinant(dx,ex)]
    return sum(u*v for u,v in zip(binary(x,y,(0,0,0,3,3,3))[2:5], reversed(density)))


def laurent(coords):
    # Literal substitution in 7F, with coefficients in the ring modulo 125.
    ans = {}
    parts = [(7,(i,)*6) for i in range(6)]+[(5,m) for m in TERMS]
    for weight,label in parts:
        values = {0: Ring(weight)}
        for i in label:
            nxt = {}
            for j,x in values.items():
                for k,y in coords[i].items():
                    nxt[j+k] = nxt.get(j+k,Ring())+x*y
            values = {j:x for j,x in nxt.items() if x.size()}
        for j,x in values.items():
            ans[j] = ans.get(j,Ring())+x
    return [ans.get(j,Ring()) for j in range(7)]


def residual(a,q,d,s,lam,ds=None):
    # At infinity use positive polynomial part. At a leaf keep positive
    # powers of w = 5 lambda/(u-s). If s changed by 5 ds, adjust the
    # regular terms at the leaf for those moving poles.
    center,tail = [],[]
    p = add(q,scale(s,a))
    for i,f in enumerate(d):
        g = lam*f
        row = {1:a[i], 0:q[i]}
        for k in range(5):
            row[-1-k] = 5*(g*s**k).trace()
        center.append(row)
        c0,c1 = g.cauchy()
        if ds is not None:
            _,h1 = (g*ds).cauchy()
            c0 += 5*(ds*c1-h1)
        tail.append({1:f, 0:p[i]+5*c0, -1:5*lam*(a[i]+5*c1)})

    def divide(v,j):
        # Divide the raw residual of 7F by 7*5 or 7*25, then work mod 5.
        return 3*v.residue(25 if j in (2,3,4) else 5)

    central = [divide(v,j) for j,v in enumerate(laurent(center))]
    local = [divide(v,j) if j else Ring() for j,v in enumerate(laurent(tail))]
    return central,local


def linearize(a,q,d,p,s,lam,J,Y,rc,rl):
    a5,q5,d5,p5 = map(fifth,(a,q,d,p))
    rows = [restrict(x)+restrict(y)+[rc[j]] for j,x,y in
            [(0,ZERO,q5), (1,q5,ZERO), (5,ZERO,a5), (6,a5,ZERO)]]
    h,g = dot(d5,a),dot(a5,d)
    # Leaf columns in order dd (4), ds, d lambda, da (4), dq (4), constant.
    leaf = []
    for j in range(1,7):
        if j in (2,3,4):
            x,y = Y[j-1],Y[j]
        else:
            x,y = {1:(p5,ZERO), 5:(ZERO,d5), 6:(d5,ZERO)}[j]
        ca = add(scale(s,y),scale(lam,d5) if j == 4 else ZERO)
        leaf.append(restrict(x)+[dot(y,a),h if j == 4 else Ring()]
                    +restrict(ca)+restrict(y)+[rl[j]])
    elim,_ = eliminate(leaf,6)
    for j in (2,3,4):
        row = restrict(J[j-1])+restrict(J[j])+[rc[j]]
        k = 4-j
        shift = g*lam*s**(k-1)*k if k else Ring()
        adj = restrict(scale(lam*s**k,a5))+[shift,g*s**k]
        for c in range(9):
            row[c] -= dot(adj,[r[6+c] for r in elim]).trace()
        rows.append(row)

    reduced,piv = eliminate(rows,8,False)
    assert piv == list(range(6))
    assert [scalar(x) for x in reduced[6]] == [0]*8+[1]
    print("after eliminating", 6*N, "leaf variables, rank 6, augmented rank 7")

    # Solve all but the last row and return to the literal Laurent series.
    dx = [-row[8] for row in reduced[:6]]+[Ring(),Ring(),ONE]
    dl = [-dot(row[6:],dx) for row in elim]
    assert all(vanishes(dot(r,dl+dx)) for r in leaf)
    assert [scalar(dot(r,dx)) for r in rows] == [0]*6+[1]
    da,dq,dd = extend(dx[:4]),extend(dx[4:]),extend(dl[:4])
    anew = add(a,scale(5,da))
    qnew = add(q,scale(5,dq))
    dnew = add(d,scale(5,dd))
    cs,ls = residual(anew,qnew,dnew,s+5*dl[4],lam+5*dl[5],ds=dl[4])
    assert all(vanishes(x) for x in ls)
    assert [scalar(x) for x in cs] == [0,0,0,0,1,0,0]
    print("substitution checked, remaining u^4 coefficient of 7F is 50 modulo 125")


def main():
    a,q,d,s = model(TERMS)
    p = add(q,scale(s,a))
    assert d[2].reduce() == 1 and vanishes(d[4])
    e,J = divided(a,q)
    f,Y = divided(d,p)
    ts = center(a,q,e,J)
    us = leaves(a,d,p,s,Y,ts)
    H(a,d).inv()
    lam = (-f*H(d,a).inv()).residue()
    lam.inv()
    moments = [(lam*H(a,d)*s**k).trace() for k in range(3)]
    assert vanishes(moments[0]+e) and all(vanishes(x) for x in moments[1:])
    print(N, "distinct transverse returns, signed moments", list(map(scalar,moments)))
    c = scalar(trace(a,q,ts))
    l = scalar(trace(d,p,us).trace())
    assert c == 2*b**2+1 and c+l == 0
    print("protected source trace, center", c, "leaves", l)
    rc,rl = residual(a,q,d,s,lam)
    linearize(a,q,d,p,s,lam,J,Y,rc,rl)


if __name__ == "__main__":
    main()
