"""Check the moving four-line complete intersection over Q(i)[e]/(e^5)."""
import sympy as sp

from small_denominator_bound import polynomial, source


def verify():
    v,m,y,w = sp.symbols('v m y w')
    coefficient = sp.Rational
    # Original variables are (u,v,T,i*m,i*y,i*w).
    # Products vy and w^2 are written as the following truncated series.
    vy = [0, -y*w, -coefficient(5,21)*m**2+coefficient(5,42)*v*m,
          -coefficient(15,28)*m*w,
          -y*w+coefficient(5,21)*y**2-3*m*w+coefficient(125,37044)*(m**2-v*m)
          -coefficient(35155,148176)*v**2]
    w2 = [v**2-y**2, 0, y**2+coefficient(5,21)*m*y, -coefficient(5,21)*y*w,
          coefficient(25,441)*y**2+coefficient(55,42)*m*y-coefficient(25,1764)*m**2]
    u = [0,m,-w,coefficient(5,21)*y,coefficient(25,294)*w]
    T = [-m,0,-coefficient(25,882)*m+coefficient(25,1764)*v,
         -coefficient(25,392)*w-coefficient(5,42)*m,0]
    subs = (u,[v],T,[m],[y],[w])

    def multiply(a,b):
        return [sum(x*b[k-i] for i,x in enumerate(a) if 0<=k-i<len(b)) for k in range(5)]

    def substitute(exponent):
        f = [1]
        for i,k in enumerate(exponent):
            for _ in range(k):
                f = multiply(f,subs[i])
        return f

    values = [0]*5
    for e,c in polynomial.items():
        phase = sum(e[3:])
        assert phase%2 == 0
        factor = coefficient(c,7)*(-1)**(phase//2)
        values = [x+factor*h for x,h in zip(values,substitute(e))]
    generators = [v*y,w*w-w2[0]]
    for k in range(5):
        quotients,remainder = sp.reduced(sp.expand(values[k]),generators,w,v,y,m,domain=sp.QQ)
        assert remainder == 0, (k,remainder)
        for j in range(1,5-k):
            values[k+j] += quotients[0]*vy[j]+quotients[1]*w2[j]
    assert source == (3,0,0,3,0,0)
    raw = substitute(source)
    assert raw[:3]==[0,0,0] and sp.expand(raw[3]-m**6)==0
    assert sp.reduced(raw[3],generators,w,v,y,m,domain=sp.QQ)[1] == m**6
    print('Fixed sextic vanishes through order four. Source coefficient at order three is -i*m^6.')


if __name__ == '__main__':
    verify()
