"""Exact algebra for the marked tangency pencil. Prepared with OpenAI Codex assistance."""
from pathlib import Path
import sympy as sp
import yaml


def check(expr):
    assert sp.expand(expr) == 0, expr


def main():
    u,v,T,x,y,w,a,z,t,xi = sp.symbols("u v T x y w a z t xi")
    k = sp.Rational(5,7)
    coords = (u,v,x,y,w)
    L = u**3+u*y*w+v*x*y
    M = sum(j**6 for j in coords)+k*(u**3*v*x*y+u**2*x*y*w**2+u*v*y**3*w)
    FX = T**6+k*T**3*L+M
    data = Path("data/cyclic-triple-residual/instance.rec")
    obj = yaml.safe_load(data.read_text())
    names = dict(zip(("X0","X1","X2","Y0","Y1","Y2"), (u,v,T,x,y,w)))
    check(FX-sp.sympify(obj["F"], locals=names))
    print("fixed polynomial OK")
    for j in coords:
        assert sp.Poly(7*(M.diff(j)-j**5),*coords,modulus=5).is_zero
    assert [L.diff(i) for i in coords] == [3*u**2+y*w,x*y,v*y,u*w+v*x,u*y]
    assert sp.hessian(L.subs(y,1),(u,v,x,w)).det() == 1
    H = sp.hessian(L.subs(u,1),(v,x,y,w)).subs({v:0,x:0,y:0,w:0})
    assert H.rank() == 2 and H[2,3] == 1
    print("gradient and Hessian checks mod 5 OK")

    # With v=xi*x and a=x^4/xi use xi^6=1. For w!=0 use u=w^5/a.
    assert sp.cancel((v**5-a*x).subs({v:xi*x,a:x**4/xi})*xi-x**5*(xi**6-1)) == 0
    assert sp.cancel((x**5-a*v).subs({v:xi*x,a:x**4/xi})) == 0
    R = w**24-3*w**9*a**4-a**6
    assert sp.cancel((u**5-a*(3*u**2+w)).subs(u,w**5/a)*a**5/w-R) == 0
    check(R.subs({w:0,a:1})+1)
    print("finite reduced critical locus identities OK")

    # The two singular-line charts, with the w-axis chart checked separately.
    check(L.subs(x,1).subs(v,z-u*w)-u**3-y*z)
    check(L.subs(v,1).subs(x,z-u*w)-u**3-y*z)
    check(L.subs(w,1).subs(u,z-v*x)-z*(y+z**2-3*v*x*z+3*v**2*x**2)+v**3*x**3)
    P = sp.Poly(w**6+1,w,modulus=5)
    assert P.gcd(P.diff()).degree() == 0
    check(FX.subs(T**6,t**2).subs(T**3,t).subs(t,a*L)-M-(a**2+a*k)*L**2)
    print("base singularities and level equation OK")


if __name__ == "__main__":
    main()
