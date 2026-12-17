"""Unframed incidence with a plane and the characteristic-five chart.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""
import sympy as sp


def zero(f):
    assert sp.cancel(f) == 0


def linear_test():
    x, y, t, u, v = sp.symbols("x y t u v")
    w = x**2*y
    zero((x**3).diff(x)/w-3/y)
    assert sp.rem(w**6-x**12*(1+x**3)**3, y**2-1-x**3, y) == 0
    plane = sp.Matrix([1, u, v])
    multiply = sp.Matrix([[-t, 0, 0], [1, -t, 0], [0, 1, -t], [0, 0, 1]])
    h = multiply*plane
    s = sp.Matrix([1, t, t**2, t**3])
    assert (multiply.T*s).applyfunc(sp.expand).is_zero_matrix
    # The four signed maximal minors are the four powers.
    for j in range(4):
        zero((-1)**j*multiply.extract([i for i in range(4) if i != j], range(3)).det()-s[j])
    # Four polynomial trace coefficients of degrees <= 3.
    slots = sp.symbols("c0:16")
    q = sp.Matrix([sum(slots[i*4+j]*t**j for j in range(4)) for i in range(4)])
    poly = sp.Poly(h.dot(q), t, u, v)
    matrix = sp.Matrix(poly.coeffs()).jacobian(slots)
    assert matrix.rank() == 15
    assert matrix.nullspace()[0] == sp.eye(4).reshape(16, 1)
    print("elliptic sixth power, multiplication minors, trace kernel dimension one")


def covariants():
    h, g, delta, z = sp.symbols("H G Delta Z")
    t = 108*h**3/(delta*z**2)
    k = -27*g**2/(delta*z**2)
    relation = g**2+4*h**3+delta*z**2/27
    zero(k-1-t+27*relation/(delta*z**2))
    J = h**2*g/(delta*z**2)
    zero(delta*t**4*k**3-108**4*(-27)**3*J**6/z**2)
    print("direction substitution reduces the sixth power to a cubic test")


def surface():
    A, B, r, p, q, z = sp.symbols("A B r p q z")
    delta = 3*(4*p**3+27*q**2)
    t = -12*p**3/delta
    J = p**2*q/delta
    zero(1+t-81*q**2/delta)
    zero(delta*t**4*(1+t)**3-12**4*81**3*J**6)
    change = {p: 3*r**2*A*B, q: r**3*(B**3-A**3)}

    def check(f):
        a, b = sp.cancel(f).as_numer_denom()
        rel = 9*(A**3+B**3)-1
        assert sp.rem(a, rel, A) == 0 and sp.rem(b, rel, A) != 0

    check(delta.subs(change)-r**6)
    check(t.subs(change)+324*A**3*B**3)
    dt = -324*(3*A**2*B**3-3*A**5)
    check(dt*r*B**2+108*J.subs(change))
    # The other branch of q over z=t gives the same scalar.
    q2 = -4*p**3*(1+z)/(27*z)
    zero(t.subs(q**2, q2)-z)
    zero(t.subs(q, -q)-t)
    assert 2*4 % 5 == 3 and (12**4*81**3*108) % 5
    print("normalized surface equation, differential and unframed trace 3 at five")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    linear_test()
    covariants()
    surface()
