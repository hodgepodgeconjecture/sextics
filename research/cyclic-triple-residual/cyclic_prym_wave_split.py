"""The two shared values for the second wave pencil. Prepared with OpenAI Codex assistance."""
import sympy as s

from cyclic_prym_wave_coefficients import R, v, a, b, c, trivial, extra


def translation():
    c0, n, u, z, wl, wm = s.symbols("c0 N u z Wl Wm")
    wp, dl, dm, dn = s.symbols("Wp dl dm dn")
    out = wp*(dl+2*c0*dm+3*c0**2*dn)+(wl-c0*wp)*(dm+3*c0*dn)
    out += (wm-2*c0*wl+c0**2*wp)*dn
    assert (out-wp*(dl+c0*dm+c0**2*dn)-wl*(dm+c0*dn)-wm*dn).expand() == 0
    dN, du, dz = s.eye(3).columnspace()
    dM = -2*n*du-2*u*dN
    f = -z**2*dN-2*z*n*dz
    parts = [(wl*(dM+(u+i*z)*dN)+wm*dN).cross(du+i*dz) for i in (1, -1)]
    rhs = -f.cross(wl*(du/z-u*dz/z**2)+wm*dz/z**2)
    assert all(s.cancel(t) == 0 for t in (parts[0]-parts[1])/2-rhs)


def square():
    x, h, y, A, k, n, Z = s.symbols("x h y A k n Z")
    t = 1/h
    P = y*y+A+k*x
    j = k+2*A*x/(1-A)
    C = k*x+2*A*x/(1-A)
    W = 1+(P+(k-2)*x*t)*R
    q = (W+2*x*t*R)**2-4*(t**6+n*R**3)-A*W**2-(k*t*R-A*W)**2/y**2
    S = -4*(Z**3+A*x*x*Z/(1-A)+n)
    M = h**3*Z+h*P+C
    Y = S+Z*((1-A)*M**2-(A*M-j)**2/y**2)
    assert s.cancel(Y-h**6*Z**3*q.subs(R, t*t/Z)) == 0
    d = A*A-(1-A)*y*y
    f = (1-A)*j*j/d
    H = A*j/d-C
    assert s.cancel(Y-S-Z*(f-d*(h**3*Z+h*P-H)**2/y**2)) == 0
    assert s.cancel(f.diff(y)*d/y/j-2*(1-A)**2*j/d) == 0

    # Both elliptic variables move independently.
    point = {x: 2, A: -3, n: 65, k: s.Rational(5, 7)}
    g = Y.subs(point)
    p = s.discriminant(g, Z)
    ranks = []
    for sign in (1, -1):
        r = ((j/(A+2*sign*y)-h*P-C)/h**3).subs(point)
        l = g.diff(Z).subs(Z, r)
        o = S.subs(point).subs(Z, r)
        i = l*l-3*g.diff(Z, 2).subs(Z, r)*o/2
        jac = s.Matrix([i**3/(p*o**2), r]).jacobian([h, y])
        y0 = jac.subs({h: 5, y: 3}).det()
        ranks.append(int(y0.p)*pow(int(y0.q), -1, 1009) % 1009)
    assert ranks == [342, 978]
    print("Two moving maps, minors", ranks)


def projection():
    p1 = (R+3)*R*v**2
    combination = 6*trivial[0]+3*trivial[3]+trivial[5]+2*b*trivial[6]+6*a*extra[0]
    assert (4*(b*b-c)*p1+combination).expand() == 0
    print("Reduction to the first extra elliptic class OK")


if __name__ == "__main__":
    translation()
    square()
    projection()
