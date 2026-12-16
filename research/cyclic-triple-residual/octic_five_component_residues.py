"""Geometric residue bounds for the finite invariant octic support q1=0."""
from itertools import combinations_with_replacement, product
from math import prod

import numpy as np
import sympy as sp

from octic_1345_boundary_numerator import ordinary_rows_on_basis, relations
from octic_complex_fibers import change_variables
from octic_dyadic_model import binary_echelon, geometric_cover, integral_basis, lattice_change, linear_kernel, row_basis, substitute
from octic_equations import monomial_fields
from octic_five_component_affine import full_quadrics, verify_unramified
from octic_five_component_endpoints import assert_module_contains, geometric_test, insert, restrict
from octic_five_component_initials import coefficient_planes, weighted_initials
from octic_projection_line import leading_system, multiply_quadrics, normal_degree
from octic_quartic_jets import divided_layers, monomials, quadratic_and_cubic, quartic_jets

N = 35
CENTERS = tuple(range(4))
PAIRS = monomials(N, 2)
SHIFT = (22, 23, 24, 26)  # normal numbering after deleting q1
INFINITY = tuple(4 + i for i in (0, 6, 10, 14, 24, 26, 28, 29))


def unpack(bits, width):
    packed = b''.join(int(r).to_bytes((width+7)//8, 'little') for r in bits)
    rows = np.frombuffer(packed, np.uint8).reshape(-1, (width+7)//8)
    return np.unpackbits(rows, axis=1, bitorder='little')[:, :width]


def pack(matrix):
    return (int.from_bytes(r, 'little') for r in np.packbits(matrix, axis=1, bitorder='little'))


def span(matrix):
    pivots = {}
    for r in pack(matrix):
        insert(pivots, r)
    return unpack(pivots.values(), matrix.shape[1])


def cancel(nuisance, keep):
    """Retain all binary linear combinations with zero nuisance coefficients."""
    pivots, image = {}, {}
    for key, value in zip(pack(nuisance), pack(keep), strict=True):
        while key and (j := key.bit_length()-1) in pivots:
            old, other = pivots[j]
            key ^= old
            value ^= other
        if key:
            pivots[key.bit_length()-1] = key, value
        else:
            insert(image, value)
    return unpack(image.values(), keep.shape[1])


def pullback(rows, terms, basis):
    """Expand only monomials with nonzero image on the leaf."""
    size = basis.shape[1]
    target = monomials(size, len(terms[0]))
    index = {t:i for i,t in enumerate(target)}
    options = [np.flatnonzero(r).tolist() for r in basis]
    keep, images = [], []
    for i,t in enumerate(terms):
        bits = 0
        for m in product(*(options[j] for j in t)):
            bits ^= 1 << index[tuple(sorted(m))]
        if bits:
            keep.append(i)
            images.append(bits)
    value = rows[:, keep].astype(np.uint8) @ unpack(images, len(target))
    return span(value % 2), target


def quartic_blocks(sources, e):
    pure = monomials(4, 4)
    mixed = [t+(i,) for t in monomials(4, 3) for i in range(4,N)]
    square = [t+(i,j) for t in monomials(4, 2) for i,j in combinations_with_replacement(range(4,N),2)]
    jets = quartic_jets(sources, N, CENTERS, e).astype(np.uint8)
    p = len(pure)
    assert not jets[:,p:2*p].any()
    cut = 2*p+len(mixed)
    linear = jets[:,2*p:cut]
    rest = cancel(linear, np.column_stack((jets[:,:p], jets[:,cut:])))
    return (span(linear), mixed), (rest, pure, square)


def check_chart(blocks, basis, chart, layer, small):
    variables = sp.symbols('v:'+str(basis.shape[1]-chart-1))
    parameters = [0]*chart+[1]+list(variables)
    equations = set()
    for rows, terms in blocks:
        images = [prod(parameters[j] for j in t) for t in terms]
        equations.update(sum(images[i] for i in np.flatnonzero(r)) for r in rows)
    # A dummy variable also handles zero-dimensional ambient charts.
    gb = sp.groebner(equations, *variables, sp.Symbol('w'), modulus=2)
    if list(gb) == [1]:
        return
    a,b,c,d,*normals = [sum(parameters[j] for j in np.flatnonzero(r)) for r in basis]
    if layer == 1 and not small:
        for j,center in zip(SHIFT,(a,b,c,d),strict=True):
            normals[j] += center

    def vanish(polynomial):
        value = gb.reduce(sp.sympify(polynomial))[1]
        for _ in range(4):
            if value == 0:
                return
            value = gb.reduce(sp.expand(value**2))[1]
        assert value == 0, (layer, small, basis.shape, chart, polynomial, value)

    # For a small displacement some normal is nonzero; in the outer critical
    # chart this tests the complement of the graph U=Y(l). The inner critical
    # chart permits every normal to vanish.
    factors = set(normals) if layer == 1 or small else {1}
    targets = (c,) if layer == 2 else (b*(a+b), b*c if small else c, d*(a+b), d*a*(a+d), d*c)
    for f in targets:
        for n in factors:
            vanish(f*n)
    if layer == 1 and small:
        open_line = a*c*(a+c)
        for i,n in enumerate(normals):
            if i not in (10,29):
                vanish(open_line*n)
        vanish(open_line*(normals[10]+normals[29]))
    if layer == 1:
        for i,n in enumerate(normals):
            if i != 26:
                vanish(d*n)


def check_layer(quadrics, sources, layer, infinity=None, integral=None):
    linear, (rest,pure,square) = quartic_blocks(sources, 2**(layer-1))
    order = normal_degree(PAIRS,4)
    counts = []
    for small in (True, False):
        if layer == 1:
            scale = 4 if small else 2
            initial = unpack(weighted_initials(coefficient_planes(integral,12), order, scale),len(PAIRS))
        else:
            initial = leading_system(quadrics[:2], order, not small)
        leaves = geometric_cover(initial,N,nonzero=CENTERS)
        counts.append(len(leaves))
        for basis,_ in leaves:
            blocks = [pullback(initial, PAIRS, basis), pullback(*linear, basis)]
            rows, terms = (rest[:,len(pure):],square) if small else (rest,pure+square)
            blocks.append(pullback(rows,terms,basis))
            if layer == 1 and small:
                assert not basis[[i for i in range(4,N) if i not in INFINITY]].any()
                blocks.append(pullback(infinity, monomials(len(INFINITY),4), basis[list(INFINITY)]))
            rank = len(row_basis(basis[:4]))
            assert not basis[:4,rank:].any()
            for chart in range(rank):
                check_chart(blocks,basis,chart,layer,small)
    assert counts == ([34,23] if layer == 1 else [33,35])
    print('Geometric cover verified on layer',layer,'with',counts,'leaves.',flush=True)
    return rest,pure,square


def half_model(digits):
    degrees = normal_degree(PAIRS,4)
    scaled = np.zeros((15,*digits.shape[1:]),np.uint8)
    for k,part in enumerate(digits):
        for weight in range(3):
            exponent = 2*k+weight-1
            cols = degrees == weight
            if exponent < 0:
                assert not part[:,cols].any()
            elif exponent < len(scaled):
                scaled[exponent][:,cols] = part[:,cols]
    change = np.eye(N,dtype=int)
    for i,j in enumerate(SHIFT):
        change[4+j,i] = 1
    shifted = change_variables(scaled.astype(np.int64),change,2)
    forms,_ = divided_layers(shifted,2,9)
    return forms


def numerator_matrix(initial,basis):
    linear = initial[:,:N*129].reshape(-1,N,129).transpose(0,2,1) @ basis % 2
    quad = substitute(initial[:,N*129:],basis,2)
    return linear,quad


def pencil(initial,basis):
    linear,quad = numerator_matrix(initial,basis)
    result = np.zeros((len(initial),3,130),np.uint8)
    result[:,:2,:129] = linear.transpose(0,2,1)
    result[:,:,-1] = quad
    return result


def close_exception(q, quartics, ordinary, orders):
    triples = monomials(N,3)
    index = {t:i for i,t in enumerate(triples)}
    cubics = []
    for i in range(N):
        block = multiply_quadrics(q,i,pairs=PAIRS,index=index)
        cubics.extend(coefficient_planes(block,12))
    graph = {3:-1, **{4+j:j for j in range(31)}}
    quadrics = coefficient_planes(q,12)
    for a,b in ((3,5),(2,3),(3,4)):
        eq = []
        for rows,terms in ((quadrics,PAIRS),(cubics,triples)):
            initial = weighted_initials(rows,a*normal_degree(terms,4),b)
            eq.extend(restrict(initial,terms,graph))
        geometric_test(eq,31,set(range(31))-{22,23,26})

    rest,pure,square = quartics
    quadratic = cancel(rest[:,:len(pure)],rest[:,len(pure):])
    basis = np.eye(N,dtype=int)[:,[3,26,27,30]]
    restricted,terms = pullback(quadratic,square,basis)
    expected = np.array([t in ((0,0,1,1),(0,0,2,2)) for t in terms],int)
    assert np.array_equal(restricted,expected[None,:])

    initials = unpack(weighted_initials(ordinary,3*orders,5),len(orders))
    linear,quad = numerator_matrix(initials,basis)
    coeff = np.zeros((len(initials),10,130),np.uint8)
    coeff[:,:4,:129] = linear.transpose(0,2,1)
    coeff[:,:,-1] = quad
    constant = coeff[~coeff[:,1:].any(axis=(1,2)),0]
    kernel = linear_kernel(constant)
    assert kernel.shape == (130,2)
    reduced = row_basis((coeff @ kernel % 2).reshape(len(coeff),-1))
    assert np.array_equal(reduced,np.eye(20,dtype=int)[[2,6,7]])

    # At Q the only remaining normal is lambda*(e22+e23), lambda nonzero.
    # Change the weights of the 129 numerator columns by 1-h. The scalar
    # column keeps its old weight. Normalize projectively after this change.
    basis = np.zeros((N,2),int)
    basis[3,0] = 1
    basis[[26,27],1] = 1
    for a,b in ((3,5),(2,3),(3,4)):
        weights = a*orders
        weights[:N*129] += b-a
        initials = unpack(weighted_initials(ordinary,weights,b),len(weights))
        assert_module_contains(pencil(initials,basis),1,2)
    print('At Q every lambda times a projective numerator coordinate vanishes, with lambda nonzero.')


def cut_graph_line(matrix,order):
    # Replace standard column 39 by the common pole. Its own coordinate is
    # one, so the change is invertible. Raise every other Koszul weight by 1/2.
    pole = [39,54,67,76,83,90,111,117,120,126]
    changed = matrix.copy()
    linear = changed[:,:N*129].reshape(-1,N,129)
    linear[:,:,39] = linear[:,:,pole].sum(axis=2) % (2**14)
    weights = order.copy()
    weights[:N*129] += np.tile(np.arange(129)!=39,N)
    initial = unpack(weighted_initials(coefficient_planes(changed,14),weights,2),len(order))
    basis = np.zeros((N,2),int)
    basis[[0,26],0] = 1
    basis[[1,27],1] = 1
    linear,quad = numerator_matrix(initial,basis)
    assert len(row_basis(np.column_stack((linear[:,:,1],quad[:,2])))) == 130
    rows = pencil(initial,basis)
    pivots = {}
    for row in pack(rows.reshape(len(rows),-1)):
        for j in range(5):
            insert(pivots,row<<(130*j))
    for i in range(130):
        # On a=1, x^2*(x+1) times each numerator coordinate lies in the module.
        bits = ((1<<(3*130)) ^ (1<<(2*130))) << i
        while bits:
            pivot = bits.bit_length()-1
            assert pivot in pivots
            bits ^= pivots[pivot]
    print('On the graph line, infinity has full rank and every finite slope is zero or one.')


def pole_on_open_line(matrix,order,initial):
    basis = np.zeros((N,2),int)
    basis[[0,14,33],0] = 1
    basis[2,1] = 1
    linear,_ = numerator_matrix(initial,basis)
    poles = linear_kernel(np.vstack((linear[:,:,0],linear[:,:,1])))
    indices = binary_echelon(poles.T)[1]
    assert indices == [4,39,97]
    transform = np.eye(129,dtype=int)
    transform[:,indices] = poles
    assert len(binary_echelon(transform)[1]) == 129
    changed = matrix.copy()
    coefficients = changed[:,:N*129].reshape(-1,N,129)
    coefficients[:,:,:] = (coefficients @ transform) % (2**14)
    weights = order.copy()
    weights[:N*129] += np.tile(~np.isin(np.arange(129),indices),N)
    initial = unpack(weighted_initials(coefficient_planes(changed,14),weights,4),len(order))
    rows = pencil(initial,basis)
    assert not rows[:,:,97].any()
    assert_module_contains(np.delete(rows,97,axis=2),2,8)
    assert np.flatnonzero(transform[:,97]).tolist() == [39,54,67,76,83,90,111,117,120,126]
    print('On a*c*(a+c) nonzero the first normal and the reduced numerator pole are each unique.')


def check_numerator(change,q,quartics):
    fields = monomial_fields(3,(0,0,0),remove_euler=True)[1:]
    matrix = ordinary_rows_on_basis(fields,change)
    order = np.r_[np.repeat(np.arange(N)>=4,129), normal_degree(PAIRS,4)]
    assert matrix.shape == (1234,5145)
    ordinary = coefficient_planes(matrix,14)
    for small in (True,False):
        initial = unpack(weighted_initials(ordinary,order,4 if small else 2),len(order))
        assert len(initial) == 1232
        if small:
            pole_on_open_line(matrix,order,initial)
        else:
            graph = np.zeros((N,4),int)
            for i,j in enumerate(SHIFT):
                graph[[i,4+j],i] = 1
            linear,quad = numerator_matrix(initial,graph)
            contains,_,s = relations(linear,quad,2)
            assert all(contains(s[i,i]) for i in CENTERS)
            contains,k,_ = relations(linear,quad,4)
            assert all(contains(k[3,3,3]+j) for j in range(129))
        for exceptional in (False,True):
            basis = np.zeros((N,2),int)
            basis[3,0] = basis[30,1] = 1
            if exceptional:
                basis[[0,1],0] = 1
                if not small:
                    basis[[26,27],0] = 1
            power = 0 if exceptional and not small else 1
            assert_module_contains(pencil(initial,basis),power,2)
    cut_graph_line(matrix,order)
    close_exception(q,quartics,ordinary,order)


def verify():
    rows,_ = full_quadrics()
    change,order = lattice_change()
    change = change[:,order]
    assert np.flatnonzero(change[1]).tolist() == [5]
    change = np.delete(np.delete(change,5,axis=1),1,axis=0)
    q = integral_basis(substitute(integral_basis(rows,500,40),change,2**40),40,14)
    digits = np.stack([(q>>j)%2 for j in range(14)]).astype(np.uint8)
    first = quadratic_and_cubic(digits,1,8,4,n=N)
    half = half_model(digits)
    second = quadratic_and_cubic(half,2,8,4,n=N)
    jet = quartic_jets(second,N,INFINITY,2,order=0)
    infinity = span(jet[:,jet.shape[1]//2:])
    quartics = check_layer(digits,first,1,infinity,q)
    check_layer(half,second,2)
    check_numerator(change,q,quartics)
    verify_unramified(rows)


if __name__ == '__main__':
    verify()
