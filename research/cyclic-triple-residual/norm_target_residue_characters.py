"""Identify the 23-dimensional displayed target-character residue test.

Two of the old pg=2 forms, three K3 forms, and all eighteen new
coordinate-line forms have the target character. Local full rank is
proved; complete global residue exactness is not.
"""
import argparse
import hashlib
import json
from pathlib import Path

from norm_coordinate_target_residues import candidates

ROOT = Path(__file__).resolve().parent


def main():
    dependencies = {}
    def read(name):
        path = ROOT/name
        dependencies[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        return json.loads(path.read_text())
    boundary = read('norm-coordinate-line-boundary.json')
    residues = read('norm-coordinate-target-residues.json')
    poles = read('norm-coordinate-target-poles.json')
    k3 = read('norm-k3-residue-block.json')
    target_hash = boundary['protected_target_sha256']
    assert all(item['protected_target_sha256'] == target_hash for item in (residues, poles, k3))
    group = boundary['characters']['G18_projective_diagonal_weights']
    frames = []
    for g in group:
        X, x, w, y, a, b = g
        # Frame Y0=T,Y2=S. Six free line coefficients and three norm
        # coefficients; seven u^3-C coefficients. All arithmetic is mod 6.
        ambient = sum(2*gi-y for gi in (X, x, a))+sum(2*w-j*y for j in range(3))
        equations = sum(6*w-j*y for j in range(7))
        exchange = (-y)+(w-y)-(3*w-3*y)
        canonical = (ambient-equations+exchange) % 6
        assert canonical == (4*w) % 6
        assert (3*X+3*y+sum(g)) % 6 == (X+w) % 6
        # On the exceptional cubic, W has weight w and V weight 2w;
        # every cubic term has weight 3w. V*omega_actual is invariant.
        assert (3*X-3*w) % 6 == 0
        assert (2*w+w-3*w) % 6 == 0
        frames.append({'g': g, 'local_canonical_character': canonical,
                       'target_character': (X+w) % 6})

    def global_weights(g):
        X, x, w, y, a, b = g
        return {'a': X+y, 'e': X+b, 'b': x+b, 'f': a+y, 'p0': y+b,
                'HXy': 2*w+X+y, 'UXX': 2*w+2*X, 'UXb': 2*w+X+b,
                'U0': 2*w+2*b, 'Uyy': 2*w+2*y, 'Uxy': 2*w+x+y, 'Uxx': 2*w+2*x,
                'Hay': 2*w+a+y, 'c0': a+b, 'd': y+x}

    def signature(factors):
        result = []
        for g in group:
            weights = global_weights(g)
            weight = sum(power*weights[key] for key, power in factors.items())
            # A degree-14 numerator is evaluated in the affine Plucker
            # frame p_(Y0,Y2), whose global weight is y (b=0).
            result.append((weight-14*g[3]+4*g[2]) % 6)
        return result

    target = [(g[0]+g[2]) % 6 for g in group]
    old = []
    for family in (0, 1, 2):
        for i in range(6):
            for j in range(3):
                ip = 6 if family < 2 and (i, j) == (0, 0) else i
                if family < 2:
                    factors = {'Hay' if family == 0 else 'HXy': 1,
                               'c0': 2 if family == 0 else 1, 'd': ip, 'U0': j,
                               'p0': (10 if family == 0 else 11)-ip-2*j}
                else:
                    factors = {'a': 1, 'e': 3, 'b': i, 'Uyy': j, 'p0': 10-i-2*j}
                degree = sum(power*(2 if key in ('Hay', 'HXy', 'U0', 'Uyy') else 1)
                             for key, power in factors.items())
                assert degree == 14 and min(factors.values()) >= 0
                old.append({'family': family, 'i': i, 'j': j, 'effective_i': ip,
                            'factors': factors, 'character': signature(factors),
                            'is_target': signature(factors) == target})
    selected = [row for row in old if row['is_target']]
    assert [(row['family'], row['i'], row['j']) for row in selected] == [
        (0, 0, 2), (1, 5, 2), (2, 0, 0), (2, 2, 0), (2, 4, 0)]
    for row in candidates():
        assert signature(row['factors']) == target
    # The previous 54-dimensional local residue map is an equivariant
    # isomorphism onto the displayed pg=2 and K3 blocks. Hence counting
    # target eigenvectors gives their entire target subspaces, not just
    # a lower bound. The new block has independent exact rank 18.
    assert k3['combined_local_rank'] == 54
    assert residues['target_residue_rank'] == 18
    assert boundary['characters']['target_character_dimension_all_six_components'] == 18
    assert boundary['chart']['54_form_orders_after_exchange_blowup'] == [8, 3, 0]
    pole_rows = {row['chart']: row for row in poles['charts']}
    assert min(pole_rows['old_pg2_exceptional_surface']['coefficient_minima']) >= 0
    assert min(pole_rows['new_K3_parameter_component']['new_forms_after_exchange']) >= 0
    assert k3['old_36_orders_on_K3_after_resolution'] == [18, 8]
    assert min(row['old_pg2_remaining_order'] for row in k3['new_18_orders_on_old_pg2_surfaces']) >= 0
    return {'protected_target_sha256': target_hash, 'dependencies': dependencies,
            'canonical_frame_checks': frames, 'old_54_characters': old,
            'five_old_target_numerators': selected,
            'new_target_numerator_labels': [row['label'] for row in candidates()],
            'displayed_target_dimensions': {'pg2_surfaces': 2, 'K3_surfaces': 3, 'coordinate_line_surfaces': 18},
            'target_test_dimension': 23, 'local_target_residue_rank': 23,
            'off_diagonal_blocks': 'All zero: the previous reports give pg2/K3 separation; old 54 are regular on the coordinate-line surface; new 18 are regular at the generic old pg2 and K3 surfaces.',
            'checks': 'PASS: exact G18 weights of the target, canonical frame, all 54 old numerators and all 18 new numerators; local target block dimensions 2+3+18=23 with full residue rank.',
            'scope': 'This is the target-character test on the displayed exceptional families only. It neither classifies every singular norm line nor establishes global logarithmic extension, residue exactness, a nonzero target Gysin map, or HasCertificate.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path); args = parser.parse_args()
    encoded = json.dumps(main(), indent=2)+'\n'
    if args.output:
        with args.output.open('x') as handle: handle.write(encoded)
    print(encoded, end='')
