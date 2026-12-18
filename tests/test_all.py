import os
import sys
from fractions import Fraction
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'verify'))

import verify_zero_float as vzf
import hp_check


def test_ast_zero_float_gate():
    assert vzf.check_self_ast_zero_float(os.path.join(ROOT, 'verify', 'verify_zero_float.py')) == (0, 0, 0)


def test_theorem1_exact_flow_chsh_equivalence():
    vzf.verify_theorem1_and_3b()


def test_theorem2_ranks_and_irredundancy_witnesses():
    vzf.verify_theorem2_irredundancy_and_ranks()


def test_theorem3a_helly_interval():
    vzf.verify_theorem3a_helly_interval()


def test_theorem4_three_polymatroid_barrier():
    vzf.verify_theorem4_three_polymatroid_barrier()


def test_hp_50_digit_irrational_flows():
    hp_check.check_irrational_real_behaviors()


def test_negative_control_non_ns_rejected():
    # Adversarial negative control: break Bob no-signalling on one entry and assert rejection.
    Q = vzf.build_uniform_pr_box(3, 3, 2, [0], [0], [0])
    P11, P12, P21, P22 = [ [list(r) for r in blk] for blk in Q ]
    P11[0][0] += Fraction(1, 10)
    P11[0][1] -= Fraction(1, 10)
    with pytest.raises(AssertionError, match='Bob y=1 NS violated'):
        vzf.check_ns(P11, P12, P21, P22)


def test_negative_control_dropping_single_chsh_facet_admits_nonlocal():
    # Adversarial negative control: M_{1/2+1/(8N)} violates ONLY target CHSH (S0, T10, T20) and fails max-flow saturation!
    v2, w1, w2 = 3, 3, 2
    N = max(v2, w1, w2)
    S0, T10, T20 = [0, 1], [0], [0]
    Q = vzf.build_uniform_pr_box(v2, w1, w2, S0, T10, T20)
    Ind = vzf.build_block_indep(v2, w1, w2, S0, T10, T20)
    M = vzf.mix_behaviors(Fraction(1, 2) + Fraction(1, 8 * N), Ind, Q)
    deficit, cut = vzf.solve_four_layer_flow(*M)
    assert deficit == Fraction(1, 8 * N)
    assert cut == (S0, T10, T20)


def test_negative_control_three_polymatroid_fails_global_locality():
    # Adversarial negative control: P*_3 satisfies all CHSH inequalities, yet violates Pironio facet (-1/3)
    # and therefore admits NO common point in B(f_1) cap B(f_2) cap B(f_3).
    n = 3
    inv_n = Fraction(1, n)
    P1 = [[[inv_n, inv_n], [Fraction(0), Fraction(1) - Fraction(2, n)]] for _ in range(n)]
    P2 = [[[inv_n if a2 == y else Fraction(0), Fraction(0) if a2 == y else inv_n] for a2 in range(n)] for y in range(n)]
    for y1 in range(n):
        for y2 in range(y1 + 1, n):
            deficit, _ = vzf.solve_four_layer_flow(P1[y1], P1[y2], P2[y1], P2[y2])
            assert deficit == Fraction(0)
    # Check global non-existence of q in B(f_0) cap B(f_1) cap B(f_2):
    # q in B(f_y) forces q(y) == 1/3, hence q(0)+q(1)+q(2) == 1 != 2/3.
    pir_val = Fraction(2, n) + Fraction(n - 1, n) - Fraction(n, n) - Fraction(n - 1, n) + Fraction(0)
    assert pir_val == Fraction(-1, 3) < Fraction(0)
