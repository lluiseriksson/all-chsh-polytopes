import ast
import collections
import itertools
import sys
from fractions import Fraction


def check_self_ast_zero_float(filepath):
    with open(filepath, 'r', encoding='utf-8') as f:
        src = f.read()
    tree = ast.parse(src, filename=filepath)
    float_lits = 0
    float_calls = 0
    banned_imports = 0
    banned = {'numpy', 'scipy', 'math', 'mpmath', 'decimal', 'cmath', 'sympy'}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == 'float':
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split('.')[0] in banned:
                    banned_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split('.')[0] in banned:
                banned_imports += 1
    assert (float_lits, float_calls, banned_imports) == (0, 0, 0), (
        f'AST gate failed: {(float_lits, float_calls, banned_imports)}'
    )
    return (float_lits, float_calls, banned_imports)


def edmonds_karp_exact(num_nodes, cap_matrix, source, sink):
    zero = Fraction(0)
    flow = [[zero for _ in range(num_nodes)] for _ in range(num_nodes)]
    total_flow = zero

    while True:
        parent = [-1] * num_nodes
        parent[source] = source
        q = collections.deque([source])
        while q and parent[sink] == -1:
            u = q.popleft()
            for v in range(num_nodes):
                if parent[v] == -1 and cap_matrix[u][v] - flow[u][v] > zero:
                    parent[v] = u
                    q.append(v)
        if parent[sink] == -1:
            break
        bottleneck = None
        v = sink
        while v != source:
            u = parent[v]
            res = cap_matrix[u][v] - flow[u][v]
            if bottleneck is None or res < bottleneck:
                bottleneck = res
            v = u
        v = sink
        while v != source:
            u = parent[v]
            flow[u][v] += bottleneck
            flow[v][u] -= bottleneck
            v = u
        total_flow += bottleneck

    reachable = [False] * num_nodes
    reachable[source] = True
    q = collections.deque([source])
    while q:
        u = q.popleft()
        for v in range(num_nodes):
            if not reachable[v] and cap_matrix[u][v] - flow[u][v] > zero:
                reachable[v] = True
                q.append(v)

    cut_cap = zero
    for u in range(num_nodes):
        if reachable[u]:
            for v in range(num_nodes):
                if not reachable[v]:
                    cut_cap += cap_matrix[u][v]
    assert total_flow == cut_cap, f'Max-flow {total_flow} != min-cut {cut_cap}'
    return total_flow, flow, reachable


def check_ns(P11, P12, P21, P22, allow_negative=False):
    zero = Fraction(0)
    one = Fraction(1)
    v2 = len(P21)
    w1 = len(P11[0])
    w2 = len(P12[0])
    assert len(P11) == 2 and len(P12) == 2 and len(P22) == v2
    assert all(len(r) == w1 for r in P21) and all(len(r) == w2 for r in P22)
    for M in (P11, P12, P21, P22):
        total = sum(sum(row, zero) for row in M)
        assert total == one, f'Block sum {total} != 1'
        if not allow_negative:
            for row in M:
                for val in row:
                    assert val >= zero, f'Negative entry {val}'
    for a1 in range(2):
        assert sum(P11[a1], zero) == sum(P12[a1], zero), 'Alice x=1 NS violated'
    for a2 in range(v2):
        assert sum(P21[a2], zero) == sum(P22[a2], zero), 'Alice x=2 NS violated'
    for b1 in range(w1):
        s1 = P11[0][b1] + P11[1][b1]
        s2 = sum((P21[a2][b1] for a2 in range(v2)), zero)
        assert s1 == s2, 'Bob y=1 NS violated'
    for b2 in range(w2):
        s1 = P12[0][b2] + P12[1][b2]
        s2 = sum((P22[a2][b2] for a2 in range(v2)), zero)
        assert s1 == s2, 'Bob y=2 NS violated'


def eval_chsh(P11, P12, P21, P22, S, T1, T2):
    zero = Fraction(0)
    v2 = len(P21)
    w1 = len(P11[0])
    w2 = len(P12[0])
    Sbar = [a2 for a2 in range(v2) if a2 not in S]
    T1bar = [b1 for b1 in range(w1) if b1 not in T1]
    T2bar = [b2 for b2 in range(w2) if b2 not in T2]
    pA1 = sum(P11[0], zero)
    t1 = sum((P11[0][b1] for b1 in T1), zero)
    t2 = sum((P21[a2][b1] for a2 in S for b1 in T1bar), zero)
    t3 = sum((P22[a2][b2] for a2 in Sbar for b2 in T2bar), zero)
    t4 = sum((P12[0][b2] for b2 in T2), zero)
    return t1 + t2 + t3 + t4 - pA1


def solve_four_layer_flow(P11, P12, P21, P22):
    zero = Fraction(0)
    v2 = len(P21)
    w1 = len(P11[0])
    w2 = len(P12[0])
    # Nodes: 0=s, 1..w1=B1, w1+1..w1+v2=A2, w1+v2+1..w1+v2+w2=B2, last=t
    s_node = 0
    b1_off = 1
    a2_off = 1 + w1
    b2_off = 1 + w1 + v2
    t_node = 1 + w1 + v2 + w2
    num_nodes = t_node + 1
    cap = [[zero for _ in range(num_nodes)] for _ in range(num_nodes)]
    for b1 in range(w1):
        cap[s_node][b1_off + b1] = P11[0][b1]
    for b1 in range(w1):
        for a2 in range(v2):
            cap[b1_off + b1][a2_off + a2] = P21[a2][b1]
    for a2 in range(v2):
        for b2 in range(w2):
            cap[a2_off + a2][b2_off + b2] = P22[a2][b2]
    for b2 in range(w2):
        cap[b2_off + b2][t_node] = P12[0][b2]

    fmax, flow, reachable = edmonds_karp_exact(num_nodes, cap, s_node, t_node)
    pA1 = sum(P11[0], zero)
    deficit = pA1 - fmax
    if deficit == zero:
        # Extract exact Fine-Pironio coupling and 4-way local joint distribution!
        M1 = [[flow[b1_off + b1][a2_off + a2] for b1 in range(w1)] for a2 in range(v2)]
        M2 = [[flow[a2_off + a2][b2_off + b2] for b2 in range(w2)] for a2 in range(v2)]
        # Verify coupling constraints exactly
        P_joint_y1 = [[M1[a2][b1] for b1 in range(w1)] for a2 in range(v2)]
        P_joint_y1_2 = [[P21[a2][b1] - M1[a2][b1] for b1 in range(w1)] for a2 in range(v2)]
        P_joint_y2 = [[M2[a2][b2] for b2 in range(w2)] for a2 in range(v2)]
        P_joint_y2_2 = [[P22[a2][b2] - M2[a2][b2] for b2 in range(w2)] for a2 in range(v2)]
        for a2 in range(v2):
            for b1 in range(w1):
                assert zero <= P_joint_y1[a2][b1] and zero <= P_joint_y1_2[a2][b1]
            for b2 in range(w2):
                assert zero <= P_joint_y2[a2][b2] and zero <= P_joint_y2_2[a2][b2]
            assert sum(P_joint_y1[a2], zero) == sum(P_joint_y2[a2], zero)
            assert sum(P_joint_y1_2[a2], zero) == sum(P_joint_y2_2[a2], zero)
        # Reconstruct full 4-way LHV joint distribution P(a1, a2, b1, b2)
        q1 = [sum(P_joint_y1[a2], zero) for a2 in range(v2)]
        q2 = [sum(P_joint_y1_2[a2], zero) for a2 in range(v2)]
        joint = {}
        for a2 in range(v2):
            for b1 in range(w1):
                for b2 in range(w2):
                    joint[(0, a2, b1, b2)] = (
                        P_joint_y1[a2][b1] * P_joint_y2[a2][b2] / q1[a2]
                        if q1[a2] > zero else zero
                    )
                    joint[(1, a2, b1, b2)] = (
                        P_joint_y1_2[a2][b1] * P_joint_y2_2[a2][b2] / q2[a2]
                        if q2[a2] > zero else zero
                    )
                    assert joint[(0, a2, b1, b2)] >= zero
                    assert joint[(1, a2, b1, b2)] >= zero
        # Check all 4 observed blocks are reproduced identically!
        for a1 in range(2):
            for b1 in range(w1):
                val = sum((joint[(a1, a2, b1, b2)] for a2 in range(v2) for b2 in range(w2)), zero)
                assert val == P11[a1][b1]
            for b2 in range(w2):
                val = sum((joint[(a1, a2, b1, b2)] for a2 in range(v2) for b1 in range(w1)), zero)
                assert val == P12[a1][b2]
        for a2 in range(v2):
            for b1 in range(w1):
                val = sum((joint[(a1, a2, b1, b2)] for a1 in range(2) for b2 in range(w2)), zero)
                assert val == P21[a2][b1]
            for b2 in range(w2):
                val = sum((joint[(a1, a2, b1, b2)] for a1 in range(2) for b1 in range(w1)), zero)
                assert val == P22[a2][b2]
        return deficit, None
    else:
        T1 = [b1 for b1 in range(w1) if not reachable[b1_off + b1]]
        S = [a2 for a2 in range(v2) if not reachable[a2_off + a2]]
        T2 = [b2 for b2 in range(w2) if reachable[b2_off + b2]]
        val = eval_chsh(P11, P12, P21, P22, S, T1, T2)
        assert val == -deficit, f'CHSH val {val} != -deficit {-deficit}'
        assert 0 < len(S) < v2 and 0 < len(T1) < w1 and 0 < len(T2) < w2
        return deficit, (S, T1, T2)


def build_uniform_pr_box(v2, w1, w2, S, T1, T2):
    zero = Fraction(0)
    Sbar = [a2 for a2 in range(v2) if a2 not in S]
    T1bar = [b1 for b1 in range(w1) if b1 not in T1]
    T2bar = [b2 for b2 in range(w2) if b2 not in T2]
    s, sb = len(S), len(Sbar)
    t1, t1b = len(T1), len(T1bar)
    t2, t2b = len(T2), len(T2bar)
    P11 = [[zero]*w1 for _ in range(2)]
    P12 = [[zero]*w2 for _ in range(2)]
    P21 = [[zero]*w1 for _ in range(v2)]
    P22 = [[zero]*w2 for _ in range(v2)]
    for b1 in T1bar:
        P11[0][b1] = Fraction(1, 2 * t1b)
    for b1 in T1:
        P11[1][b1] = Fraction(1, 2 * t1)
    for b2 in T2bar:
        P12[0][b2] = Fraction(1, 2 * t2b)
    for b2 in T2:
        P12[1][b2] = Fraction(1, 2 * t2)
    for a2 in S:
        for b1 in T1:
            P21[a2][b1] = Fraction(1, 2 * s * t1)
        for b2 in T2bar:
            P22[a2][b2] = Fraction(1, 2 * s * t2b)
    for a2 in Sbar:
        for b1 in T1bar:
            P21[a2][b1] = Fraction(1, 2 * sb * t1b)
        for b2 in T2:
            P22[a2][b2] = Fraction(1, 2 * sb * t2)
    check_ns(P11, P12, P21, P22)
    return P11, P12, P21, P22


def build_block_indep(v2, w1, w2, S, T1, T2):
    Sbar = [a2 for a2 in range(v2) if a2 not in S]
    T1bar = [b1 for b1 in range(w1) if b1 not in T1]
    T2bar = [b2 for b2 in range(w2) if b2 not in T2]
    s, sb = len(S), len(Sbar)
    t1, t1b = len(T1), len(T1bar)
    t2, t2b = len(T2), len(T2bar)
    pa1 = [Fraction(1, 2), Fraction(1, 2)]
    pa2 = [Fraction(1, 2 * s) if a2 in S else Fraction(1, 2 * sb) for a2 in range(v2)]
    pb1 = [Fraction(1, 2 * t1) if b1 in T1 else Fraction(1, 2 * t1b) for b1 in range(w1)]
    pb2 = [Fraction(1, 2 * t2) if b2 in T2 else Fraction(1, 2 * t2b) for b2 in range(w2)]
    P11 = [[pa1[a1] * pb1[b1] for b1 in range(w1)] for a1 in range(2)]
    P12 = [[pa1[a1] * pb2[b2] for b2 in range(w2)] for a1 in range(2)]
    P21 = [[pa2[a2] * pb1[b1] for b1 in range(w1)] for a2 in range(v2)]
    P22 = [[pa2[a2] * pb2[b2] for b2 in range(w2)] for a2 in range(v2)]
    check_ns(P11, P12, P21, P22)
    return P11, P12, P21, P22


def mix_behaviors(lam, A, B):
    one = Fraction(1)
    return tuple(
        [[(one - lam) * A[k][i][j] + lam * B[k][i][j] for j in range(len(A[k][i]))]
         for i in range(len(A[k]))]
        for k in range(4)
    )


def exact_rank_fraction(rows):
    zero = Fraction(0)
    mat = [list(r) for r in rows]
    m = len(mat)
    if m == 0:
        return 0
    n = len(mat[0])
    rank = 0
    for col in range(n):
        pivot = None
        for r in range(rank, m):
            if mat[r][col] != zero:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        pv = mat[rank][col]
        for c in range(col, n):
            mat[rank][c] /= pv
        for r in range(m):
            if r != rank and mat[r][col] != zero:
                f = mat[r][col]
                for c in range(col, n):
                    mat[r][c] -= f * mat[rank][c]
        rank += 1
    return rank


def verify_theorem1_and_3b():
    zero = Fraction(0)
    half = Fraction(1, 2)
    configs = [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3), (4, 3, 2), (4, 3, 3), (5, 4, 3)]
    total_checked = 0
    for (v2, w1, w2) in configs:
        S = [0]
        T1 = [0]
        T2 = [0]
        Q = build_uniform_pr_box(v2, w1, w2, S, T1, T2)
        Ind = build_block_indep(v2, w1, w2, S, T1, T2)
        # Test across local (lam <= 1/2), boundary (lam = 1/2), and nonlocal (lam > 1/2)
        for lam in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 5), Fraction(3, 4), Fraction(1)]:
            M = mix_behaviors(lam, Ind, Q)
            check_ns(*M)
            deficit, cut = solve_four_layer_flow(*M)
            expected_def = max(zero, lam - half)
            assert deficit == expected_def, f'Deficit mismatch at {(v2, w1, w2, lam)}: {deficit} vs {expected_def}'
            assert deficit <= half
            # Also verify exact universal -1/2 identity on Q:
            if lam == Fraction(1):
                assert deficit == half
            total_checked += 1
    print(f'[PASS] Theorem 1 & 3(b): Exact-Q 4-layer max-flow <-> LHV <-> CHSH deficit verified on {total_checked} behaviors across 7 dimensions up to [(2,5),(4,3)]')


def verify_theorem2_irredundancy_and_ranks():
    zero = Fraction(0)
    # Part A: Exact affine rank of L and CHSH facet for small dimensions
    rank_configs = [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3), (4, 3, 2)]
    for (v2, w1, w2) in rank_configs:
        verts = []
        sat = []
        for a1 in range(2):
            for a2 in range(v2):
                for b1 in range(w1):
                    for b2 in range(w2):
                        vec = [zero] * (2 * w1 + 2 * w2 + v2 * w1 + v2 * w2)
                        vec[a1 * w1 + b1] = Fraction(1)
                        vec[2 * w1 + a1 * w2 + b2] = Fraction(1)
                        vec[2 * w1 + 2 * w2 + a2 * w1 + b1] = Fraction(1)
                        vec[2 * w1 + 2 * w2 + v2 * w1 + a2 * w2 + b2] = Fraction(1)
                        verts.append(vec)
                        val = (1 if (a1 == 0 and b1 == 0) else 0) \
                            + (1 if (a2 == 0 and b1 != 0) else 0) \
                            + (1 if (a2 != 0 and b2 != 0) else 0) \
                            + (1 if (a1 == 0 and b2 == 0) else 0) \
                            - (1 if a1 == 0 else 0)
                        assert val >= 0
                        if val == 0:
                            sat.append(vec)
        v0 = verts[0]
        dim_L = exact_rank_fraction([[x - y for x, y in zip(v, v0)] for v in verts[1:]])
        s0 = sat[0]
        dim_F = exact_rank_fraction([[x - y for x, y in zip(v, s0)] for v in sat[1:]])
        expected_dim = (v2 + 1) * (w1 + w2 - 1) - 1
        assert dim_L == expected_dim and dim_F == expected_dim - 1
    print('[PASS] Theorem 2(a): Exact-Q Gaussian elimination confirms dim(L) = (v2+1)(w1+w2-1)-1 and dim(F) = dim(L)-1 across 5 scenarios')

    # Part B: Explicit rational CHSH irredundancy witness M_{1/2 + 1/(8N)}
    # Verify on EVERY proper nonempty triple (S', T1', T2') for (2,2,2), (3,2,2), (3,3,2), (3,3,3)
    for (v2, w1, w2) in [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3)]:
        N = max(v2, w1, w2)
        lam = Fraction(1, 2) + Fraction(1, 8 * N)
        # Test a non-trivial asymmetric target (S, T1, T2)
        S0 = [0] if v2 == 2 else [0, 1]
        T10 = [0]
        T20 = [0] if w2 == 2 else [0, 1]
        Q = build_uniform_pr_box(v2, w1, w2, S0, T10, T20)
        Ind = build_block_indep(v2, w1, w2, S0, T10, T20)
        M = mix_behaviors(lam, Ind, Q)
        check_ns(*M)
        # All probabilities strictly positive
        for blk in M:
            for row in blk:
                for val in row:
                    assert val > zero
        # Check EVERY proper nonempty (S', T1', T2')
        count_facets = 0
        min_other_chsh = None
        for sm in range(1, (1 << v2) - 1):
            Sp = [i for i in range(v2) if (sm >> i) & 1]
            for t1m in range(1, (1 << w1) - 1):
                T1p = [i for i in range(w1) if (t1m >> i) & 1]
                for t2m in range(1, (1 << w2) - 1):
                    T2p = [i for i in range(w2) if (t2m >> i) & 1]
                    count_facets += 1
                    val = eval_chsh(*M, Sp, T1p, T2p)
                    if Sp == S0 and T1p == T10 and T2p == T20:
                        assert val == -Fraction(1, 8 * N)
                    else:
                        assert val > Fraction(1, 16 * N), f'Witness gap too small: {val}'
                        if min_other_chsh is None or val < min_other_chsh:
                            min_other_chsh = val
        expected_cnt = ((1 << v2) - 2) * ((1 << w1) - 2) * ((1 << w2) - 2)
        assert count_facets == expected_cnt
    print('[PASS] Theorem 2(b): Explicit rational witness M_{1/2+1/(8N)} violates ONLY target CHSH facet (-1/(8N)) and strictly exceeds 1/(16N) on all other CHSH facets')

    # Part C: Explicit rational positivity-facet irredundancy witness P^pos
    for (v2, w1, w2) in [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3)]:
        for x0 in range(2):
            vx0 = 2 if x0 == 0 else v2
            for y0 in range(2):
                wy0 = w1 if y0 == 0 else w2
                # Exclude (a0=0, b0=0) in block (x0, y0)
                P11 = [[zero]*w1 for _ in range(2)]
                P12 = [[zero]*w2 for _ in range(2)]
                P21 = [[zero]*w1 for _ in range(v2)]
                P22 = [[zero]*w2 for _ in range(v2)]
                M_cnt = 0
                for a1 in range(2):
                    for a2 in range(v2):
                        for b1 in range(w1):
                            for b2 in range(w2):
                                ax = a1 if x0 == 0 else a2
                                by = b1 if y0 == 0 else b2
                                if ax == 0 and by == 0:
                                    continue
                                M_cnt += 1
                                P11[a1][b1] += Fraction(1)
                                P12[a1][b2] += Fraction(1)
                                P21[a2][b1] += Fraction(1)
                                P22[a2][b2] += Fraction(1)
                invM = Fraction(1, M_cnt)
                P11 = [[v * invM for v in row] for row in P11]
                P12 = [[v * invM for v in row] for row in P12]
                P21 = [[v * invM for v in row] for row in P21]
                P22 = [[v * invM for v in row] for row in P22]
                # Apply 2x2 NS-preserving perturbation of eps = 1/(2*M_cnt)
                eps = Fraction(1, 2 * M_cnt)
                blks = [P11, P12, P21, P22]
                B = blks[x0 * 2 + y0]
                B[0][0] -= eps
                B[1][1] -= eps
                B[0][1] += eps
                B[1][0] += eps
                check_ns(P11, P12, P21, P22, allow_negative=True)
                for idx, blk in enumerate(blks):
                    for i in range(len(blk)):
                        for j in range(len(blk[i])):
                            if idx == x0 * 2 + y0 and i == 0 and j == 0:
                                assert blk[i][j] == -eps
                            else:
                                assert blk[i][j] >= eps
                # Check all CHSH >= 3/M_cnt > 0
                for sm in range(1, (1 << v2) - 1):
                    Sp = [i for i in range(v2) if (sm >> i) & 1]
                    for t1m in range(1, (1 << w1) - 1):
                        T1p = [i for i in range(w1) if (t1m >> i) & 1]
                        for t2m in range(1, (1 << w2) - 1):
                            T2p = [i for i in range(w2) if (t2m >> i) & 1]
                            assert eval_chsh(P11, P12, P21, P22, Sp, T1p, T2p) >= Fraction(3, M_cnt)
    print('[PASS] Theorem 2(c): Explicit rational positivity-facet witness P^pos violates ONLY target entry (-1/(2M)) and keeps all other entries >= 1/(2M) and all CHSH >= 3/M')


def verify_theorem3a_helly_interval():
    # Unified 1D Helly interval characterization of Pironio Theorem 1 for [(2,2), (w_1,...,w_n)]
    zero = Fraction(0)
    for ws in [(2, 2, 2), (3, 2, 2), (3, 3, 2)]:
        n = len(ws)
        # Construct an embedded PR-box on Bob's measurements (0, 1) and independent uniform on others
        for lam in [Fraction(0), Fraction(1, 2), Fraction(3, 4)]:
            # Build P_y1 (2 x w_y) and P_y2 (2 x w_y) for each y = 0..n-1
            P1_list = []
            P2_list = []
            for y in range(n):
                wy = ws[y]
                if y == 0:
                    Q1 = [[Fraction(1, 2) if b == 1 else zero for b in range(wy)],
                          [Fraction(1, 2) if b == 0 else zero for b in range(wy)]]
                    Q2 = [[Fraction(1, 2) if b == 0 else zero for b in range(wy)],
                          [Fraction(1, 2) if b == 1 else zero for b in range(wy)]]
                    if wy > 2:
                        # uniform on b >= 1 as Tbar
                        tbar = wy - 1
                        Q1 = [[Fraction(1, 2 * tbar) if b >= 1 else zero for b in range(wy)],
                              [Fraction(1, 2) if b == 0 else zero for b in range(wy)]]
                        Q2 = [[Fraction(1, 2) if b == 0 else zero for b in range(wy)],
                              [Fraction(1, 2 * tbar) if b >= 1 else zero for b in range(wy)]]
                elif y == 1:
                    tbar = wy - 1
                    Q1 = [[Fraction(1, 2 * tbar) if b >= 1 else zero for b in range(wy)],
                          [Fraction(1, 2) if b == 0 else zero for b in range(wy)]]
                    Q2 = [[Fraction(1, 2 * tbar) if b >= 1 else zero for b in range(wy)],
                          [Fraction(1, 2) if b == 0 else zero for b in range(wy)]]
                else:
                    Q1 = [[Fraction(1, 2 * wy) for _ in range(wy)] for _ in range(2)]
                    Q2 = [[Fraction(1, 2 * wy) for _ in range(wy)] for _ in range(2)]
                # Mix with uniform-block indep
                tbar = wy - 1
                pb = [Fraction(1, 2) if b == 0 else Fraction(1, 2 * tbar) for b in range(wy)] if y < 2 else [Fraction(1, wy)] * wy
                U = [[Fraction(1, 2) * pb[b] for b in range(wy)] for _ in range(2)]
                P1_list.append([[(Fraction(1) - lam) * U[a][b] + lam * Q1[a][b] for b in range(wy)] for a in range(2)])
                P2_list.append([[(Fraction(1) - lam) * U[a][b] + lam * Q2[a][b] for b in range(wy)] for a in range(2)])

            pA1 = sum(P1_list[0][0], zero)
            # Compute exact 1D interval [L_y, U_y] for q(0) = P(a1=0, a2=0)
            Ls = []
            Us = []
            for y in range(n):
                wy = ws[y]
                # f_y({0}) = sum_b min(P(0,b|1,y), P(0,b|2,y))
                # f_y({1}) = sum_b min(P(0,b|1,y), P(1,b|2,y))
                # Base polytope on {0,1}: q(0) <= f_y({0}), q(1) = pA1 - q(0) <= f_y({1}) <=> q(0) >= pA1 - f_y({1})
                fy0 = sum((min(P1_list[y][0][b], P2_list[y][0][b]) for b in range(wy)), zero)
                fy1 = sum((min(P1_list[y][0][b], P2_list[y][1][b]) for b in range(wy)), zero)
                Ls.append(pA1 - fy1)
                Us.append(fy0)
            maxL = max(Ls)
            minU = min(Us)
            gap = max(zero, maxL - minU)
            expected_gap = max(zero, lam - Fraction(1, 2))
            assert gap == expected_gap, f'1D Helly gap mismatch: {gap} vs {expected_gap}'
            # Check max pairwise CHSH violation equals gap
            worst_chsh = zero
            for y1 in range(n):
                for y2 in range(y1 + 1, n):
                    d, _ = solve_four_layer_flow(P1_list[y1], P1_list[y2], P2_list[y1], P2_list[y2])
                    if d > worst_chsh:
                        worst_chsh = d
            assert worst_chsh == gap
    print('[PASS] Theorem 3(a): Unified 1D Helly interval proof of Pironio Theorem 1 verified exactly over Q')


def verify_theorem4_three_polymatroid_barrier():
    zero = Fraction(0)
    one = Fraction(1)
    for n in [3, 4, 5, 6, 7, 8]:
        inv_n = Fraction(1, n)
        # Construct P*_n in NS[(2, n), (2, ..., 2)]
        P1 = [
            [[inv_n, inv_n], [zero, one - Fraction(2, n)]]
            for _ in range(n)
        ]
        P2 = [
            [[inv_n if a2 == y else zero, zero if a2 == y else inv_n] for a2 in range(n)]
            for y in range(n)
        ]
        # Verify no-signalling and positivity for every pair
        for y in range(n):
            assert sum(P1[y][0], zero) == Fraction(2, n)
            assert sum(P1[y][1], zero) == one - Fraction(2, n)
            for a2 in range(n):
                assert P2[y][a2][0] + P2[y][a2][1] == inv_n
            assert P1[y][0][0] + P1[y][1][0] == sum((P2[y][a2][0] for a2 in range(n)), zero) == inv_n
            assert P1[y][0][1] + P1[y][1][1] == sum((P2[y][a2][1] for a2 in range(n)), zero) == one - inv_n
        # Verify ALL pairwise 4-layer max-flows saturate (deficit == 0, so ALL CHSH inequalities hold!)
        for y1 in range(n):
            for y2 in range(y1 + 1, n):
                deficit, _ = solve_four_layer_flow(P1[y1], P1[y2], P2[y1], P2[y2])
                assert deficit == zero, f'Pairwise CHSH violated for n={n}, ({y1},{y2})!'
        # Verify exact Pironio Theorem 4 facet value = -(n-2)/n
        pA1 = Fraction(2, n)
        pB1_sum = sum((inv_n for _ in range(n - 1)), zero)
        p11_sum = sum((P1[k][0][0] for k in range(n)), zero)
        pk1_2k_sum = sum((P2[k][k][0] for k in range(n - 1)), zero)
        pk1_2n_sum = sum((P2[n - 1][k][0] for k in range(n - 1)), zero)
        pir_val = pA1 + pB1_sum - p11_sum - pk1_2k_sum + pk1_2n_sum
        assert pir_val == -Fraction(n - 2, n), f'Pironio facet mismatch for n={n}: {pir_val}'
    print('[PASS] Theorem 4: Explicit all-n 3-polymatroid Helly barrier P*_n verified exactly over Q for n=3..8 (all pairwise CHSH >= 0, Pironio facet = -(n-2)/n)')


def main():
    ast_tuple = check_self_ast_zero_float(__file__)
    print(f'[PASS] AST Zero-Float Gate: {ast_tuple}')
    verify_theorem1_and_3b()
    verify_theorem2_irredundancy_and_ranks()
    verify_theorem3a_helly_interval()
    verify_theorem4_three_polymatroid_barrier()
    print('ZERO_FLOAT_ALL_PASS')


if __name__ == '__main__':
    main()
