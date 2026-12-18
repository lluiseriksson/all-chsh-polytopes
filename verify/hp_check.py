import collections
from mpmath import mp

mp.dps = 65
TOL = mp.mpf('1e-50')


def edmonds_karp_mp(num_nodes, cap, source, sink):
    zero = mp.mpf('0')
    eps = mp.mpf('1e-58')
    flow = [[zero for _ in range(num_nodes)] for _ in range(num_nodes)]
    total = zero
    steps = 0
    while True:
        parent = [-1] * num_nodes
        parent[source] = source
        q = collections.deque([source])
        while q and parent[sink] == -1:
            u = q.popleft()
            for v in range(num_nodes):
                if parent[v] == -1 and cap[u][v] - flow[u][v] > eps:
                    parent[v] = u
                    q.append(v)
        if parent[sink] == -1:
            break
        bottleneck = None
        v = sink
        while v != source:
            u = parent[v]
            res = cap[u][v] - flow[u][v]
            if bottleneck is None or res < bottleneck:
                bottleneck = res
            v = u
        v = sink
        while v != source:
            u = parent[v]
            flow[u][v] += bottleneck
            flow[v][u] -= bottleneck
            v = u
        total += bottleneck
        steps += 1
        assert steps < 5000, 'Edmonds-Karp did not terminate'

    reachable = [False] * num_nodes
    reachable[source] = True
    q = collections.deque([source])
    while q:
        u = q.popleft()
        for v in range(num_nodes):
            if not reachable[v] and cap[u][v] - flow[u][v] > eps:
                reachable[v] = True
                q.append(v)
    cut_cap = zero
    for u in range(num_nodes):
        if reachable[u]:
            for v in range(num_nodes):
                if not reachable[v]:
                    cut_cap += cap[u][v]
    assert abs(total - cut_cap) < TOL, f'mp max-flow {total} != min-cut {cut_cap}'
    return total, flow, reachable


def check_irrational_real_behaviors():
    # Construct irrational-weight mixtures of uniform PR-boxes and irrational-marginal product distributions
    # in [(2, 3), (3, 3)] and [(2, 4), (3, 4)] to verify real-valued Edmonds-Karp and exact flow-deficit identity to 50 digits.
    zero = mp.mpf('0')
    one = mp.mpf('1')
    half = mp.mpf('0.5')
    irrationals = [
        (mp.sqrt(2) - one),           # ~0.41421356... (local)
        one / mp.sqrt(2),             # ~0.70710678... (Tsirelson-scale nonlocal!)
        mp.pi / mp.mpf('4'),          # ~0.78539816... (nonlocal)
        (mp.sqrt(5) - one) / mp.mpf('2'),  # golden ratio conjugate ~0.61803398... (nonlocal)
    ]
    for (v2, w1, w2) in [(3, 3, 3), (4, 3, 4)]:
        S = [0, 1]
        T1 = [0]
        T2 = [0, 1]
        Sbar = [a for a in range(v2) if a not in S]
        T1bar = [b for b in range(w1) if b not in T1]
        T2bar = [b for b in range(w2) if b not in T2]
        # Build irrational normalized weights inside each block
        ws_S = [mp.e ** (a + 1) for a in S]
        ws_S = [x / sum(ws_S) for x in ws_S]
        ws_Sb = [mp.pi ** (i + 1) for i in range(len(Sbar))]
        ws_Sb = [x / sum(ws_Sb) for x in ws_Sb]
        wt_T1 = [one]
        wt_T1b = [mp.sqrt(i + 2) for i in range(len(T1bar))]
        wt_T1b = [x / sum(wt_T1b) for x in wt_T1b]
        wt_T2 = [mp.log(i + 3) for i in range(len(T2))]
        wt_T2 = [x / sum(wt_T2) for x in wt_T2]
        wt_T2b = [mp.sqrt(i + 5) for i in range(len(T2bar))]
        wt_T2b = [x / sum(wt_T2b) for x in wt_T2b]

        pa2 = [zero] * v2
        for idx, a in enumerate(S):
            pa2[a] = half * ws_S[idx]
        for idx, a in enumerate(Sbar):
            pa2[a] = half * ws_Sb[idx]
        pb1 = [zero] * w1
        for idx, b in enumerate(T1):
            pb1[b] = half * wt_T1[idx]
        for idx, b in enumerate(T1bar):
            pb1[b] = half * wt_T1b[idx]
        pb2 = [zero] * w2
        for idx, b in enumerate(T2):
            pb2[b] = half * wt_T2[idx]
        for idx, b in enumerate(T2bar):
            pb2[b] = half * wt_T2b[idx]

        # Build irrational PR-box Q and block-independent Ind with matching marginals
        Q11 = [[zero]*w1 for _ in range(2)]
        Q12 = [[zero]*w2 for _ in range(2)]
        Q21 = [[zero]*w1 for _ in range(v2)]
        Q22 = [[zero]*w2 for _ in range(v2)]
        for b in T1bar:
            Q11[0][b] = pb1[b]
        for b in T1:
            Q11[1][b] = pb1[b]
        for b in T2bar:
            Q12[0][b] = pb2[b]
        for b in T2:
            Q12[1][b] = pb2[b]
        for a in S:
            for b in T1:
                Q21[a][b] = mp.mpf('2') * pa2[a] * pb1[b]
            for b in T2bar:
                Q22[a][b] = mp.mpf('2') * pa2[a] * pb2[b]
        for a in Sbar:
            for b in T1bar:
                Q21[a][b] = mp.mpf('2') * pa2[a] * pb1[b]
            for b in T2:
                Q22[a][b] = mp.mpf('2') * pa2[a] * pb2[b]

        I11 = [[half * pb1[b] for b in range(w1)] for _ in range(2)]
        I12 = [[half * pb2[b] for b in range(w2)] for _ in range(2)]
        I21 = [[pa2[a] * pb1[b] for b in range(w1)] for a in range(v2)]
        I22 = [[pa2[a] * pb2[b] for b in range(w2)] for a in range(v2)]

        for lam in irrationals:
            P11 = [[(one - lam)*I11[a][b] + lam*Q11[a][b] for b in range(w1)] for a in range(2)]
            P12 = [[(one - lam)*I12[a][b] + lam*Q12[a][b] for b in range(w2)] for a in range(2)]
            P21 = [[(one - lam)*I21[a][b] + lam*Q21[a][b] for b in range(w1)] for a in range(v2)]
            P22 = [[(one - lam)*I22[a][b] + lam*Q22[a][b] for b in range(w2)] for a in range(v2)]

            s_node = 0
            b1_off = 1
            a2_off = 1 + w1
            b2_off = 1 + w1 + v2
            t_node = 1 + w1 + v2 + w2
            N = t_node + 1
            cap = [[zero]*N for _ in range(N)]
            for b1 in range(w1):
                cap[s_node][b1_off + b1] = P11[0][b1]
                for a2 in range(v2):
                    cap[b1_off + b1][a2_off + a2] = P21[a2][b1]
            for a2 in range(v2):
                for b2 in range(w2):
                    cap[a2_off + a2][b2_off + b2] = P22[a2][b2]
            for b2 in range(w2):
                cap[b2_off + b2][t_node] = P12[0][b2]

            fmax, _, _ = edmonds_karp_mp(N, cap, s_node, t_node)
            deficit = sum(P11[0]) - fmax
            expected = max(zero, lam - half)
            assert abs(deficit - expected) < TOL, f'50-digit mismatch: {deficit} vs {expected}'

    # Also verify exact Tsirelson CHSH violation in CH form: (sqrt(2) - 1)/2
    tsir_ch = (mp.sqrt(2) - one) / mp.mpf('2')
    assert abs(tsir_ch - mp.mpf('0.207106781186547524400844362104849039284835937688474')) < TOL
    print('[PASS] 50-digit mpmath real-valued Edmonds-Karp & Tsirelson/irrational flow-deficit checks passed')
    print('HP_ALL_PASS')


if __name__ == '__main__':
    check_irrational_real_behaviors()
