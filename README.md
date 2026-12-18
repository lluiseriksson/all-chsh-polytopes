# A Four-Stage Max-Flow Min-Cut and Polymatroid-Intersection Resolution of Pironio's Conjecture on All CHSH Polytopes

**Author:** Lluis Eriksson

This repository contains the manuscript, exact rational verification, 50-digit real-valued numerical verification, adversarial unit tests, and Pure-Init Lean 4.36.0 formalization accompanying the paper *"A Four-Stage Max-Flow Min-Cut and Polymatroid-Intersection Resolution of Pironio's Conjecture on All CHSH Polytopes"*.

## Main Results

1. **Theorem 1 (Unconditional resolution of Pironio 2014 Conjecture 2):** For all integers $v_2, w_1, w_2 \ge 2$, a real no-signalling behavior $P \in \mathcal{NS}[(2,v_2),(w_1,w_2)]$ is local if and only if two explicit polymatroid base polytopes $\mathcal{B}(f_1),\mathcal{B}(f_2) \subset \mathbb{R}_{\ge 0}^{v_2}$ intersect, equivalently if and only if the four-stage directed network $\mathcal{N}(P)$ supports a saturating $s$-$t$ flow of value $P_A(1|1)$, equivalently if and only if $P$ satisfies all $(2^{v_2}-2)(2^{w_1}-2)(2^{w_2}-2)$ lifted Clauser-Horne (CHSH) inequalities.
2. **Theorem 2 (Dimension, complete irredundancy, and exact facet count):** $\dim \mathcal{L}[(2,v_2),(w_1,w_2)] = (v_2+1)(w_1+w_2-1)-1$, every lifted CHSH inequality and every positivity inequality defines a distinct irredundant facet (proved by explicit rational witnesses), and $F_{\mathrm{tot}}(v_2,w_1,w_2) = (v_2+2)(w_1+w_2) + (2^{v_2}-2)(2^{w_1}-2)(2^{w_2}-2)$. Together with Theorem 1 and Observation 3 of Pironio (2014), this recovers the complete classification of all CHSH polytopes.
3. **Theorem 3 (1D Helly proof of Pironio Theorem 1, flow-deficit identity, universal $-1/2$ bound, and strongly polynomial oracle):** One-line Helly proof and exact non-trivial facet count $2\sum_{1 \le y_1 < y_2 \le n} (2^{w_{y_1}}-2)(2^{w_{y_2}}-2)$ for $\mathcal{L}[(2,2),(w_1,\dots,w_n)]$, exact quantitative identity $\max_{(S,T_1,T_2)}(-I(S,T_1,T_2;P))_+ = P_A(1|1)-F_{\max}(\mathcal{N}(P)) \le 1/2$ with coarse-grained PR-box rigidity, and a strongly polynomial exact-arithmetic membership, decomposition, and separation oracle in $O(|V||E|^2)$ arithmetic operations.
4. **Theorem 4 (Minimal three-polymatroid Helly barrier for $n \ge 3$ and $v_2 \ge 3$):** Explicit all-$n$ ($n \ge 3$) diagonal family $P_n^* \in \mathcal{NS}[(2,n),(2,\dots,2)]$ whose pairwise base-polytope intersections are all nonempty (all CHSH inequalities hold), yet every triple intersection is empty and Pironio's Theorem 4 facet evaluates to $-(n-2)/n < 0$.

## Verification Layers

| Layer | File | Exact Scope |
| :--- | :--- | :--- |
| Exact $\mathbb{Q}$ | `verify/verify_zero_float.py` | AST zero-float gate `(0, 0, 0)`; exact `Fraction` checks of Theorems 1 through 4 (42 behaviors across 7 scenarios, Gaussian elimination ranks across 5 scenarios, explicit witnesses across 4 scenarios, 1D Helly, and $P_n^*$ for $n=3,\dots,8$). |
| 50-digit $\mathbb{R}$ | `verify/hp_check.py` | `mpmath` (`mp.dps = 65`, tolerance $10^{-50}$) real-valued irrational Edmonds-Karp flows and Tsirelson CHSH violation checks on $[(2,3),(3,3)]$ and $[(2,4),(3,4)]$. |
| Unit tests | `tests/test_all.py` | `pytest -W error` (9 tests including 3 adversarial negative controls). |
| Lean 4.36.0 | `lean/AllChshPolytopes.lean` | 2,219-line Pure-Init formalization (`-DwarningAsError=true`, zero Mathlib, zero `sorry`/`admit`/`native_decide`, axioms contained in `{propext, Quot.sound}`, zero `Classical.choice`). |

## Reproduction

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
pytest -W error -v
cd lean && lake build
```

## License

MIT License. See `LICENSE`.
