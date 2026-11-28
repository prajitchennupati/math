# Rook to the Complex Plane
### A counterexample to the real-rootedness of Jack rook polynomials

Prajit Chennupati (chennupati@gatech.edu)

📄 **Paper:** [`paper/paper.pdf`](paper/paper.pdf)

## The conjecture
Alexandersson, Haglund and Wang ([FPSAC 2018, arXiv:1805.00511](https://arxiv.org/abs/1805.00511);
[J. Comb. 2021, arXiv:1810.12763](https://arxiv.org/abs/1810.12763)), **Conjecture 2**: for
`J̃_μ^{(α)} = α^n J_μ^{(1/α)}` (integral-form Jack polynomial) and all partitions `μ, λ ⊢ n`, writing

```
⟨J̃_μ^{(α)}, s_λ⟩ = Σ_k b_{n−k}(μ,λ) · C(α,k) · k!,
```

(i) every `b_{n−k}(μ,λ)` is a nonnegative integer, and (ii) the polynomial `Σ_k b_{n−k}(μ,λ) z^k` has only real
zeros. On the [symmetric functions catalog](https://www.symmetricfunctions.com/jack.htm) the reversed polynomial
is the *Jack rook polynomial*. Reversing a polynomial does not change whether its zeros are real.

The companion Conjecture 1 (the *hit* polynomial) is disproved in
[`../jack-hit-polynomial-counterexample`](../jack-hit-polynomial-counterexample). Its part (ii) implies part (ii)
of Conjecture 2, so that counterexample does not settle this one. Conjecture 2 holds for every pair with `n ≤ 21`.

## The result
For `μ = (14,14)`, `λ = (2¹⁴)` (n = 28), the rook polynomial is `B(z) = z⁷ h(z)` with `deg h = 21`, and
**only 19 of the 21 zeros of `h` are real**. The other two are `−0.19092881284… ± 0.04224897479… i`.
A one-line certificate:

```
B′(−1/5)² < B(−1/5)·B″(−1/5),
```

which is impossible for a polynomial with only real zeros. **So part (ii) of Conjecture 2 is false.**
Together with the hit-polynomial counterexample, both real-rootedness assertions of Alexandersson–Haglund–Wang
fail.

Scope: part (i) holds for this pair (all `b_k` are nonnegative integers). Both positivity assertions, 1(i) and
2(i), remain open. An exhaustive exact search finds no failure of Conjecture 2 for `n ≤ 21`, so the smallest
counterexample has `22 ≤ n ≤ 28`. Its exact size is not determined.

## Verification
| What | How | Where |
|---|---|---|
| `p(α) = ⟨J̃_(14,14), s_(2¹⁴)⟩` exactly (Route A) | ω-duality, a closed formula for two-column Jack–Schur coefficients (proved in the paper), and characters over all 3718 partitions of 28 | [`paper/code/verify_kk_dual.py`](paper/code/verify_kk_dual.py) |
| Same values at α = 1..29 (Route B, shares no code with A) | Stanley's recursion on the dominance interval, dual Jacobi–Trudi, CRT with a proven bound | [`paper/code/famjack.py`](paper/code/famjack.py) |
| Random-point check (Route C) | Laplace–Beltrami kernel in the power-sum basis over GF(2⁶¹−1) | [`paper/code/verify_LB_modp.py`](paper/code/verify_LB_modp.py) |
| Fourth implementation (Route D) | Duality, plethystic expansion of `s_(14,14)[αX]`, and Stanley's recursion on a 15-element chain | [`paper/code/independent/`](paper/code/independent/) |
| `b_k ∈ ℕ`, root count, certificate | Exact Sturm sequence over ℚ, sympy, Arb isolation, exact rational certificate | [`paper/code/verify.py`](paper/code/verify.py) |
| Falling-factorial expansion and non-real-rootedness of `B` | **Lean 4 + Mathlib**, axioms `propext`, `Classical.choice`, `Quot.sound` only; no `sorry` | [`lean-formalization/JackRook.lean`](lean-formalization/JackRook.lean) |

The Lean proof covers everything after the Jack polynomial computation. The identity
`p(α) = ⟨J̃_(14,14), s_(2¹⁴)⟩` is the computer-verified input, since Jack polynomials are not yet in Mathlib.

## Reproduce
```bash
pip install python-flint==0.9.0 sympy==1.14.0 numpy
python paper/code/verify.py              # ~30 s; --noLB skips Route C (then ~2 s)
python paper/code/independent/compare.py # Route D

cd lean-formalization
lake exe cache get && lake build         # Lean 4 (toolchain in lean-toolchain), Mathlib v4.36.0
```

## Layout
```
paper/
  paper.pdf, paper.tex      the note
  code/                     verification scripts (exact arithmetic)
    independent/            fourth, independent implementation
lean-formalization/         standalone Lake project (Mathlib v4.36.0)
```

Not yet refereed — corrections welcome.
