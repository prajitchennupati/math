import Mathlib

/-!
# A counterexample to Alexandersson–Haglund–Wang, Conjecture 2(ii) (Jack "rook" polynomials)

Source: P. Alexandersson, J. Haglund, G. Wang, *On the Schur expansion of Jack polynomials*,
FPSAC 2018 (arXiv:1805.00511), full version arXiv:1810.12763. With `J̃_μ^{(α)} = α^n J_μ^{(1/α)}`,
Conjecture 2 writes `⟨J̃_μ, s_λ⟩ = Σ_{k=1}^n b_{n-k}(μ,λ) · C(α,k) k!` and asserts (ii):
`Σ_{k=0}^n b_{n-k} z^k` has only real zeros.

## What is formalized here
For `μ = (14,14)`, `λ = (2^14)`, `n = 28`, let `p` be the explicit polynomial below.
* `p_eq_falling_expansion` : `p α = Σ_k B_k · α(α-1)⋯(α-k+1)` for every rational `α`, with explicit
  natural numbers `B_k = b_{28-k}` (`C(α,k) k!` is the falling factorial; these form a basis).
* `rookPoly_not_realRooted` : `B(z) = Σ_k B_k z^k` is not a real constant times a product of real
  linear factors, i.e. it does not have only real zeros.

## What is NOT formalized (explicit hypothesis)
That `p α = ⟨J̃_{(14,14)}^{(α)}, s_{(2^14)}⟩`. Jack polynomials are not in Mathlib. This identity is
computer-verified (exact) in `paper/code/verify.py` by two independent exact
routes plus a third modular check.

## Certificate
If `f = c · ∏ (X - r_i)` with all `r_i` real then `f'(x)^2 - f(x) f''(x) ≥ 0` for all real `x`.
For `B` at `x = -1/5` this quantity is negative.
-/

open Polynomial

namespace AhwJackRook

noncomputable def lag (f : ℝ[X]) (x : ℝ) : ℝ :=
  (f.derivative.eval x) ^ 2 - f.eval x * (f.derivative.derivative.eval x)

lemma lag_X_sub_C_mul (r : ℝ) (p : ℝ[X]) (x : ℝ) :
    lag ((X - C r) * p) x = (p.eval x) ^ 2 + (x - r) ^ 2 * lag p x := by
  simp only [lag, derivative_mul, derivative_add, derivative_sub, derivative_X, derivative_C,
    sub_zero, one_mul, eval_add, eval_mul, eval_sub, eval_X, eval_C]
  ring

lemma lag_C_mul_prod_nonneg (a : ℝ) (s : Multiset ℝ) (x : ℝ) :
    0 ≤ lag (C a * (s.map (fun r => X - C r)).prod) x := by
  induction s using Multiset.induction_on with
  | empty => simp [lag]
  | cons r s ih =>
    rw [Multiset.map_cons, Multiset.prod_cons, mul_left_comm, lag_X_sub_C_mul]
    positivity

/-- `f` has only real zeros: a real constant times a product of real linear factors. -/
def RealRooted (f : ℝ[X]) : Prop :=
  ∃ (a : ℝ) (s : Multiset ℝ), f = C a * (s.map (fun r => X - C r)).prod

lemma RealRooted.lag_nonneg {f : ℝ[X]} (hf : RealRooted f) (x : ℝ) : 0 ≤ lag f x := by
  obtain ⟨a, s, rfl⟩ := hf
  exact lag_C_mul_prod_nonneg a s x

/-- `B k = b_{28-k}((14,14),(2^14))`, the coefficient of `C(α,k) k!`. -/
def B : ℕ → ℕ
  | 7 => 175344113533306798080000
  | 8 => 6382525732612367450112000
  | 9 => 71628744778792493580288000
  | 10 => 369197933851436906151936000
  | 11 => 990965787569450161717248000
  | 12 => 1519304393080076609470464000
  | 13 => 1433351114914489744464691200
  | 14 => 881200159323633761336524800
  | 15 => 368654666122911450291609600
  | 16 => 108422549283963985226956800
  | 17 => 22966839145438291937433600
  | 18 => 3566314501989157154396160
  | 19 => 410881432660539990589440
  | 20 => 35371825154559469255680
  | 21 => 2280173217334262490240
  | 22 => 109709477845871904000
  | 23 => 3901689134514243072
  | 24 => 100668778465102848
  | 25 => 1824285982611456
  | 26 => 21931269255168
  | 27 => 156515573760
  | 28 => 500318208
  | _ => 0


/-- The Jack rook polynomial `Σ_{k=0}^{28} b_{28-k} z^k` for `μ = (14,14)`, `λ = (2^14)`. -/
noncomputable def rookPoly : ℝ[X] :=
  ∑ k ∈ Finset.range 29, C (B k : ℝ) * X ^ k

/-- **Main theorem (Lean-verified part).** The rook polynomial is not real-rooted. -/
theorem rookPoly_not_realRooted : ¬ RealRooted rookPoly := by
  intro h
  have h1 := h.lag_nonneg (-1/5)
  have h2 : lag rookPoly (-1/5) < 0 := by
    simp only [lag, rookPoly, Finset.sum_range_succ, Finset.sum_range_zero, B]
    simp only [derivative_add, derivative_mul, derivative_C, derivative_X_pow, zero_mul, zero_add,
      eval_add, eval_mul, eval_C, eval_pow, eval_X, eval_natCast, derivative_zero, eval_zero,
      derivative_natCast, map_natCast, Nat.cast_ofNat, Nat.cast_zero, map_zero, zero_mul]
    norm_num
  linarith

/-- `p(α) = ⟨J̃_{(14,14)}^{(α)}, s_{(2^14)}⟩` as computed exactly by `verify.py`. -/
def p (x : ℚ) : ℚ :=
  500318208*x^28 - 32604708864*x^27 + 1004433690624*x^26 - 19453247084544*x^25 + 265726861790208*x^24 - 2722248803129856*x^23 + 21710786440941312*x^22 - 138099462832915584*x^21 + 711961690759807488*x^20 - 3005993942886270336*x^19 + 10456794688249658112*x^18 - 30036588262435233024*x^17 + 71122061317742942208*x^16 - 137863833824899343616*x^15 + 215458930272714116352*x^14 - 263515625913079123584*x^13 + 236153169439491752448*x^12 - 119343617504925830016*x^11 - 55638766495279089408*x^10 + 201963447467084599296*x^9 - 183981894248531957760*x^8 + 55988031381293426688*x^7 - 151000998717730516992*x^6 + 375545242796007997440*x^5 - 220854811552918732800*x^4 - 79590220998672384000*x^3 + 77551576087265280000*x^2

/-- The expansion of `p` in the falling-factorial basis has exactly the coefficients `B k`. -/
theorem p_eq_falling_expansion (x : ℚ) :
    p x = ∑ k ∈ Finset.range 29, (B k : ℚ) * ∏ i ∈ Finset.range k, (x - i) := by
  simp only [p, Finset.sum_range_succ, Finset.sum_range_zero, Finset.prod_range_succ,
    Finset.prod_range_zero, B]
  push_cast
  ring

end AhwJackRook
