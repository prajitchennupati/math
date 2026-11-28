# Math proofs

Proofs, counterexamples and formalizations by Prajit Chennupati (may include others).
Each result lives in its own folder with the paper, the code needed to reproduce every computation, and a
Lean formalization where available.

| Result | Status | Folder |
|---|---|---|
| **Off the Real Line** — counterexample to the real-rootedness part of Alexandersson–Haglund–Wang's Conjecture 1 on Jack polynomials | Computer-assisted (exact) + partial Lean 4 formalization; not yet refereed | [`jack-hit-polynomial-counterexample/`](jack-hit-polynomial-counterexample/) |
| **Rook to the Complex Plane** — counterexample to the real-rootedness part of Alexandersson–Haglund–Wang's Conjecture 2 on Jack polynomials (Jack rook polynomials) | Computer-assisted (exact) + partial Lean 4 formalization; not yet refereed | [`jack-rook-polynomial-counterexample/`](jack-rook-polynomial-counterexample/) |
| **Dyck Paths in the Nullspace** — proof of the Clifford–Stanley–Alexandersson conjecture: the nullity of `R_n − D_n` (power sums → monomials, minus its diagonal) equals A129528(n) | Proof + exact computer verification; not yet refereed | [`clifford-stanley-nullity-conjecture/`](clifford-stanley-nullity-conjecture/) |

## Implications
Consequences of these results beyond the conjectures themselves. Like the results, they are not yet refereed.

### Dyck Paths in the Nullspace
- **Rank formula.** `rank(R_n − D_n) = p(n) − A129528(n)`, where `p(n)` is the number of partitions of `n`.
- **Fixed points of `h_k ↦ p_k/k`.** The algebra automorphism `T` of the symmetric functions with `T(h_k) = p_k/k`
  fixes a subspace of dimension A129528(n) in degree `n` (Proposition 4). Filtering by length, the graded pieces have
  dimensions given by the coefficients of MacMahon's q-Catalan numbers.
- **The same count for every quadratic substitution.** Write `u = Σ h_k t^k`, and let `φ(u) = u + c u² + ⋯` be any
  formal power series with `c ≠ 0`. The substitution `h_k ↦ [t^k] φ(u(t))` fixes a space of dimension exactly
  A129528(n) in degree `n`, with the same q-Catalan refinement. Examples: `log(1+u)` (the original conjecture),
  `e^u − 1`, `u/(1−u)`, `u + u²`.
  - Why: `φ` is the time-one flow of a vector field `c u² + ⋯`. The normal form (Lemma 6) reduces this to
    `u²/(1+μu)`, and Theorems 8 and 9 hold for every `μ`.
  - The condition `c ≠ 0` is needed. For `φ = u + u³` the dimensions are 1, 2, 2, 3, 4, 6, … instead of A129528.
- **The kernel of the derivation `h_k ↦ Σ_{i+j=k} h_i h_j`.**
  - On polynomials of length `d` in the `h`'s, its kernel has Hilbert series `q^d [2d choose d]_q / [d+1]_q`. This is
    the fake degree of the Specht module `S^(d,d)` (Theorem 5).
  - So the kernel has total dimension equal to the Catalan number `C_d`. It lives in weights `d, …, d²` and is
    one-dimensional in the top weight `d²`.
  - It is isomorphic to `Hom_{S_2d}(S^(d,d), R_2d)^*`, where `R_2d` is the coinvariant algebra, with explicit
    invariants built from Plücker coordinates (Remark, §9).
- **A cyclic generator.** The whole kernel is generated from its single top element by the reparametrization operators
  `L_k : h_m ↦ (m−k) h_{m−k}` (Theorem 9). The top element is given explicitly by a sum over rooted forests (Theorem 8).
- **A screening operator on the `c = 1` Fock space.** The proof of cyclicity, carried out in the cohomology of the
  Grassmannian `Gr(d, 2d)`, builds a screening operator `J` with the commutation identity `J J^∨ − A^∨ A = 2`. Its kernel
  in degree `m` has dimension `p(m) − p(m−1)` (§7).

### Off the Real Line and Rook to the Complex Plane (Jack polynomials)
- **Both real-rootedness assertions of Alexandersson–Haglund–Wang are false.** Hit polynomials (Conjecture 1(ii))
  fail at `n = 16`; rook polynomials (Conjecture 2(ii)) fail at `n = 28`. The second is not a consequence of the first,
  since AHW note that 1(ii) implies 2(ii), not the reverse. Both positivity assertions, 1(i) and 2(i), remain open.
- **No rook-board model for Jack rook numbers.** By Nijenhuis (1976), the rook polynomial of every board has only real
  zeros. More generally, so does the weighted rook polynomial of every nonnegative matrix. Hence no positive multiple of
  the numbers `b_k((14,14),(2¹⁴))` is the sequence of rook numbers of a board, of weighted rook numbers of a nonnegative
  matrix, or (by Heilmann–Lieb) of matching numbers of a graph. In the case `μ = λ = (n)` they are Lah numbers. This
  rules out extending that kind of combinatorial interpretation to all pairs.
- **No Ferrers-board model for Jack hit numbers.** By Haglund–Ono–Wagner (1999), the hit polynomial of every Ferrers
  board has only real zeros. Hence no positive multiple of the numbers `a_k((8,8),(2⁸))` is the hit-number sequence of
  a Ferrers board.
- **The coefficients are not Pólya frequency sequences, but they are still log-concave.**
  - By Aissen–Schoenberg–Whitney–Edrei, a finite nonnegative sequence is a Pólya frequency sequence exactly when its
    generating polynomial has only real zeros. So neither coefficient sequence is a Pólya frequency sequence.
  - Both sequences are nevertheless log-concave and ultra-log-concave (they satisfy Newton's inequalities), and all
    their 3×3 Toeplitz minors are nonnegative (checked exactly).
  - So the weaker conjecture "Jack hit and rook coefficients are (ultra-)log-concave" is still open.
- **Smallest counterexamples.** For hit polynomials the smallest counterexample has `n = 16` (exhaustive search over all
  pairs with `n ≤ 17`). For rook polynomials it has `22 ≤ n ≤ 28` (exhaustive search over all pairs with `n ≤ 21`).
- **A closed formula for two-column Jack polynomials.** For `μ = (2^a 1^b)`, the paper *Rook to the Complex Plane*
  proves an explicit product formula for `⟨J̃_μ, s_λ⟩` (Lemma 3). The coefficient is nonzero only for two-column `λ`.
