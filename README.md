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
- **Papers that depend on this conjecture.** None found. The conjecture was posed only on the symmetric functions catalog
  (Alexandersson, 2019). The only citing paper found for Clifford–Stanley's *Bottom Schur functions* (*The srank conjecture
  on Schur's Q-functions*, arXiv:0805.2782) studies a different rank question and does not use it.

### Off the Real Line (Jack hit polynomials, AHW Conjecture 1)
- **Conjecture 1(ii) is false; 1(i) is open.** The hit polynomial of `μ = (8,8)`, `λ = (2⁸)` has two non-real
  zeros, while all its coefficients `a_k` are nonnegative integers. So the positivity part 1(i) is untouched.
- **Conjecture 2(ii) does not follow.** Alexandersson, Haglund and Wang note that 1(ii) implies 2(ii). A counterexample
  to 1(ii) therefore says nothing about 2(ii), and indeed 2(ii) holds for this pair. It fails only later, at `n = 28`
  (see below).
- **No Ferrers-board model.** By Haglund–Ono–Wagner (1999), the hit polynomial of every Ferrers board has only real
  zeros. Hence no positive multiple of the numbers `a_k((8,8),(2⁸))` is the hit-number sequence of a Ferrers board,
  and no such interpretation can cover all Jack hit numbers.
- **Not a Pólya frequency sequence, but log-concave.**
  - By Aissen–Schoenberg–Whitney–Edrei, a finite nonnegative sequence is a Pólya frequency sequence exactly when its
    generating polynomial has only real zeros. So `a_k((8,8),(2⁸))` is not one.
  - It is still log-concave and ultra-log-concave (Newton's inequalities), and all its 3×3 Toeplitz minors are
    nonnegative (checked exactly).
  - So the weaker statement "Jack hit coefficients are (ultra-)log-concave" remains open.
- **Smallest counterexample.** An exhaustive search over all pairs with `n ≤ 17` finds no other failure, so `n = 16` is the
  smallest.
- **Papers that depend on this conjecture.** None found. No paper citing AHW (arXiv:1805.00511, 1810.12763) assumes
  real-rootedness. The related work concerns the positivity parts, which this result leaves open:
  - Haglund's Macdonald positivity conjecture, AHW Eq. (1), discussed in arXiv:2610.34772;
  - the falling-factorial Schur positivity conjecture for α-chromatic symmetric functions (arXiv:2407.06965), modeled
    on AHW;
  - the quasi-Yamanouchi interpretation of the one-row case (arXiv:1807.10821).

### Rook to the Complex Plane (Jack rook polynomials, AHW Conjecture 2)
- **Conjecture 2(ii) is false; 2(i) is open.** The rook polynomial of `μ = (14,14)`, `λ = (2¹⁴)` has two non-real
  zeros, while all its coefficients `b_k` are nonnegative integers. Together with the hit result, both real-rootedness
  assertions of Alexandersson–Haglund–Wang are now false, and both positivity assertions are open.
- **No rook-board or matching model.**
  - By Nijenhuis (1976), the rook polynomial of every board has only real zeros. More generally, so does the weighted
    rook polynomial of every nonnegative matrix, and by Heilmann–Lieb so does the matching polynomial of every graph.
  - Hence no positive multiple of `b_k((14,14),(2¹⁴))` is the rook-number sequence of a board, the weighted rook-number
    sequence of a nonnegative matrix, or the matching-number sequence of a graph.
  - For `μ = λ = (n)` the numbers `b_k` are the Lah numbers. This rules out extending that kind of interpretation to
    all pairs.
- **Not a Pólya frequency sequence, but log-concave.** As above, `b_k((14,14),(2¹⁴))` is not a Pólya frequency sequence.
  It is still log-concave and ultra-log-concave, and all its 3×3 Toeplitz minors are nonnegative (checked exactly). So
  "Jack rook coefficients are (ultra-)log-concave" remains open.
- **Smallest counterexample.** An exhaustive search over all pairs with `n ≤ 21` finds no failure, so the smallest
  counterexample has `22 ≤ n ≤ 28`. Within two-row `μ` and two-column `λ` up to `n = 38`, it fails only for
  `(k,k), (2^k)` with `k = 14, 16, 18`.
- **A closed formula for two-column Jack polynomials.** For `μ = (2^a 1^b)` the paper proves an explicit product
  formula for `⟨J̃_μ, s_λ⟩` (Lemma 3). The coefficient is nonzero only for two-column `λ`.
- **Papers that depend on this conjecture.** None found. As for Conjecture 1, no citing paper assumes the rook
  real-rootedness. The α-chromatic paper (arXiv:2407.06965) poses a falling-factorial Schur positivity conjecture
  modeled on 2(i), not on 2(ii), so it is unaffected.
