# T30 PART F — Phase 1 & 2: Independent Validation of Part E and the Final Theorem Status

Branch: `arena/ab8d8391-dihedral-quantum-codes`. Standing mode: step-by-step, decisions asked
at genuine forks. This file is the Phase 1 + Phase 2 deliverable of Part F (paper-completion);
the manuscript is the Phase 4 deliverable.

---

## 1. Phase 1 — independent inspection of Part E's identification proof

### 1.1 What was checked, from scratch

Part E's symbolic identification was re-derived without trusting its write-up:

- **A-block.** With left transversals `t_k` (of `H = G_A ∩ G_B` in `G_A`) and `s_β` (in `G_B`),
  the coordinate map `ψ(k,β,λ) = t_k · s_β · λ` is a bijection `ℓ_A·ℓ_B·|H| → G`
  (index product = |G|). The physical A-block of `H_X` is `L(a)^⊤`, whose entry at ψ-coordinates is
  `a[ψ_c ψ_r^{-1}]`. For `β_r ≠ β_c` the element `ψ_c ψ_r^{-1}` lies outside `G_A`
  (it lies in `t G_B t'` with a `G_B`-part outside `H`), and `a` is supported on `G_A`,
  so the entry vanishes: **the `δ_{β_rβ_c}` structure is structural**, not accidental.
  For `β_r = β_c = β` and `H ⊆ Z(G_B)` the `s_β`-conjugation cancels and the entry equals
  `a[t_{k_c}(λ_c λ_r^{-1}) t_{k_r}^{-1}]`, which is exactly the expansion of the reduced
  `F_q[H]`-block (below).
- **B-block.** Physical entry `R(b)[ψ_r,ψ_c] = b[ψ_c^{-1}ψ_r]`. For `k_r ≠ k_c` the argument
  lands outside `G_B` unless `t_{k_c}^{-1}t_{k_r} ∈ H`, i.e. `k_r = k_c`: the `δ_k` structure is
  structural. For `k_r = k_c` the entry is `b[λ_c^{-1} T λ_r]` with `T = s_{β_c}^{-1}s_{β_r}`,
  which the reduced `B♯` reproduces (below).
- **Reduced matrices (the pinned convention).** For `M ∈ Mat(F_q[H])` write
  `expand(M)[(k_r,λ_r),(k_c,λ_c)] = M[λ_c λ_r^{-1}]` (right-convolution convention; `H` abelian).
  Then, with
  - `♯A[k_r,k_c][μ] := a[t_{k_c} μ t_{k_r}^{-1}]`  — the block transpose of the matrix of
    left-multiplication by `a` (this is the paper's `⊤` in `[L_H(a_{ij})^⊤]`);
  - `B♯[β_r,β_c][ν] := b[(s_{β_c}^{-1} s_{β_r}) ν^{-1}]`;
  one gets `expand(♯A ⊗ I_{ℓ_B}) =` physical A-block and
  `expand(I_{ℓ_A} ⊗ B♯) =` physical B-block, entrywise, under `ψ`.
  The sign `−` on the B-block of `H_X` matches the printed `H_X`.
- **Numerical pinning.** `verification/t30_partf_formula_pin.py` (deterministic, no rng) tests all
  16 sign/inversion conventions on `G = D₈`, `G_A = ⟨r⟩`, `G_B = ⟨r²,s⟩`, `H = ⟨r²⟩ ⊆ Z(G_B)`:
  **all 16 pass** — because `|H| = 2` makes every inversion invisible
  (the "|G_AB| = 2 ⇒ twist invisible" phenomenon already recorded in Part E). Log:
  `verification/t30_partf_formula_pin.log`. The general-`|H|` convention above is fixed by hand
  (proofs in §1.3), not by the `|H| = 2` test.

### 1.2 Flaws found in Part E's write-up (repairs applied, statement preserved)

1. **§3.3 commutation identity was stated as automatic.** The identity
   `σ_{β'}(λ)·T = T·σ_β(λ)` with `T = s_{β'}^{-1}s_β` holds **iff**
   `s_β^{-2}s_{β'}^{2} ∈ C_{G_B}(H)`; it is not a formal consequence of normality.
   *Repair:* the manuscript states the identification under the hypothesis
   **`H ⊆ Z(G_B)`** (all σ trivial, all instances in scope: `|H| = 1` trivial-intersection
   cases of Remark 3.9, `Q₈` with `H = ⟨z⟩`, `D₈`/`D₁₆` with `H = ⟨r²⟩`), and records the
   weaker transversal condition `s_β² ∈ C_{G_B}(H)` as a remark. Under `H ⊆ Z(G_B)` the
   theorem statement is unchanged and the proof is complete.
2. **§2.2 `B♯` row/column ambiguity.** The verified convention acts on the **column** index:
   `(B♯[β,β'])(μ) = b[σ_{β'}(μ^{-1}) s_{β'}^{-1} s_β]`. Pinned in the manuscript.
3. **§3.2 off-diagonal wording** (`s_{j'} μ s_j^{-1}` on both sides) corrected to
   `s_{j'} μ s_j^{-1} ∈ G_AB ⟺ j' = j` (via `G_AB ⊴ G_B`).

**Phase 1 verdict: Part E's identification theorem ACCEPTED as a manuscript result**, with the
three repairs above; every step re-derived independently and the pinned conventions verified
deterministically.

### 1.3 Hand proofs used in the manuscript (under `H ⊆ Z(G_B)`)

- *A off-diagonal:* `ψ_c ψ_r^{-1} = t_{k_c} (s_{β_c} λ_c λ_r^{-1} s_{β_r}^{-1}) t_{k_r}^{-1}`;
  membership in `G_A` forces `β_r = β_c` (else the `G_B`-part is in `G_B \ H`).
- *A diagonal:* central `H` kills the `s_β`-conjugation:
  entry `= a[t_{k_c}(λ_cλ_r^{-1})t_{k_r}^{-1}] = expand(♯A)` (abelian `λ_cλ_r^{-1} = λ_rλ_c^{-1}`
  is **not** assumed — the expand convention `M[λ_cλ_r^{-1}]` matches directly).
- *B:* `ψ_c^{-1}ψ_r = λ_c^{-1} T λ_r = T·λ_c^{-1}λ_r = T·(λ_cλ_r^{-1})^{-1}`
  (central + abelian), equal to `expand(B♯)[β_r,β_c] = b[T·(λ_cλ_r^{-1})^{-1}]`.
  `δ_k` from `t_{k_c}^{-1}t_{k_r} ∈ H ⟹ k_r = k_c`.

---

## 2. Phase 2 — does the hypothesis imply the `dim C = 0` gate (c)? Does general-m ZE follow?

### 2.2 Gate (c): **PROVEN** under an explicit convention for the four codes

The paper asserts, without proof (p.12, between the column count and Lemma 3.7):

> "Hence ♯A[I_A], B♯[I_B] have at most d₀ − 1 columns which implies that all columns in the
> parity check matrices are linearly independent. This gives
> dim C(♯A[I_A]) = dim C(B♯[I_B]) = 0."

**Column-independence lemma (proved).** Define the four codes of `d₀` as the kernel codes of the
four parity-check blocks of the construction (this is footnote 8's "code with parity check
matrix", read for the expansions that actually enter `H_X, H_Z`):

- `C(A) := ker(expand ♯A)` with `expand ♯A = [L_G(a_{ij})^⊤]` (A-block of `H_X`),
- `C(A^⊤) := ker[L_G(a_{ij})]` (A-block of `H_Z`),
- `C(B) := ker(expand B♯)` with `expand B♯ = [R_G(b_{ij})]` (B-block of `H_X`),
- `C(B^⊤) := ker[R_G(b_{ij})^⊤]` (B-block of `H_Z`).

*Claim.* Let `c ∈ ker H_X` with `w_H(c) < ⌊d₀/|H|⌋`, and let `I_A, I_B` label the incident
columns (paper's construction). Then `dim C(♯A[I_A]) = dim C(B♯[I_B]) = 0`.

*Proof.* Each label of `I_A` owns exactly `|H|` physical columns, and the incident-column count
satisfies `|I_μ|·|H| = |𝒥_μ| ≤ w_H(c)`. Hence the expanded reduced matrices have
`|I_μ|·|H| ≤ w_H(c) < ⌊d₀/|H|⌋·|H| ≤ d₀` columns. If the columns were dependent, zero-extending
the dependency would give `0 ≠ x ∈ ker(expand ♯A)` (resp. `ker(expand B♯)`) supported on
`|I_μ|·|H| < d₀` positions, so `w_H(x) < d₀ ≤ d(C(A)) ≤ w_H(x)` — contradiction. ∎

*Convention remark (recorded, not hidden).* Under a literal entrywise-`L` reading of `C(A)`
(`ker[L_G(a_{ij})]` without the transpose), the A-side kernel of the construction is
`ker[L_G(a_{ij})^⊤] = ker L(ā)` with `ā[g] = a[g^{-1}]`, which is a **different code** (left ideal
vs right ideal dual distances need not agree), and (c) would not follow. The block-kernel reading
above is the only one under which the paper's proof works; it is also the reading forced by
footnote 8 ("parity check matrix") since `A` enters the checks only through its blocks. The
manuscript defines `d₀` with this convention explicitly.

*Scope check:* the lemma uses only `d(C(A)), d(C(B)) ≥ d₀` for the `H_X` half and
`d(C(A^⊤)), d(C(B^⊤))` for the `H_Z` half — all four blocks are needed, exactly as in `d₀`.

### 2.3 General-m ZE / the final step: **OPEN** (not implied by identification + (c) + Lemma 3.7)

The paper's final step ("`c` obtained from `c[𝒥]` by extending with zeroes ⇒ `c ∈ C(H_Z)^⊥`")
requires `embed(rowspace H_Z^red) ⊆ rowspace H_Z` — or, directly, the statement

> **(G2) CHECK2:** every nonzero `c ∈ ker H_X` with `w_H(c) < ⌊d₀/|H|⌋` lies in `row(H_Z)`
> (and symmetrically for `H_Z ↔ H_X`).

- The rowspace route is **disproved computationally**: reduced-full `H_Z` vs physical `H_Z`
  rowspaces differ in every tested nonempty configuration (T20 R1: union rank 9 > 8 at `D₈`;
  Part E §4.2: `D₁₆` rank 15 vs union 27, and 432/512 under `ψ`). T25 A.3/A.4 locate the
  conflation (vector identity ≠ rowspace membership) verbatim on p.13.
- The direct statement (G2) is **not** refuted by those tests: T20's counterexamples use the
  weaker premise `c[𝒥] ∈ ker(H_X[:,𝒥])` and block weight (T21-corrected), so (G2) with
  `c ∈ ker H_X` full + scalar weight remains **[OP]** (Part D §4, Link 4).
- Identification + (c) + Lemma 3.7 give `c[𝒥] ∈ row(H_Z^red)` only; the bridge to
  `row(H_Z)` is exactly (G2). **Therefore the general-m bound does not follow from the
  corrected hypotheses: it stays OPEN (neither proved nor disproved)** — consistent with T29.

### 2.4 The m = 1 base case: **PROVEN** (new theorem, `ℓ_A, ℓ_B ≤ 2`)

**Theorem (manuscript Thm 7.3).** Under Theorem 3.8's group hypotheses, `m_A = m_B = 1`,
`a, b ≠ 0`, and `[G_A:H] ≤ 2`, `[G_B:H] ≤ 2`:
`D(LP(a,b)) ≥ ⌊d₀/|H|⌋`.

*Proof.* (i) `H_X = [L(a)^⊤ | −R(b)]` has no zero column when `a,b ≠ 0` (a zero column in the
first block forces a row of `L(a)` to vanish, i.e. `a = 0`; second block likewise `b = 0`), so
every nonzero `c ∈ ker H_X` has `w_H(c) ≥ 2`. (ii) Suppose a nonzero witness
`c ∈ ker H_X` with `w_H(c) < ⌊d₀/|H|⌋` exists; then `⌊d₀/|H|⌋ ≥ 3`, i.e. `d₀ ≥ 3|H|`.
(iii) If `a` were a non-unit of `F_q[G_A]`, then `ker L(a) ≠ 0` (in a finite-dimensional
algebra a non-unit has non-injective left multiplication), giving a nonzero kernel vector of
weight `≤ |G_A| = ℓ_A|H| ≤ 2|H|`, hence `d₀ ≤ 2|H| < 3|H| ≤ d₀` — contradiction; so `a` is a
unit, and likewise `b`. (iv) Lemma R (Part D §5): for units,
`row(H_Z) = ker(H_X)` (CSS containment + rank `= |G|` on both sides), so `c ∈ row(H_Z)` —
contradicting `c` being a nontrivial witness (`c ∈ ker H_X ∖ row(H_Z)`). The symmetric half
(`c ∈ ker H_Z` ⇒ `c ∈ row(H_X)`) bounds the other CSS distance. Hence `D ≥ ⌊d₀/|H|⌋`. ∎

*Notes.* (a) The chain does **not** use identification, gate (c), or Lemma 3.7 — at `m = 1` the
reduced machinery is redundant for the distance bound (Part D's observation, now promoted to a
theorem). (b) The numerical hypothesis `ℓ_A, ℓ_B ≤ 2` is load-bearing: it is exactly what forces
`d₀ ≥ 3|H| > ℓ|H| ≥ d(C(·))` for non-units. It holds for every instance in this project
(`Q₈`: `ℓ = 2,2`; `D₈`/`D₁₆`: `ℓ = 2,2`) but **not** for Remark 3.9's trivial-intersection
flagships (`|H| = 1`, `ℓ` large), which remain covered only by the conditional general theorem.
(c) `d₀ = ∞` (units) is handled with `min ∅ = ∞`.

### 2.5 Final theorem status (input to Phases 3–5)

| Statement | Status |
|---|---|
| Identification (A- and B-blocks of `H_X`, `H ⊆ Z(G_B)` or transversal condition) | **PROVEN** (Phase 1, repairs applied) |
| Gate (c) column independence / `dim C = 0` | **PROVEN** (explicit block-kernel convention) |
| Rectangular Lemma 3.7 (`dim LP = 0` over abelian `H`) | **PROVEN** (T25, 40/40 + cited [12, L16]) |
| CSS rank/dimension `k = N − rank H_X − rank H_Z` | **PROVEN** (paper Prop 3.1/3.2, verified) |
| Distance bound `D ≥ ⌊d₀/|H|⌋`, `m = 1`, `ℓ_A, ℓ_B ≤ 2` | **PROVEN** (new, §2.4) |
| Distance bound, general `m` (and `m = 1` with large `ℓ`) | **OPEN — conditional on (G2)**; neither proved nor disproved |
| `H_Z`-side identification / rowspace embed | **DISPROVED** as a general statement (T20/T25/Part E) |
| (G2) CHECK2, general `m`, admissible `c` | **OPEN [OP]** (no in-scope counterexample) |

**Replacement theorem for the manuscript = ICDT** (identification + conditional distance):
unconditional parts (identification, (c), Lemma 3.7, CSS, `m = 1` bound) + the single explicit
open hypothesis (G2) for the general bound.

---

## 3. Reproducibility

- `verification/t30_partf_formula_pin.py` + `.log` — deterministic convention pinning (16/16
  combos pass at `|H| = 2`; general-`|H|` convention fixed by the hand proofs of §1.3).
- All earlier evidence unchanged: `t19/t20/t25/t27` logs, `T24–T29` reports, `TEST1 44/44`,
  reduced CSS `8/8`, suites `112/112`, `59/59`, `52/52`.
