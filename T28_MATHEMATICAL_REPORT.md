# T28 Mathematical Report — Proving the Single-Row Certificate for the
# Task 23 Q₈ Construction

**Scope.** Continues T23–T27. T27 observed `c = λ·H_Z[k,:]` on all 112 audited
instances but could not prove it for the whole construction family (its E.3
verdict: "missing: an algebraic proof that the recipe always produces a
single-row c"). This task supplies that proof for the exact Task 23
parameterization, with no change to the Q₈ distance-bound statement.

**Artifacts.** Executable: `verification/t28_single_row_certificate.py`
(reuses the audited T25 prefix; independent Def 2.10 rebuild written fresh from
the paper text); log: `verification/t28_single_row_certificate.log` —
**59/59 checks OK, 0 FAIL** (exit 0), covering 252 instances (13 T23 + 99
remaining T27-audited + 140 fresh).

---

## Part A — Exact construction (retrieved from `t23_finite_d0_search.py`)

Not inferred from examples; read from the source (script §0 and Part A printout):

1. **Matrices A, B.** `make_cross_craft(mA, mB, rng, kind)` with
   `kind ∈ {place, two}` and the T23 size list
   `{(1,3),(3,1),(3,3),(3,2),(2,3)}`, over F₅, G_A = ⟨i⟩, G_B = ⟨j⟩.
   Each side is an m×m block over F₅[G_side]:
   * *place side* (`craft_place_side` / `craft_two_place`): **column 0 is
     (δ_e, 0, …, 0)** — single nonzero entry at (0,0); row 0 is
     (δ_e, unit, …, unit); the lower-right minor is solved so that
     det = 1 − E[ψ] (resp. (1−E[p₁])(1−E[p₂])); all other entries are random
     units (`rv_unit`).
   * *unit side* (`craft_unit_side`): same column-0/row-0 pattern, det = δ_e
     (trivial factor code, d = ∞).
   * *m = 1 side*: `[δ_e]`.
   Every draw satisfies the pattern (verified on all 252 instances, check A.1/E).
2. **Selected row of H_Z:** k = 0, i.e. the row (j = 0, t = 0, g = e).
3. **Scalar coefficient:** λ = 1 exactly (both entries of the row are 1).
4. **Physical coordinate ordering:** A-side columns `(j·m_B + r)·8 + gi`,
   B-side columns `8·n_A·m_B + (u·n_B + t)·8 + gi`, H_Z rows
   `(j·n_B + t)·8 + gi`, with `gi = MY_IDX[g]` and `MYP_ELEMS[0] = e`
   (asserted, check A.1). `my_lab` labels each coordinate
   `(reg, a-slot, b-slot, gi)`.
5. **Support set I:** `build_I(c, lab, mA, mB, 5)` — I_A = {(a1, pa)} hit by
   c's reg-0 support, I_B = {(a2, qa)} hit by c's reg-1 support (ABH coset
   tests); physical I contains every column whose (slot, coset) matches, the
   remaining coordinates free.
6. **Construction of c:** `eval_instance` sets
   `c = min_scalar_weight(HX, q, cap)` (t23 lines 285–404), the exact MITM
   minimum scalar-weight vector of ker H_X with
   `cap = min(5, d₀//2 − 1)` (≥ 2 whenever d₀ ≥ 6). Search order: w = 1
   (zero column), then w = 2 with q_ ascending, b ascending, lookup of
   `key(−b·col_{q_})` in the singles dict — **last writer wins (p ascending)**.

---

## Part B — Symbolic derivation: c = H_Z[0,:] for arbitrary draws

**Conventions (paper, §2 and Def 2.10).** L(a)[g,h] = a[g h⁻¹],
R(a)[g,h] = a[h⁻¹ g]; A^♮ = [L(a_ij)ᵀ], B^♮ = [R(b_ij)];
H_X = [A^♮ ⊗ I_{m_B}, −I_{m_A} ⊗ B^♮],
H_Z = [I_{n_A} ⊗ (B^♮)ᵀ, (A^♮)ᵀ ⊗ I_{n_B}], with the slot tensor
coupling blocks by Kronecker-delta.

### B.1 Evaluation of H_Z row (j = 0, t = 0, g = e)

* **A-part.** Block entry at column (j′, r′, g′):
  δ_{j,j′} · (B^♮)ᵀ[(0,·),(r′,·)] = δ_{0,j′} · b_{r′0}[e⁻¹ g′].
  The craft gives B column t = 0 as (δ_e, 0, …): b_{00} = δ_e and
  b_{r′≥1, 0} = 0. Hence j′ = 0, r′ = 0, g′ = e with coefficient
  b_{00}[e] = 1 — the A-side column (0,0,e), physical index **0**.
* **B-part.** Block entry at column (u, t′, g′):
  δ_{t,t′} · (A^♮)ᵀ[(0,·),(u,·)] = δ_{0,t′} · a_{u0}[e (g′)⁻¹].
  Craft column j = 0 of A is (δ_e, 0, …): a_{00} = δ_e, a_{u≥1,0} = 0.
  Hence t′ = 0, u = 0, g′ = e with coefficient a_{00}[e] = 1 — the B-side
  column (0,0,e), physical index **8·n_A·m_B**.
* **Central z-coordinate.** Both coordinates carry ABH = (pa, qa, h) =
  (0, 0, 0) — the z-part h is 0 (the support is not z-invariant: the z-flip
  of index 0 is index 7 ∉ supp, matching T27's c-z-invariant = 0/112).
* **Scalar coefficient:** 1 ∈ F₅.

    ⇒ H_Z[0,:] = e₀ + e_{8 n_A m_B}   (exact; no coordinate permutation,
      no sign change, λ = 1).

### B.2 The MITM search returns exactly this vector — for every draw

**(i) w = 1 is unreachable.** Every craft row 0 is nonzero (δ at (0,0), units
at (0, c≥1); m = 1 gives [δ_e] ≠ 0), so a_{0j} ≠ 0 for all j and b_{0t} ≠ 0
for all t; every column of H_X has a nonzero A-part (row (0, ·)) or B-part
(row (·, 0)) entry. No zero column → the search proceeds to w = 2.

**(ii) Support of col₀.** The A-side column (0,0,e) has A-part rows
(i, s = 0, g′) with value a_{i0}[g′]: a_{00} = δ_e and a_{i≥1,0} = 0, so its
support is the single row (0,0,e) of H_X with value 1.

**(iii) Only col₀ and col_{8 n_A m_B} are proportional to col₀.** A
proportional column must have the same support {(0,0,e)}.
*A-side columns (j,r,g):* support ⊆ rows (i, r, ·) — needs r = 0; a single
row forces a_{0j} = single-point at g′ = e and a_{i≥1,j} = 0. For j ≥ 1 the
rows i ≥ 1 of craft column j are random units ≠ 0 — impossible; j = 0 gives
col₀ itself. *B-side columns (u,t,g):* support ⊆ rows (u, s, ·) with b_{s,t}
— needs t = 0 (column 0 of B), s = 0, g = e → row (u,0,e), equal to (0,0,e)
only for u = 0 — the column (0,0,e), index 8·n_A·m_B. Its value at row
(0,0,e) is −b_{00}[e] = −1, i.e. col_{8n_Am_B} = −col₀ (CSS, consistent with
H_Z[0,:] ∈ ker H_X).

**(iv) Search order terminates at q_ = 0, b = 1.** The singles dict
(last writer, p ascending) for key(−col₀) receives writes only from
p = 0 (a = 4) and p = 8·n_A·m_B (a = 1) by (iii); the larger index wins, so
`single[key(−col₀)] = (8·n_A·m_B, 1)`. The w = 2 loop begins with
q_ = 0, b = 1: the lookup succeeds with p ≠ q_, so the MITM returns
v = 1·e_{8n_Am_B} + 1·e₀ **before any other pair is examined**. Exotic
proportional pairs (possible in principle for special unit draws, at q_ ≥ 1)
are therefore never reached.

**(v) Recipe cap.** The eligible family has d₀ ≥ 6 ⇒ cap ≥ 2, so the recipe
invokes exactly this w = 2 code path; cap = 5 gives the identical vector
(check "recipe cap == cap-5", 252/252).

**Theorem B.1 (single-row certificate, symbolic).** For every output of
`make_cross_craft` at q = 5 — every admissible size, every kind, every random
draw — and every cap ≥ 2, `min_scalar_weight(HX, 5, cap)` returns
c = H_Z[0,:] exactly (λ = 1, k = 0). ∎ (Steps (i)–(v).)

### B.3 The formula is about the real Def 2.10 matrices

`fresh_def210` rebuilds H_X, H_Z **independently from the paper's text**
(explicit L/R regular representations from the group table, δ-coupled block
placement; no entry-wise formulas of the audited scripts are used) and equals
the audited `my_def210` on **252/252 instances**; the fresh matrices satisfy
CSS on all of them. All structural checks (B.2–B.6) were run against the
fresh matrices, not a cached one.

---

## Part C — Support containment: supp(H_Z[0,:]) ⊆ I

**Theorem C.1.** For every instance of the family,
supp(H_Z[0,:]) = {0, 8·n_A·m_B} ⊆ I = build_I(c, lab, mA, mB, 5), with no
extra hypotheses.

*Proof.* By Theorem B.1, c = H_Z[0,:], so the claim is supp(c) ⊆ I for the
I of the construction. Compute build_I on c = e₀ + e_{8n_Am_B}:

* reg-0 block of c sits at (a1 = j = 0, gi = e): ABH(e) = (pa, qa, h) =
  (0, 0, 0), so **I_A ∋ (0, 0)**;
* reg-1 block at (a2 = t = 0, gi = e): **I_B ∋ (0, 0)**.

Physical membership: index 0 is a reg-0 column with j = 0 and pa(e) = 0 →
(j, pa) = (0, 0) ∈ I_A → 0 ∈ I. Index 8·n_A·m_B is a reg-1 column with
t = 0 and qa(e) = 0 → (t, qa) = (0, 0) ∈ I_B → 8·n_A·m_B ∈ I. Both have
h = 0, and the remaining coordinates (r on the A-side, u on the B-side, and
the free coset partners) are irrelevant to membership. Hence
supp(H_Z[0,:]) ⊆ I. The argument uses only the craft zero-pattern (column 0
= δ_e) and the subgroup structure (the coset tests pa, qa of e vanish) —
both hold for every admissible parameter choice. ∎

(Verified: 252/252, checks C.1 and C.2.)

---

## Part D — Zero-extension theorem (Task 27 affine criterion applied)

**Theorem D.1 (construction-specific zero-extension).** For every admissible
parameter choice in the Task 23 family (sizes per `make_cross_craft`,
kind ∈ {place, two}, any draw, q = 5), with H_X, H_Z the Def 2.10 matrices,
c the recipe's MITM output, and I = build_I(c, …):

1. c ∈ rowspace(H_Z) — indeed c = H_Z[0,:] (Theorem B.1);
2. supp(c) ⊆ I (Theorem C.1);
3. y = e₀ satisfies H_Z[:,I]ᵀ y = c[I] and H_Z[:,I^c]ᵀ y = 0, hence
   e₀ ∈ S ∩ K;
4. therefore, by Task 27 Theorem A.1, the restricted certificate extends to
   a **full** certificate: c ∈ rowspace(H_Z) with an explicit full witness
   (the same y = e₀), and the canonical restricted solve y₀ also satisfies
   y₀ ∈ K (verified 252/252).

*Proof.* (1) Theorem B.1; (2) Theorem C.1; (3) H_Z[0, I^c] = 0 because
supp(H_Z[0,:]) ⊆ I, and H_Z[:,I]ᵀ e₀ = H_Z[0,I] = c[I] because
c = H_Z[0,:]; (4) Task 27 A.1 (⇐ direction). ∎

**Counterexample branch: none.** The identity is exact for every parameter
choice — the proof covers all draws, so no smallest counterexample exists
within the family. Theorem D.1 does **not** touch the distance-bound
statement: it discharges the zero-extension step *for the Task 23 family
only*; no claim about D ≥ ⌊d₀/2⌋ is made (standing rule).

---

## Part E — Independent verification (59 checks, 252 instances)

| cohort | seeds | instances | result |
|---|---|---|---|
| E.1 — original T23 examples (exact t23 eligibility) | 2301 | 13 | all pass |
| E.2 — T27 audited: T25-fresh eligible / T26 first-30 | 2511–2515 / 2601–2605 | 69 / 30 (eligible 67) | all pass |
| E.3 — fresh admissible choices (≥ 30 required) | 2801–2810 | **140** | all pass |

Per instance (against the **freshly rebuilt** Def 2.10 matrices): craft
zero-pattern; fresh == audited builder; CSS; H_Z[0,:] = e₀ + e_{8n_Am_B};
recipe c == that row (λ = 1, k = 0); recipe cap == cap-5 search; the
proportional-to-col₀ set is exactly {0, 8·n_A·m_B}; no zero H_X column;
MITM singles-dict writer = (8·n_A·m_B, 1); supp(H_Z[0,:]) ⊆ I with the
explicit (j=0, pa=0)/(t=0, qa=0) coordinates; e₀ solves the restricted block
and lies in K; canonical restricted certificate in K; independent full-system
rank membership. Observed weights all equal 2; supports all in
{(0,24), (0,48), (0,72)} = {0, 8·n_A·m_B} per size.

---

## Part F — Correction of the Task 27 report

The T27 report's Theorem A.2 paragraph previously contained the false
sentence "c = (1,0) = 1·H_Z[0,:] ∈ rowspace(H_Z)". Corrected (deliverable 4):

* H_Z = [1 1] has row space {(a, a) : a ∈ F₅}; c = (1,0) is **not** of that
  form, equivalently c ≠ λ·H_Z[0,:] for every λ — so **c ∉ rowspace(H_Z)**.
* The example therefore has stmt1 (supp(c) ⊆ I) and stmt2 (S nonempty, S = {1})
  true while stmt3 fails — it demonstrates precisely the **failure of the
  implication from restricted membership (stmt2) to full membership (stmt3)**,
  which is its purpose; S = {1}, K = {0}, S ∩ K = ∅.
* The T27 script and its log were already correct (`stmt3=False`, log line 60);
  only the report sentence (and the S24 parenthetical "c nevertheless in
  rowspace") were wrong. The S24 wording is corrected by explicit note in the
  S25 entry. Script checks F.1–F.2 assert the corrected report.

---

## Deliverables checklist

- [x] Exact construction specification (Part A; script §Part A printout).
- [x] Symbolic proof (Theorems B.1, C.1, D.1 — every admissible parameter
      choice, any draw) — no counterexample exists in the family.
- [x] Executable verification script + full log:
      `verification/t28_single_row_certificate.py`,
      `verification/t28_single_row_certificate.log` (59/59 OK, exit 0;
      seeds 2301, 2511–2515, 2601–2605, 2801–2810).
- [x] Corrected Task 27 report (`T27_MATHEMATICAL_REPORT.md`, Part F).
- [x] S25 appended to RESULTS_LOG (after all checks passed), including the
      correction note for S24's parenthetical.