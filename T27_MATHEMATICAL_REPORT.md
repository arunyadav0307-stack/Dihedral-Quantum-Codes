# T27 Mathematical Report — Proving the Zero-Extension Condition for Eligible Q₈
# Low-Weight Vectors (strict continuation of T24–T26)

**Scope.** T24–T26 established the corrected reduced matrices and showed that the
restricted pair is **not CSS** (T26), so the rectangular Lemma 3.7 route into the
physical pair cannot be used. This task investigated the remaining logical route for
the paper's argument — the **zero-extension step** (Lemma 3.3: a representative
chosen inside I, extended by zeros, used with the reduced pair) — via T25's exact
affine-certificate condition. No design of the reduced matrices was changed.

**Artifacts.** Executable: `verification/t27_zero_extension_proof.py`
(reuses the T25 prefix for all builders); log:
`verification/t27_zero_extension_proof.log` — **15/15 checks OK, 0 FAIL** (exit 0),
with complete per-instance records for all audited examples and the exact
counterexample of Part A.

---

## Part A — The affine-certificate criterion (PROVED; sharp)

**Setup (coordinates).** F = F_q with q = |G_AB| = 8 (q is a power of the group
order, per Def. 2.10's F_q[G_AB]-module setting). H_Z ∈ F^{r_Z × N}, r_Z = q·n_A·n_B,
N = q(n_A m_B + m_A n_B). Let I ⊆ {0,…,N−1} (|I| = 8|script I|, T25), and write
H_Z = [H_Z[:,I] | H_Z[:,I^c]].

**Theorem A.1 (criterion).** For c ∈ F^N with **supp(c) ⊆ I**, put
S = { y ∈ F^{r_Z} : H_Z[:,I]ᵀ y = c[I] } and K = ker(H_Z[:,I^c]ᵀ). Then

    c ∈ rowspace(H_Z)   ⟺   S ∩ K ≠ ∅.

*Proof.* (⇐) If y ∈ S ∩ K then H_Z[:,I]ᵀ y = c[I] and H_Z[:,I^c]ᵀ y = 0, i.e.
H_Zᵀ y = c (the I^c block is zero because supp(c) ⊆ I, so c[I^c] = 0), hence
c = H_Zᵀ y ∈ rowspace(H_Z). (⇒) If c = H_Zᵀ y = H_Z[:,I]ᵀ y_I + H_Z[:,I^c]ᵀ y_{I^c}
for some y, then y_I ∈ S and, using supp(c) ⊆ I ⇒ c[I^c] = 0, the vector
y′ = y_I − y_{I^c} satisfies H_Z[:,I]ᵀ y′ = c[I] and H_Z[:,I^c]ᵀ y′ = 0 − 0 = 0, so
y′ ∈ S ∩ K. **Same vector in both blocks throughout; both directions exact.**
F is a field (no zero-divisors), so no extra hypotheses are needed. ∎

**Corollary A.1 (path equivalence).** Hence "stacked rank test" and "full-system
solve" are equivalent under supp(c) ⊆ I — verified numerically on all 112 audit
instances (B.9, B.10).

**Theorem A.2 (sharpness — exact counterexample).** With H_Z = [1 1] (1×2),
I = {0}, c = (1,0): S = {y : H_Z[:,{0}]ᵀ y = c[{0}]} = {1} ≠ ∅, and
K = ker(H_Z[:,{1}]ᵀ) = ker([1]) = {0}, so **S ∩ K = ∅**. Crucially,
**c ∉ rowspace(H_Z)**: the row space of H_Z = [1 1] is {(a, a) : a ∈ F_q}, and
c = (1,0) is not of that form — equivalently c ≠ λ·H_Z[0,:] for every λ ∈ F_q,
since H_Z[0,:] = (1,1) while c has entries 1 and 0. Hence stmt1 (supp(c) ⊆ I)
and stmt2 (S nonempty) both hold while stmt3 (c ∈ rowspace(H_Z)) **fails**:
the restricted membership certificate (stmt2) does **not** extend to a full
row-space membership — this is exactly the failure of the implication
"restricted membership ⇒ full membership" that the example was constructed to
demonstrate. The missing half of the criterion is the K condition. This
counterexample (T25's A.3, replayed) disproves the over-strong reading
"stmt2 ⇒ stmt3" and certifies that no proof may rest on the restricted solve
alone (T27 constraint honored: restricted solves were recorded as evidence only,
never as proof). [Corrected in T28 Part F: the earlier draft of this paragraph
incorrectly stated "c = 1·H_Z[0,:] ∈ rowspace(H_Z)", which is false and would
have made the example contradict its own purpose.]

---

## Part B — Audit of all 112 eligible examples (13 + 69 + 30)

**Cohorts (exactly reproduced).** Cohort 1: the 13 T23 examples (seed 2301,
replay through `build_I`, B.1). Cohort 2: the 69 T25-fresh eligible instances
(seeds 2511–2515; the same d₀ < 6 eligibility rule — B.2 count = 69 ✓). Cohort 3:
the 30 T26-fresh-analyzed instances (seeds 2601–2605, first 30 eligible; the same
run yielded 67 eligible — B.3 ✓).

**Six recorded fields per instance (B.1–B.5, full records in the log).**
1. (q, m_A, n_A, m_B, n_B); 2. d₀, scalar w_H(c), support of c;
3. S nonempty (stmt2); 4. S ∩ K nonempty; 5. canonical restricted certificate
y₀ ∈ K; 6. full-system row-space solve of c vs H_Zᵀ.

**Results (112/112 everywhere; B.5 aggregates).**

| field | count |
|---|---|
| stmt2 (S nonempty) | 112/112 |
| S ∩ K nonempty (⟺ stmt3 by A.1) | 112/112 |
| canonical y₀ ∈ K | 112/112 |
| paths agree (stacked vs full solve) | 112/112 |
| full-system solve confirms c ∈ rowspace(H_Z) | 112/112 |
| supp(c) ⊆ I (build_I) | 112/112 |
| **single-row certificate c = λ·H_Z[k,·]** | **112/112** (λ = 1, k = 0 in every printed sample) |
| H_Z[:,I^c] = 0 (trivial condition) | **0/112** (e.g. X-(1,3)#0: HZ[Ic] ≠ 0) |
| c z-invariant | 0/112 (the two support positions are never a z-pair) |
| z-stability of I | 112/112 (automatic — non-discriminating) |

Representative instance (X-(1,3)#0, cohort 1): dims (5,1,1,3,3), d₀ = 8,
w_H(c) = 2, supp(c) = {0, 24} ⊆ I, |I| = 16, rank H_Z[:,I] = 13/24, S = T,
S ∩ K = T, y₀ ∈ K, full solve = T, single-row (k = 0, λ = 1).

---

## Part C — Structural sufficient conditions, tested separately

1. **Q₈ subgroup structure (admissibility).** Holds on all 112 by construction —
   not discriminating (every audited instance is admissible by the eligibility
   rules of T23–T26).
2. **Trivial condition H_Z[:,I^c] = 0.** **Fails** on the main instance and on
   112/112 (C.2) — the I^c columns are *not* zero, which is exactly why the
   restricted solve alone proves nothing (A.2).
3. **z-stability of I.** Holds on 112/112 automatically (the ABH coset tests are
   z-invariant because z is central) — **non-discriminating**; by itself it
   explains nothing (C.3).
4. **Support containment supp(c) ⊆ I.** True on 112/112 by construction, but
   **insufficient** — A.2 is a support-contained counterexample (C.1).
5. **Single-row certificate** — **the one condition that works** (C.4):

> **Theorem C.4 (construction-specific sufficient condition).** Let H_Z ∈ F^{r_Z×N}
> (F a field), I ⊆ columns, c ∈ F^N with supp(c) ⊆ I, and suppose
> **c = λ·H_Z[k,:] for some row k and λ ∈ F**. Then λ·e_k ∈ S ∩ K, hence
> c ∈ rowspace(H_Z).
>
> *Proof.* H_Z[k, I^c] = 0 (columns of I^c vanish on row k since c has no support
> there) ⇒ H_Z[:,I^c]ᵀ (λ e_k) = λ·H_Z[k, I^c]ᵀ = 0 ⇒ λ e_k ∈ K.
> H_Z[:,I]ᵀ (λ e_k) = λ·H_Z[k, I] = c[I] ⇒ λ e_k ∈ S. Both blocks, same vector. ∎

C.4b verifies the antecedent constructively on **112/112** audited instances
(the printed λe_k really satisfies both block equations every time). Together with
Theorem A.1 this *explains* every observed success — and it is genuinely
condition-specific: A.2 has S ≠ ∅ without it, C.2/C.3 fail as explanations, and
support containment alone is refuted.

**Conclusion of Part C.** A general sufficient condition over all admissible
matrices was **not** obtained: the only proved sufficient condition (C.4) is
sufficient but not shown necessary in general, and its antecedent is verified only
on the tested constructions (it is a *recipe* property, not a theorem about all
admissible H_X/H_Z). Construction-specific lemma (Theorem C.4 + its verified
antecedent on the T23/T25/T26 recipes) is the deliverable.

---

## Part D — Counterexample search (scope-limited; finite absence ≠ theorem)

**Target.** finite d₀, scalar w_H(c) < ⌊d₀/2⌋, c ∈ ker H_X, supp(c) ⊆ I,
c[I] ∈ rowspace(H_Z[:,I]), but **c ∉ rowspace(H_Z)** — i.e. exactly the failure
mode of the zero-extension step (stmt2 true, stmt3 false), under Def. 2.10 exact
physical matrices and the scalar Hamming convention.

**Scope (D.2).** Seeds 2701–2710 × 14 recipes = 140 candidates; 130 eligible
(finite d₀, w < ⌊d₀/2⌋, c ∈ ker H_X). Of these, **0** had w ≥ 3 (all eligible c
are weight-2 rows of H_Z), so the search's discriminating power comes from the
structure of weight-2 vectors in ker H_X.

**Result (D.3, D.4).** **No counterexample:** package counterexamples
(stmt2 ∧ supp⊆I ∧ ¬stmt3) = 0/130; plain stmt3 failures = 0/130. Every searched
c satisfied supp(c) ⊆ I, S ≠ ∅, and c ∈ rowspace(H_Z) — equivalently, every c
was a scalar multiple of an H_Z row (C.4 antecedent), which by A.1/C.4 forces
stmt3.

**Scope statement (required).** This is finite evidence over 130 fresh eligible
instances from a fixed recipe family; it is **not** a proof. Consistency with the
bound is noted (every counterexample would contradict D ≥ ⌊d₀/2⌋), but no theorem
is drawn from finite testing (standing rule).

---

## Part E — Classification of the five statements

1. **Affine-certificate criterion (c ∈ rowspace(H_Z) ⟺ S ∩ K ≠ ∅, given
   supp(c) ⊆ I): PROVED.** Complete proof in A.1 (both directions, same vector,
   dimensions checked); sharpness certified by the exact counterexample A.2
   (stmt2 alone insufficient); numerically the two membership paths agree on all
   112 audit instances (B.9/B.10).
2. **Zero-extension for all admissible Q₈ instances: UNRESOLVED.** No
   counterexample in 130 fresh + 112 audited eligible instances, but no general
   proof either: a general proof would essentially establish the distance bound's
   contested step, and the only sufficient condition found (C.4) is verified on
   constructions, not proved for all admissible matrices. Finite absence is never
   promoted to a theorem (standing rule).
3. **Zero-extension for the T23 low-weight construction: UNRESOLVED as a
   statement about the whole family, with strong construction-specific evidence.**
   The single-row certificate holds on 112/112 audited instances (all 13 T23,
   matching T24's |supp y| = 1; plus 69 T25-fresh and 30 T26-fresh), and
   Theorem C.4 converts it into S ∩ K ≠ ∅ wherever it holds. Proved: the
   conditional theorem and its antecedent on every tested instance. Missing: an
   algebraic proof that the recipe *always* produces a single-row c (random
   draws cannot be proved by testing).
4. **A general sufficient condition: PROVED as a conditional theorem (C.4 —
   single-row certificate, exact proof for arbitrary matrices), UNRESOLVED as a
   universally-applicable condition** (whether C.4's antecedent — or any structural
   condition from the Q₈ setup, e.g. centrality of z, z-stability of I — holds for
   ALL admissible instances is open; z-stability is automatic and thus
   non-discriminating; support containment alone is disproved by A.2).
5. **The Q₈ distance bound D ≥ ⌊d₀/2⌋: NEITHER PROVED NOR DISPROVED.** Its
   zero-extension step now rests on E.2/E.3 (unresolved); no counterexample was
   found, but by D.1 a counterexample would have contradicted the bound, so the
   absence of one is evidence for, not proof of, the bound. Every logical
   implication in the proof chain is NOT yet established (restricted CSS fails,
   T26; zero-extension general case open), so no claim is made either way
   (standing rule).

---

## Deliverables checklist

- [x] Executable script: `verification/t27_zero_extension_proof.py`
      (reuses the audited T25 prefix; exit 0).
- [x] Log with reproducible seeds (2301 / 2511–2515 / 2601–2605 / 2701–2710),
      complete six-field records for all 112 audited instances, and the exact
      counterexample (A.2): `verification/t27_zero_extension_proof.log`
      (15/15 checks OK, 0 FAIL).
- [x] Counterexample search: none found in scope; scope stated explicitly (D.4).
- [x] This report: proofs (A.1, A.2, C.4) separated from computational evidence
      (B, C.4b, D).
- [x] RESULTS_LOG entry S24 appended (only after all checks passed).