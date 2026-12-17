# T29 Mathematical Report — Complete the Q₈ Distance-Bound Proof Audit

**Scope.** Continues T23–T28. Audits the complete logical proof of
D ≥ ⌊d₀/2⌋ (Theorem 3.8, Q₈ case) against the rendered source (pages 12–13,
`proof_p12.png` / `proof_p13.png`, superseding OCR). The Task 28 single-row
certificate is placed exactly where it belongs; the general theorem is **not**
assumed from it. The distance-bound statement is not modified.

**Artifacts.** Executable: `verification/t29_bound_proof_audit.py`
(reuses the audited T25 prefix + T28's independent Def 2.10 rebuild); log:
`verification/t29_bound_proof_audit.log` — **52/52 checks OK, 0 FAIL**
(exit 0), covering all 252 previously established examples.

---

## Part A — Reconstruction of the original proof

Notation from the source: ℓ_A = [G_A : G_AB], ℓ_B = [G_B : G_AB]; the proof
replaces a_ij, b_ij by sharpA = [L_{G_AB}(a_ij)ᵀ] (blocks of size |G_A| over a
fixed G_AB-basis) and B^♯ = [R_{G_AB}(b_ij)], sets boldA = sharpA ⊗ I_{ℓ_B},
boldB = I_{ℓ_A} ⊗ B^♯, and typesets
H_X = [boldA ⊗ I_{m_B}, −I_{m_A} ⊗ boldB],
H_Z = [I_{n_A} ⊗ boldB, −boldA ⊗ I_{n_B}] (minus, no transposes — see Part C).

**The implication chain (hypotheses → conclusion):**

| step | hypotheses | conclusion | status |
|---|---|---|---|
| **I1** | c ∈ C(H_X), w_H(c) < ⌊d₀/\|G_AB\|⌋ (scalar weight) | — | hypothesis |
| **I2** | c's support; identification of unfolded sharpA/B^♯ columns with physical H_X columns | index sets I_A ⊆ [m_Aℓ_A], I_B ⊆ [m_Bℓ_B], 𝒥 = ℐ_A×[ℓ_B m_B] ∪ ℐ_B×[ℓ_A m_A], physical I; \|𝒥_μ\| = \|G_AB\|·\|I_μ\| ≤ \|G_AB\|·w_H(c) | arithmetic exact; **identification is an implicit hypothesis**: printed form DISPROVED (T25 B.2/B.3), corrected form supported, not proved for all admissible matrices (T26 F.1/F.2) |
| **I3** | w_H(c) < ⌊d₀/\|G_AB\|⌋ (⇒ at most d₀−1 columns), identification of I2 (a dependency would give a codeword of scalar weight < d₀, contradicting d₀) | dim C(sharpA[I_A]) = dim C(B^♯[I_B]) = 0 (full column rank) | exact given I2 |
| **I4** | sharpA[I_A], B^♯[I_B] over F_q[G_AB] (abelian), full column rank | Lemma 3.7 (rectangular version): dim LP = 0 ⇒ C(H_X[𝒥]) = C(H_Z[𝒥])^⊥ | valid for the **proof's own pair** (CSS by construction, Part B/D); gate fails if routed through the corrected physical reduction (CSS 0/43, T26) |
| **I5** | c[𝒥] ∈ C(H_X[𝒥]) "by construction" (needs I2 on the H_X side) | c[𝒥] ∈ C(H_Z[𝒥])^⊥ ⇒ zero-extend on [2m_Am_B]\I ⇒ c ∈ C(H_Z)^⊥ | **disputed**: bare implication false (T25 A.3); exact condition S ∩ K ≠ ∅ (T27 A.1); proved for the T23 recipe's c (T28 D.1); general case OPEN |
| **I6** | symmetric argument for C(H_Z) | no nontrivial logical below ⌊d₀/\|G_AB\|⌋ ⇒ D ≥ ⌊d₀/2⌋ | inherits I5 |

The bound's proof therefore rests on **two open obligations** (I2 identification,
I5 zero-extension for *every* low-weight codeword) plus a source inconsistency
(M3 below). Computational evidence (Parts E) satisfies every instance-level
obligation but cannot close I2/I5 in general (standing rule).

## Part B — Where Task 28 can be used (and where it cannot)

| scope | what T28 proves | what it does **not** prove |
|---|---|---|
| **(1) Task 23 special construction** | For the recipe's specific c (the MITM output): c = H_Z[0,:] exactly, supp(c) ⊆ I, y = e₀ ∈ S ∩ K ⇒ zero-extension **for that c** (T28 D.1; every numerical obligation re-verified here on 252/252, check E.5) | that *every* low-weight codeword of the family's C(H_X) extends — exotic weight-2 proportional pairs are possible in principle for special draws, and weight-3 vectors are not excluded (M4) |
| **(2) Arbitrary admissible Q₈ subgroup-algebra matrices** | nothing — T28's proof uses craft-specific structure (column 0 = δ_e, units ≠ 0, tgt ≠ 0, search order) | any statement without those hypotheses |
| **(3) Arbitrary low-weight physical codewords** | nothing — the recipe's c is one vector | I5's obligation for the bound, which quantifies over all c with w_H(c) < ⌊d₀/2⌋ |

So T28 discharges I5 **only for the construction's own c**, never for the
quantifier the theorem needs. The general theorem is not inferred from it.

## Part C — Audit of the reduced-pair step (three objects, kept separate)

**Why restricted CSS fails (Object 1, physical restrictions).** Def 2.10 gives
H_X H_Zᵀ = 0 for the *full* matrices (Prop 2.9). Column restriction to the
proof's low-weight I drops the outside-I contribution:
H_X[:,I] H_Z[:,I]ᵀ = −Σ_{columns ∉ I} (outer products) ≠ 0 in general
(T26 D.3). Measured here on all 252 instances: restricted CSS holds on
**0/252** (nnz e.g. 76, 68, 176 — matching T26's 0/43).

**Does the original proof use a different, CSS-compatible reduced pair?
YES (Object 3).** From the source (pages 12–13):

* sharpA[I_A] := (sharp a_{i,j})_{[m_Aℓ_A] × I_A}, B^♯[I_B] :=
  (b^♯_{i,j})_{[m_Bℓ_B] × I_B} — matrices **over F_q[G_AB]** (each
  F_q[G_AB]-coordinate is a block of size |G_AB|);
* H_X[𝒥] = [sharpA[I_A] ⊗ I_{m_B}, −I_{m_A} ⊗ B^♯[I_B]],
  H_Z[𝒥] = [I_{|I_A|} ⊗ B^♯[I_B]ᵀ, sharpA[I_A]ᵀ ⊗ I_{|I_B|}].

This is a Def 2.10-pattern pair over the **abelian** G_AB, hence **CSS by
construction** (Prop 2.9; numerically re-verified in Part B: rectangular LP
pairs over F_q[Z] are CSS on 40/40 trials) — no contradiction with Object 1's
failure, because Object 3 is a *different* pair.

**Relation to the physical matrices (derived, not assumed).**
*Printed identification:* DISPROVED — T25 B.2 (printed H_Z[𝒥] rowspace rank 2
vs physical 13/22, not invertibly related) and B.3 (shape mismatch: the
printed H_X[𝒥] dropped the ℓ_A/ℓ_B tensor factors). The shape arithmetic is
re-verified per instance here (check E.8, 252/252): the printed H_X[𝒥] column
count |I_A|m_B + m_A|I_B| is exactly half of what the printed H_Z[𝒥] requires,
|I_A|ℓ_B m_B + m_Aℓ_A|I_B| (ℓ = 2).
*Corrected identification:* the orbit-folded reduction (T26) satisfies
E ∘ R = id on 43/43 and is structural for arbitrary admissible matrices — but
its CSS ⇔ restricted CSS (T26 C.1), so it cannot be substituted for Object 3
either. **No silent substitution is made**: all verdicts below keep the physical
restrictions, the corrected reduction, and the proof's printed pair distinct.

**Source inconsistency (M3).** The proof's typeset *full* H_Z (minus, no
transposes) disagrees with Def 2.10's H_Z (plus, transposes) — catalogued by
T25 B.4 (c)/(d) and visible in the rendered page. The bound concerns the
Def 2.10 code, so the chain must be read against Def 2.10; as printed it is not
literally consistent.

## Part D — Lemma 3.7 and its rectangular extension

**Exact hypotheses of the original lemma (Lemma 3.7, [12, Lemma 16]):**
H abelian; A ∈ Mat_{m_A}(F_q[H]), B ∈ Mat_{m_B}(F_q[H]) **square**;
dim C(A) = dim C(B) = 0 ⇒ dim LP(A,B) = 0.

**Rectangular extension (T25 C.1–C.3, re-verified here Part B):** over a
field, Künneth gives k = h₁A·h₀B + h₀A·h₁B for the tensor complex; **squareness
is never used — the operative hypothesis is full column rank of the expanded
factors** (⇒ h₁ = 0 ⇒ k = 0). Numeric: CSS + k = 0 on 20/20 full-column-rank
trials; the identity k = h₁A·h₀B + h₀A·h₁B holds exactly on 20/20 random
rectangular pairs (with and without full rank).

**Do the Q₈ proof's matrices satisfy the hypotheses?**

| object | H abelian | square / full column rank | dim C = 0 | LP pair (CSS) | verdict |
|---|---|---|---|---|---|
| proof's own pair (sharpA[I_A], B^♯[I_B]) over F_q[G_AB] | ✓ (G_AB = Z) | rectangular; full column rank from [I3] given I2 | ✓ from [I3] | ✓ CSS by construction (Part B) | **applicable given I2** |
| corrected physical reduction (T26) | ✓ | ✓ sizes | ✓ | ✗ CSS fails (0/252 here) | **gate fails** — weakest extra condition: H_X[:,I] H_Z[:,I]ᵀ = 0 (frequency 0/252) |
| physical partial pair (H_X[:,I], H_Z[:,I]) | — | not of the form [A'⊗I, −I⊗B'] over any algebra (T25 C.5) | — | not an LP pair | **not applicable** — precise missing condition: an identification with the expansion of an LP pair over F_q[Z] with full-column-rank factors |

So the lemma (rectangular form) applies to the proof's *own* reduced pair —
but that pair does not identify with the physical restrictions as printed
(Part C), and the corrected identification is unproved in general (I2).

## Part E — Final theorem decisions

1. **Task 23 construction-specific zero-extension: PROVED** (T28 Theorem D.1;
   every numerical obligation of the derivation re-verified on 252/252 here,
   check E.5 — subject-verified as requested).
2. **Full Q₈ Theorem 3.8 distance bound (D ≥ ⌊d₀/2⌋): NEITHER PROVED NOR
   DISPROVED.** The chain fails at I2 (general identification: printed form
   disproved, corrected form unproved for all admissible matrices) and I5
   (zero-extension for every low-weight codeword: bare implication false —
   A.3 replayed here, check A.1 — exact condition S ∩ K ≠ ∅ unproved in
   general). The printed source also disagrees with Def 2.10 on H_Z (M3).
   No step is claimed beyond its evidence (standing rule).
3. **Narrower families now provable:**
   * *Membership/zero-extension for the recipe's specific c* in the Task 23
     family — PROVED (item 1).
   * *D ≥ 2 for the Task 23 craft family* — PROVED: no zero column of H_X
     (craft row 0 ≠ 0; verified 252/252), so no weight-1 codeword exists.
   * *D ≥ ⌊d₀/2⌋ for the family* — NOT established: would additionally need
     exclusion of exotic weight-2 proportional pairs for arbitrary draws and a
     no-weight-3 argument (M4).
   * *Instance-level certification* for all 252 tested examples — PROVED as
     facts about those instances (E.4–E.7), not as a theorem.
4. **Valid counterexample to the bound: NONE FOUND** (T25 E.2: 69 + 14 fresh,
   0; T27 D: 130 eligible candidates, 0; all 252 instances satisfy every
   instance-level obligation). Absence of a counterexample is evidence only —
   a counterexample would contradict the bound, so none is claimed to exist.

**Smallest missing mathematical statements (one per unresolved implication):**
* **M1 (for I2):** entrywise identification — for every admissible (A, B, I),
  the unfolded sharpA/B^♯ columns (corrected form) equal the physical columns
  of H_X, H_Z on I.
* **M2 (for I5):** S ∩ K ≠ ∅ whenever c ∈ C(H_X), supp(c) ⊆ I,
  w_H(c) < ⌊d₀/|G_AB|⌋ — for *all* such c (or an argument replacing the
  zero-extension step).
* **M3 (source):** reconciliation of the proof's printed full H_Z (minus, no
  transposes) with Def 2.10's H_Z — the chain must be stated against Def 2.10.
* **M4 (for a family-wide bound):** exclusion of exotic weight-2 proportional
  pairs and a no-weight-3 result for arbitrary admissible draws.

## Part F — Proof-dependency diagram

```
[I1] c ∈ C(H_X), w_H(c) < ⌊d₀/|G_AB|⌋                     (hypothesis)
  |
[I2] support → index sets I_A, I_B, 𝒥, I;  |𝒥_μ| = |G_AB|·|I_μ|
  |     IDENTIFICATION of unfolded sharpA/B^♯ columns = physical columns
  |                             *** GAP: printed DISPROVED (T25 B.2/B.3);
  |                                 corrected UNPROVED for all admissible
  |                                 (T26 F.2) — smallest missing: M1 ***
[I3] ≤ d₀−1 columns → full column rank → dim C = 0        (exact given I2)
  |
[I4] Lemma 3.7 (rectangular, abelian F_q[G_AB]) → dim LP = 0
  |     → C(H_X[𝒥]) = C(H_Z[𝒥])^⊥
  |     VALID for the proof's own pair (CSS by construction, Parts B/D);
  |     gate FAILS for the corrected physical reduction (CSS 0/252)
[I5] c[𝒥] ∈ C(H_X[𝒥]) → c[𝒥] ∈ C(H_Z[𝒥])^⊥ → zero-extend → c ∈ C(H_Z)^⊥
  |     *** GAP: bare implication FALSE (T25 A.3, replayed A.1 here);
  |         exact condition S ∩ K ≠ ∅ (T27 A.1); proved for the T23
  |         recipe's c (T28 D.1); general low-weight c OPEN — M2 ***
[I6] symmetric for C(H_Z) → no logical below ⌊d₀/|G_AB|⌋ → D ≥ ⌊d₀/2⌋
                                                       (inherits I5)
```

**Reproduction**

```bash
python3 -u verification/t29_bound_proof_audit.py \
    > /tmp/t29.log 2>&1        # 52/52 OK, 0 FAIL, exit 0, ~37 s
```

Seeds: A/B constants 2900 (Künneth trials); cohorts 2301 (13 T23),
2511–2515 (69 T25-fresh), 2601–2605 (30 T26-fresh, eligible 67),
2801–2810 (140 fresh). Dependencies: Python 3 + numpy; foundations loaded
from the audited T25 prefix. Log: `verification/t29_bound_proof_audit.log`
(219 lines).

**Deliverables checklist**
- [x] Proof-dependency diagram (Part F; also printed in the log).
- [x] Detailed mathematical report (this file; proofs separated from
      computational evidence throughout).
- [x] Executable checks for all previously established examples (252
      instances: 13 + 69 + 30 + 140; 52 checks).
- [x] Full log and reproducible seeds.
- [x] S26 appended to RESULTS_LOG (after all checks passed).