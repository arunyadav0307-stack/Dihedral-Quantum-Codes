# T26 — Construct the Corrected Reduced Q8 Matrix Pair

**Task:** Task 26 of the Q8 dihedral-quantum-codes program (continuation of
T21–T25).
**Artifacts:** `verification/t26_corrected_reduced_pair.py` (executable audit),
`verification/t26_corrected_reduced_pair.log` (310 lines, **19/19 OK, 0 FAIL**,
exit 0, ~11 s).
**Method:** exact arithmetic over F_5 throughout; physical matrices rebuilt from
Definition 2.10 by an independent code path (fresh dense L/R construction,
cross-checked entrywise against the audited t24 `my_def210`); instances replayed
from the audited seeds (T23 seed 2301 → the 13 examples; fresh seeds 2601–2605);
published formulas never modified; no manuscript text; no git operations.

---

## Part A — Exact physical reconstruction

**A.0 Conventions kept explicit** (Def 2.10, extracted text L959–996):

- L(a)[g,h] = a[g h⁻¹] (left regular), R(b)[g,h] = b[h⁻¹ g] (right regular);
- natural(A) = [L(aᵢⱼ)ᵀ] — **transpose on every left block**;
  B♯ = [R(bᵢⱼ)] — no transpose on right blocks;
- H_X = [natural(A) ⊗ I_{m_B}, **−** I_{m_A} ⊗ B♯] (minus on the B-block);
- H_Z = [I_{n_A} ⊗ B♯ᵀ, natural(A)ᵀ ⊗ I_{n_B}] — **no minus** (the Thm 3.8
  proof's H_Z prints a minus on its second block and drops the transpose on its
  first — the disagreement catalogued in T25 B.4(c,d) stands);
- entry formulas with every index written as (slot, group element):

```
HX[(i,s,g), (j,r,gp)] = [s==r] · a_ij[gp·g⁻¹]
HX[(i,s,g), (u,t,gp)] = −[i==u] · b_st[gp⁻¹·g]
HZ[(j,t,g), (j',r,gp)] = [j==j'] · b_rt[g⁻¹·gp]
HZ[(j,t,g), (u,t',gp)] = [t==t'] · a_uj[g·gp⁻¹]
```

- Q8 bookkeeping: G_A = ⟨i⟩, G_B = ⟨j⟩, G_AB = Z = {e, z} with z = −1,
  ℓ_A = ℓ_B = 2, |Z| = 2, ℓ_A·ℓ_B·|Z| = 8 = |G| (the Thm 3.8 hypothesis
  ℓ_A ℓ_B |G_AB| = 2n holds with 2n = 8).

**A.1 [INDEP]** An independent reconstruction (dense Lmat/Rmat first, then
δ-structured assembly — a different code path from t24's accumulation loops)
equals `my_def210` **entrywise on two instances, both matrices** (diffs 0).

**A.2 Restrictions to I.** For each of the 13 examples: H_X[:, I] has shape
(8 m_A m_B, |I|), H_Z[:, I] the same rows; the split satisfies the paper's
I-formula exactly:

| instance class | \|I\| | split \|I_A\|/\|I_B\| | formula \|IA\|ℓ_B m_B\|Z\| / \|IB\|ℓ_A m_A\|Z\| |
|---|---|---|---|
| (1,3) | 16 | 12 / 4 | 12 / 4 ✓ |
| (3,1) | 16 | 4 / 12 | 4 / 12 ✓ |
| (3,3) | 24 | 12 / 12 | 12 / 12 ✓ |
| (3,2),(2,3) | 20 | 8 / 12 | 8 / 12 ✓ |

(all 13 verified, log A.2.)

**A.3** The index set I is **z-stable**: columns close under g ↦ gz on all 13
(the ABH coordinates satisfy pa(gz) = pa(g), qa(gz) = qa(g), h(gz) = 1 − h(g),
and build_I tests only pa/qa — verified numerically).

---

## Part B — The corrected reduced pair

**B.0 The intersection group, explicitly.** Z = {e, z}, z central of order 2;
F_q[Z] ≅ F_q × F_q via (1 ± z)/2 (q = 5 odd). An F_q[Z]-element α + βz is
represented by the regular block ρ(α+βz) = [[α, β],[β, α]]. The row/col group
coordinate decomposes g ↔ (pa ∈ [ℓ_A], qa ∈ [ℓ_B], h ∈ Z) (2·2·2 = 8).

**B.1 Exact coordinate maps.** Every layout of my_def210 puts the group
coordinate in the low bits (`slot*8 + gi`): H_X row (i,s,g), H_Z row (j,t,g),
column halves (j,r,g) and (u,t,g). The central z acts by right multiplication
g ↦ gz on **all** of them — a fixed-point-free involution (z ≠ e). The reduced
matrix is:

- rows = row orbits {(·,·,g), (·,·,gz)}, cols = column orbits (|I|/2 of them);
- entry on (row orbit, col orbit) = α + βz with
  **α = H[r₀, c₀], β = H[r₀, c₀·z]** (h = 0 representatives r₀, c₀);
- expansion E: E(M)[(r₀,h_r),(c₀,h_c)] = α if h_r = h_c, else β
  (entrywise ρ on orbit coordinates). The maps are the *same* for H_X and H_Z.

**B.2 Well-definedness for arbitrary admissible matrices (structural proof).**
Every Def 2.10 entry is a coefficient of A or B at a *product of the two group
coordinates*: a_ij[g′g⁻¹], b_st[g⁻¹g′], b_rt[g⁻¹g′], a_uj[g g′⁻¹] (A.0). Replacing
(g, g′) by (gz, g′z) multiplies each such product by z on both sides; z central
⇒ entries unchanged. Hence both restrictions are invariant under the
simultaneous flip, the orbit representatives define an F_q[Z]-valued matrix,
and E ∘ R = identity. The argument uses only: z central, |Z| = 2, and the entry
formulas — **it holds for every admissible subgroup-algebra matrix**, not just
the tested ones (numerically re-verified on all 43 instances: B.1/B.2/B.5/B.6).

**B.3/B.5** Reduced sizes are exactly half the physical sizes (all 13), and the
reduction is representative-independent (using the h = 1 representatives gives
the same F_q[Z] matrix — all 13).

**B.4 The Def 2.10 size system over F_q[Z].** If the reduced pair were
LP(A^red, B^red) over F_q[Z], the entry counts would satisfy

```
m_A'·m_B' = R   (rows),   n_A'·m_B' = C_A   (A-block cols),   m_A'·n_B' = C_B
```

with (R, C_A, C_B) = (12, 6, 2) on (1,3) etc. The solver returns only exact
solutions — e.g. **(m_A', n_A', m_B', n_B') = (2, 1, 6, 1)** on (1,3),
(6,1,2,1) on (3,1), (6,1,6,1) on (3,3): *sizes alone are satisfiable*. The
decisive test is therefore structural/CSS (Part C).

**B.6** The reduced pair (H_X^red, H_Z^red) exists with E(R(H)) = H on **every**
tested admissible instance (13 + 30 fresh).

---

## Part C — CSS compatibility

**C.1 Expansion is a \*-homomorphism.** ρ: F_q[Z] → Mat₂(F_q) is an algebra
homomorphism (z² = 1) and symmetric (ρ(x)ᵀ = ρ(x)); entrywise on orbit
coordinates this gives **E(M Nᵀ) = E(M) E(N)ᵀ** for compatible matrices with
the same column identification — verified on 20 random exact trials over F_5.
**Consequence:** for the same orbit maps,

> H_X^red (H_Z^red)ᵀ = 0 ⟺ H_X[:,I] H_Z[:,I]ᵀ = 0.

Reduced CSS and physical restricted CSS are *equivalent* — no choice of
representatives can change the verdict.

**C.2 Physical relation.** H_X H_Zᵀ = 0 (full, Prop 2.9) but
**H_X[:,I] H_Z[:,I]ᵀ ≠ 0 on 13/13 T23 instances** (e.g. 76 nonzero of 576 on
X-(1,3)#0) and on all 30 fresh instances (E.3: the CSS condition holds on
**0/43** analyzed instances).

**C.3** The identity E(H_X^red (H_Z^red)ᵀ) = H_X[:,I] H_Z[:,I]ᵀ holds exactly
on all 13 (and all fresh): css_red = css_phys/2 entry-counts (76→38, 164→82,
…), so the reduced product is nonzero wherever the physical one is.

**C.4 Verdict:** the corrected reduced pair is **not CSS**, hence **not an LP
pair over F_q[Z]** — every LP pair is a well-defined CSS code (Def 2.10 +
Prop 2.9). Root cause: Def 2.10 gives orthogonality for the full matrices only;
column restriction to the low-weight I of the Thm 3.8 proof breaks it (T20,
reproduced here).

**C.5 Independent transformations.** A *common* invertible row or column
transform preserves CSS (T X Zᵀ Tᵀ = 0 ⇔ X Zᵀ = 0); *independent* column
transforms do not: full pair H_X H_Zᵀ = 0, but after a random column
permutation of H_Z only, H_X (H_Z V)ᵀ has **301 nonzero entries (of 576)**
(log C.5). Therefore no re-indexing that uses different column maps for the two
matrices can transfer CSS — matching the task's warning.

---

## Part D — Rectangular Lemma 3.7

**D.1** Z = {e,z} is abelian and z is central in Q8 (exact group tables) — the
lemma's commutativity hypothesis and B.2's structural argument both check out.

**D.2 Hypotheses and gate** (task: apply only after establishing an admissible
LP pair over F_q[Z]):

| hypothesis | status |
|---|---|
| (i) H = Z abelian | **VERIFIED** (D.1) |
| (ii) pair = LP(A^red, B^red), square A^red, B^red over F_q[Z] | **DISPROVED** — every LP pair is CSS (Prop 2.9), but H_X^red (H_Z^red)ᵀ ≠ 0 (C.4) |
| (iii) dim C(A^red) = dim C(B^red) = 0 | **not instantiable** — no such A^red, B^red exist (by (ii)) |

**The lemma is NOT applied to the corrected pair.**

**D.3 Precise obstruction.** H_X[:,I] H_Z[:,I]ᵀ = −Σ (outer products of the
columns outside I), nonzero for the low-weight I of the proof; by C.1 every
reduced representative obtained from the two restrictions inherits the failure,
and by C.5 no independent transformation can repair it while keeping the
identification. (The reduction itself is exact — F.1/F.2 — only the *pairing*
fails.)

**D.4 Weakest additional condition.** Everything else in the chain is automatic
for arbitrary admissible matrices: z-stability of I, flip-invariance,
well-defined F_q[Z]-reduction (B.1–B.6), size system (B.4, satisfiable on all
tested instances), and CSS-equivalence reduced ⇔ physical (C.1). Hence the
weakest condition under which the corrected pair becomes an admissible LP
candidate over F_q[Z] is exactly the **restricted CSS condition**

> H_X[:,I] H_Z[:,I]ᵀ = 0,

measured frequency in the sample: **0/43** (never holds for the low-weight I's
tested). Alternative route: use the proof's own reduced pair (CSS by
construction; Lemma 3.7 applies to it in the T24 sense) — but it does not
identify with the physical restrictions (T25 B.2), so Thm 3.8's zero-extension
step remains a separate obligation governed by T25 A.1's affine-intersection
condition.

---

## Part E — Test cases

**E.1 Continuity:** the T25 corrected-HX candidate reproduces H_X[:,I]
entrywise on both T25 examples (X-(1,3)#0, X-(3,3)#2) — diffs 0.

**E.2 Fresh sample:** seeds 2601–2605, both craft kinds → **67 eligible
instances, 30 analyzed** (≥ 20 required); every analyzed row passes flip,
roundtrip, representative-freedom, product identity and size-solver exactness.

**Sample table (representative rows; full table in the log):**

| instance | \|I\| | split | r(H_X[:,I]) | r(H_Z[:,I]) | reduced (both) | css_phys | css_red | lp solution |
|---|---|---|---|---|---|---|---|---|
| X-(1,3)#0 | 16 | 12/4 | 14 | 13 | (12,8) | 76 | 38 | (2,1,6,1) |
| X-(3,1)#1 | 16 | 4/12 | 14 | 14 | (12,8) | 68 | 34 | (6,1,2,1) |
| X-(3,3)#2 | 24 | 12/12 | 22 | 22 | (36,12) | 176 | 88 | (6,1,6,1) |
| F1(1,3)#s2601 | 16 | 4/12 | 14 | 13 | (12,8) | 84 | 42 | (2,1,6,1) |
| F1(3,3)#s2601 | 24 | 12/12 | 22 | 21 | (36,12) | 164 | 82 | (6,1,6,1) |

**E.3** Restricted CSS = 0 on **0/43** analyzed instances (13 T23 + 30 fresh);
the structural correspondence (flip + roundtrip + product identity) holds on
**43/43**.

---

## Part F — Final verdicts

1. **Corrected reduced H_X: PROVED** (as a reduction). H_X^red = R(H_X[:,I])
   satisfies E(H_X^red) = H_X[:,I] exactly — structurally for arbitrary
   admissible subgroup-algebra matrices (B.2) and numerically on 43/43
   instances. (Its LP-treatment is separate — see 3.)

2. **Corrected reduced H_Z: PROVED** (as a reduction), constructed
   **independently of the T25 H_X candidate** (task requirement): the same
   orbit folding applied to H_Z[:,I] with the same coordinate maps;
   E(H_Z^red) = H_Z[:,I] exactly on 43/43. Not derived from the H_X candidate.

3. **Pairwise CSS compatibility: DISPROVED** (as a general property of the
   corrected pair; universality beyond the sample not claimed).
   H_X[:,I] H_Z[:,I]ᵀ ≠ 0 on 13/13 + 30/30 fresh, hence — by the
   \*-homomorphism C.1, verified as an exact identity — H_X^red (H_Z^red)ᵀ ≠ 0
   as well. Therefore the corrected pair is **not an LP pair over F_q[Z]**
   (Prop 2.9), and no representative choice or common transformation can change
   this (C.1/C.5). Root cause: Def 2.10 orthogonality holds for the full
   matrices only; restriction to the proof's low-weight I breaks it.

4. **Rectangular Lemma 3.7 applicability: NOT ESTABLISHED (blocked, not
   disproved as a statement).** The lemma itself is fine over abelian F_q[Z]
   (T24/T25); its gate fails by (3). **Weakest additional condition:**
   H_X[:,I] H_Z[:,I]ᵀ = 0 (with the B.4 size system, otherwise automatic);
   frequency in sample 0/43. Alternative: the proof's reduced pair (CSS by
   construction) + T25 A.1's affine condition for zero-extension.

5. **Consequence for the Q8 distance bound D ≥ ⌊d₀/|G_AB|⌋: NEITHER PROVED
   NOR DISPROVED.** The reduction machinery is exact, but the chain to the
   bound needs either the restricted CSS condition (4) or the disputed
   zero-extension step (T25 A.1); finite computation cannot settle it
   (standing rule).

---

## Reproduction

```bash
python3 -u verification/t26_corrected_reduced_pair.py \
    > /tmp/t26.log 2>&1        # 19/19 OK, 0 FAIL, exit 0, ~11 s
```

Dependencies: Python 3 + numpy; all foundations loaded by AST from the audited
t25 prefix (t17/t20/t22/t23/t24) plus t25's B.6 helpers. Log:
`verification/t26_corrected_reduced_pair.log` (310 lines).
