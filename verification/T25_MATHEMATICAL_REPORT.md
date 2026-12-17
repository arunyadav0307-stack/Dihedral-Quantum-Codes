# T25 — Physical-to-Reduced Identification and Zero-Extension Proof Audit

**Task:** Task 25 of the Q8 dihedral-quantum-codes program (continuation of T21–T24).
**Artifacts:** `verification/t25_zero_extension_audit.py` (full executable audit),
`verification/t25_zero_extension_audit.log` (283 lines, **17/17 OK, 0 FAIL**, exit 0).
**Method:** independent reconstruction from the paper's Def 2.10 / Thm 3.8 (extracted
text L959–996, L1465–1560), own exact arithmetic (F_5 everywhere), AST-extracted
helpers only from audited scripts (t17 prefix, t20, t22, t23, t24 — replayed with
[REPLAY]/[INDEP] tags in the log). Published formulas are evaluated literally and
never modified.

---

## Part A — Zero-extension: does stmt2 ⟹ stmt3?

**Statements** (physical, H_Z with N = 8(n_A m_B + m_A n_B) columns):

- stmt1: c ∈ ker H_X;
- stmt2: c[I] ∈ rowspace(H_Z[:, I]) — restricted membership;
- stmt3: c ∈ rowspace(H_Z) — full membership.

**A.1 — Exact necessary-and-sufficient condition (fixed H_Z, I, c), in terms of the
representing coefficients.** Let
S := { y ∈ F^r : H_Z[:, I]ᵀ y = c[I] } (affine: nonempty iff stmt2),
K := ker(H_Z[:, Iᶜ]ᵀ) ⊆ F^r, and H_Zᵀ y = zero-extension of the row combination
yᵀ H_Z[:, I]. Then:

> stmt3 holds **with some representing coefficient vector from S** ⟺ S ∩ K ≠ ∅.

*Proof:* y generates c by a full combination iff yᵀ H_Z = c; since yᵀ H_Z[:, I] = c[I]
is forced by S, this is equivalent to yᵀ H_Z[:, Iᶜ] = 0, i.e. y ∈ K. ∎

Equivalently: for one fixed y₀ ∈ S, the set of leaking values is a coset of
K's image; a certificate extends iff y₀ᵀ H_Z[:, Iᶜ] already lies in
{ yᵀ H_Z[:, Iᶜ] : y ∈ K } (the check D.4 verifies the positive case). This is an
**exact linear-algebra condition**, not an implication from support alone.

**A.3 — Exact counterexample to the unrestricted general implication.**
H_Z = [1 1] ∈ F_5^{1×2}, I = {0}, c = (1, 0):
- supp(c) = {0} ⊆ I ✓ (so the paper's T21-E4 vector identity "c obtained from
  c[I] by extending with zeroes" holds);
- stmt2: c[I] = (1) = 1 · H_Z[:, {0}] ✓ (rank 1 = rank 1);
- stmt3: rowspace(H_Z) = {(t, t)}, and c = (1, 0) ∉ it (rank 1 vs rank 2 of the
  stacked matrix) ✗.
So **stmt2 + supp(c) ⊆ I does NOT imply stmt3** in general. Checked in the log
(A.3, `stmt2=True stmt3=False ranks 1/2`).

**A.4 — Status of T24's stmt2 ⇒ stmt3 claim.** The T24 source statement was located
verbatim in the log (A.4): its argument is "zero-extension of c[I] equals c, hence
stmt2 implies stmt3: extend a certificate by zeros". This conflates two different
extensions:
1. the **vector identity** c = zero-ext(c[I]) — TRUE whenever supp(c) ⊆ I
   (T21 E4; also the paper's own Thm 3.8 proof wording, L1510ff);
2. the **coefficient certificate** y — a rowspace representative with
   yᵀ H_Z[:, I] = c[I]; the full combination yᵀ H_Z then agrees with c on I but
   need **not** vanish off I (A.3: the unique y = (1) generates (1, 1), leaking 1
   into column 1).

**Verdict: T24's general implication is DISPROVED as an argument.** Its
instance-level conclusions (stmt3 on the 13) are unaffected — they were checked by
independent full-system solves and are re-verified in Part D — but the *step* cannot
be used as an unchecked proof obligation.

**A.5 — Additional structural conditions.**
- *Sufficient:* H_Z[:, Iᶜ] = 0 (every row supported inside I). Then every y ∈ S
  extends automatically. **Fails in the audited setting**: on all 13 instances
  rank H_Z > rank H_Z[:, I] and H_Z[:, Iᶜ] ≠ 0 (log D.5, `False`).
- *Necessary (vacuous in the interesting case):* if H_Z[:, I] = 0 then stmt2 forces
  c[I] = 0.
- *What actually holds on the audited instances:* the affine intersection S ∩ K ≠ ∅
  (A.1), verified constructively in Part D — where, remarkably, the **canonical**
  restricted representative already has zero leakage.

---

## Part B — Physical H_Z[:, I] vs the printed reduced H_Z[I] (Thm 3.8)

Conventions: G = Q8, G_AB = Z = {1, z}, ℓ_A = ℓ_B = [G_AB : G_AB] = 2,
|G_AB| = 2; ABH map g ↔ (pa, qa, h) with h ∈ {e, z}; expansion index
(k, h) ↦ g_k·z^h (bijective, checked B.1 on both instances). Reduced matrices as
printed (Thm 3.8, L1487ff), evaluated **literally** (log Part B header prints the
evaluated entries, e.g. printed HX[I] entry = a[1] = [1, 0, 0, 0] at row (pa = 0,
h = e)).

**B.0** All 14 instances rebuilt from seed 2301; exactly 13 eligible (d₀ finite,
w_H(c) < ⌊d₀/2⌋, in-regime) — matches T23/T24.

**B.2 — Row spaces are genuinely different (not equal, not invertibly related).**

| instance | printed HZ[I] shape | its rank | physical rank H_Z[:, I] | rowspaces equal? |
|---|---|---|---|---|
| X-(1,3)#0 | (2, 16) over F_q — 2 rows | 2 | 13 | no |
| X-(3,3)#2 | (2, 24) over F_q — 2 rows | 2 | 22 | no |

(The printed rowspace lives in a *smaller* ambient space — |I|/|G_AB| columns over
F_q[Z] vs |I| over F_q — and even after the expansion identification its rank 2 is
strictly below the physical rank 13/22.)

**B.3 — The printed pair is not CSS-consistent as written.** Printed HX[I] column
count = |I_A| m_B + m_A |I_B| = 4 over F_q[Z] (8 expanded) while the paper's own
I-formula and the printed HZ[I] require |I_A| ℓ_B m_B + m_A ℓ_A |I_B| = 8 (16
expanded). Over F_q: HX cols 8 vs HZ cols 16 on (1,3); 8 vs 24 on (3,3) —
H_X[:, I] H_Z[:, I]ᵀ is not even shape-defined, so H_X[:, I] ker-form and
rowspace(H_Z[:, I]) do not coexist in the printed pair.

**B.4 — Inventory of missing factors (formulas NOT modified):**
(a) **ℓ/tensor factors:** the proof's full HX carries (♮A ⊗ I_{ℓ_B}) ⊗ I_{m_B} and
−I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♮); the printed *restricted* HX[I] dropped the ℓ_B / ℓ_A
tensor factors → column mismatch of B.3.
(b) **Row structure:** printed HZ[I] rows = |I_A||I_B| = 1 (F_q[Z]) / 2 (expanded)
vs physical rank 13–22; the full HZ's row index
(I_{n_A} ⊗ (I_{ℓ_A} ⊗ B♮), (♮A)ᵀ ⊗ I_{n_B}) was replaced by a size-|I| index —
all row-side ℓ/m factors missing.
(c) **Sign:** the proof's full HZ prints a minus on its second block; Def 2.10's H_Z
and the printed HZ[I] have none — proof and printed/Def forms disagree.
(d) **Transpose:** printed HZ[I] first block uses (B♮)ᵀ (consistent with Def 2.10);
the proof's full HZ first block uses B♮ untransposed — disagreement.
(e) **ℓ_A = ℓ_B = 2 reconciles the arithmetic once (a) is restored:**
|I_A| ℓ_B m_B + m_A ℓ_A |I_B| = 8 = printed HZ[I] columns over F_q[Z] (16
expanded) — but rows then need the full-HZ row count |G|/|G_AB| · n_A m_B = 12
over F_q[Z] on (1,3), not 1.

**B.5 — Z-stability (structural prerequisite).** All Def 2.10 entries are
coefficients at products g_p g⁻¹; z is central, so (row, col) diagonal shifts by z
leave entries invariant, and the ABH cosets pa, qa ignore the h-coordinate.
Numerically the physical row space of H_Z[:, I] is closed under the induced column
permutation on 4/4 tested instances (rank unchanged after stacking P_z).

**B.6 — Candidate corrected reduced HX[I] (explicitly a candidate, not the
published formula).** Rows in physical HX order (i, s, g); columns = physical I;
A-part = [s = r]·δ(qa(g), qa(g_p))·(expansion of ♮A at ((i, pa(g)), (j, pa(g_p))))
on the (h, h_p) coordinate; B-part = −[i = u]·δ(pa(g), pa(g_p))·(expansion of B♮ …)
— i.e. exactly the tensor structure with the ℓ-factors restored and the free
h-index kept. **Entrywise identity with the physical H_X[:, I] holds on both
tested instances** (diffs = 0: (24×16) on X-(1,3)#0 and (72×24) on X-(3,3)#2,
log B.6). So an identification *exists at the HX level* for these instances — but
it is a corrected object, not the printed one.

**B.7 — Conclusion of Part B.** Because rowspace(H_Z[:, I]) is an F_q[Z]-submodule
(B.5), the expansion isomorphism F_q[Z]^{|I|/2} → F^{|I|} carries it onto the row
space of *some* matrix over F_q[Z]: a reduced representative exists and is related
to the physical row space by an invertible transformation (the expansion iso).
- **printed physical-to-reduced identification: DISPROVED** (B.2: wrong size,
  rank 2 ≪ 13/22; B.3: CSS fails as printed);
- **existence of a corrected reduced form: SUPPORTED** (B.5 + B.6; not claimed as
  a theorem of the paper and not substituted for the published formula);
- the zero-extension step of Thm 3.8 remains subject to A.1 regardless.

---

## Part C — Rectangular Lemma 3.7 (independent reproduction)

**C.1/C.2 — What the proof needs.** Over the coefficient algebra R (the reduced
step uses R = F_q[G_AB]; the physical level uses F_q[Q8]): complexes
C_A: 0 → F^{n_A·d} −^{A_exp}→ F^{m_A·d} → 0 and likewise C_B. Künneth over a
field gives H_1(C_A ⊗ C_B) = H_1(C_A)⊗H_0(C_B) ⊕ H_0(C_A)⊗H_1(C_B) (Tor terms
vanish over a field). If A_exp, B_exp have full column rank, then
h_1(C_A) = h_1(C_B) = 0 (kernel trivial) and h_0 = coker, so H_1 = 0: k = 0.
Squareness of the factors is not used — only full column rank.

**C.3 — Exact verification.** 40 random rectangular pairs over F_q[Z]
(expanded to F_5): k (computed as dim ker H_X − rank H_Z on the expanded tensor
complex) equals h_1A·h_0B + h_0A·h_1B **exactly on 40/40** (log C.3). CSS of the
tensor pair holds identically (kron commutation).

**C.4 — F_q[Z] vs F_q[Q8]; why semisimplicity/commutativity are or aren't
sufficient.** The reduced Lemma 3.7 application lives over F_q[G_AB] with
G_AB = Z abelian (F_q[Z] ≅ F_q × F_q) — **not** F_q[Q8]. Semisimplicity alone is
NOT sufficient: by Maschke, F_q[Q8] is also semisimple (q odd, q ∤ 8), yet the
lemma needs (i) **commutativity** so that left and right naturals agree (L = R)
and the factor complexes tensor to the printed LP complex with its ± signs, and
(ii) the abelian hypothesis of Lemma 3.7 itself. T16 A5 showed the *full* physical
H_X/H_Z equal the tensor differentials over F_q[Q8] entrywise and T16 A6 got k = 0
on full-column-rank trials; the field-Künneth step is base-field independent, so
the full complex behaves.

**C.5 — Physical partial matrices: hypotheses NOT satisfied.**
H_X[:, I] is a column subset of a tensor product and is not itself of the form
[A' ⊗ I, −I ⊗ B'] for any factors — so Lemma 3.7 does not apply to the partial
pair over any algebra. **Minimal additional hypothesis:** an *identification* —
after the exact row/column maps of Part B, the physical partial pair must equal
the expansion of an LP(A', B') pair over F_q[Z] with A', B' full column rank.
B.6 establishes the HX half on two instances; B.5/B.7 the prerequisite; Part E
asks whether it holds for all admissible matrices.

---

## Part D — All 13 verified examples (log Part D table)

For each instance: rank H_Z[:, I], rank of its transpose, rank of full H_Z,
restricted coefficients, full combination, leakage outside I, and whether another
coefficient vector removes it.

| # | instance | r(H_Z[:,I]) | r(H_Z) | stmt2 | stmt3 | canonical leak | adjusted leak |
|---|---|---|---|---|---|---|---|
| 1 | X-(1,3)#0 | 13 | 24 | ✓ | ✓ | 0 | 0 |
| 2 | X-(3,1)#1 | 14 | 24 | ✓ | ✓ | 0 | 0 |
| 3 | X-(3,3)#2 | 22 | 72 | ✓ | ✓ | 0 | 0 |
| 4 | X-(3,2)#3 | 17 | 48 | ✓ | ✓ | 0 | 0 |
| 5 | X-(2,3)#4 | 18 | 48 | ✓ | ✓ | 0 | 0 |
| 6 | X-(1,3)#5 | 14 | 24 | ✓ | ✓ | 0 | 0 |
| 7 | X-(3,1)#6 | 14 | 24 | ✓ | ✓ | 0 | 0 |
| 8 | X-(3,3)#7 | 22 | 72 | ✓ | ✓ | 0 | 0 |
| 9 | X-(3,2)#8 | 18 | 48 | ✓ | ✓ | 0 | 0 |
| 10 | X-(2,3)#9 | 18 | 48 | ✓ | ✓ | 0 | 0 |
| 11 | Y-(1,3)#0 | 13 | 24 | ✓ | ✓ | 0 | 0 |
| 12 | Y-(3,1)#1 | 14 | 24 | ✓ | ✓ | 0 | 0 |
| 13 | Y-(3,3)#2 | 22 | 72 | ✓ | ✓ | 0 | 0 |

Separate conclusions (log D.6):
1. **restricted membership:** TRUE 13/13 (explicit coefficients y₀);
2. **full membership:** TRUE 13/13 — and on all 13 the canonical restricted y₀
   already equals the unique full-system solution (leak = 0), so the full row
   combination of the canonical coefficients has *no* outside-I entries;
3. **valid zero-extension:** the vector identity c = zero-ext(c[I]) holds 13/13
   (supp(c) ⊆ I), and the canonical certificate extends on these instances
   (leak = 0). **Instance-level fact only** — A.3 shows the general implication
   fails, so this step may not be used as an unchecked proof obligation.

Also: the trivial structural condition H_Z[:, Iᶜ] = 0 is FALSE on all 13 (D.5);
the ranks r(H_Z[:, I]) = r((H_Z[:, I])ᵀ) are the expected transpose equality.

---

## Part E — Structural theorem? Counterexample search?

**E.1 — Structural theorem status.** No general identification theorem follows
from the audited material: the printed reduced pair is disproved (B.2/B.3), the
corrected candidate is verified only on two instances (B.6), and the Z-stability
prerequisite (B.5) is necessary but not sufficient for an entrywise
identification. Establishing physical-to-reduced identification for *all*
admissible Q8 subgroup-algebra matrices would additionally require proving that
the corrected candidate (B.6) reproduces H_Z[:, I] row-by-row for every admissible
(A, B, I) — not shown.

**E.2 — Counterexample search (fresh crafts, seeds 2511–2515).** 69 fresh
eligible instances (m ∈ {2,3,4}, in-regime, scalar w_H(c) < ⌊d₀/2⌋):
- stmt2-true / stmt3-false: **0**;
- stmt2 false or stmt3 false (membership failures): **0**.

**E.3 — Verdict: no genuine counterexample found** (with the 13 audited + 14 T22
class-2 instances, the membership conclusion holds on every sampled in-regime
instance). **Absence of a counterexample is not a proof**: the distance-bound
question stays UNRESOLVED (standing rule — no claim about D ≥ ⌊d₀/2⌋ either way).

---

## Part F — Separated final verdicts

**F.1 Zero-extension implication (stmt2 ⇒ stmt3 given supp(c) ⊆ I):**
**DISPROVED as a general implication** (exact counterexample A.3). The exact
condition is the affine intersection S ∩ K ≠ ∅ (A.1). On the 13 instances stmt3
holds and the canonical certificate even extends with zero leakage (D.3) —
instance-level fact only.

**F.2 Physical-to-reduced identification:**
(a) *printed identification:* **DISPROVED** — wrong size, rowspace rank 2 ≪
13–22 (B.2), CSS fails as printed (B.3), missing ℓ-factors and row factors
catalogued (B.4); sign/transpose disagreements between proof and Def 2.10 (c,d).
(b) *existence of a corrected identification:* **SUPPORTED, not proved in
general** — Z-stability (B.5) + entrywise HX identity on two instances (B.6) +
expansion-iso argument (B.7); open for all admissible matrices (E.1).

**F.3 Rectangular Lemma 3.7:** the lemma **holds as a statement** over the
field (C.1–C.3: Künneth, k = h₁A h₀B + h₀A h₁B exact on 40/40; squareness
unused; full column rank is the operative hypothesis). Applicability to the
*physical* Q8 matrices: **NOT established** — the partial pair is not an LP pair
(C.5); the reduced step lives over F_q[G_AB], not F_q[Q8] (C.4).

**F.4 Applicability to physical Q8 matrices:** requires the missing
identification (F.2b); with it, the corrected reduced pair would inherit F.1's
obligation (A.1) for the zero-extension step.

**F.5 Status of the Q8 distance bound:** **NEITHER proved NOR disproved**
(finite evidence in D/E is insufficient; standing rule).

---

## Reproduction

```bash
python3 -u verification/t25_zero_extension_audit.py \
    > /tmp/t25.log 2>&1        # 17/17 OK, 0 FAIL, exit 0, ~11 s
```

Dependencies: Python 3 + numpy only; all constants derived in-script (Q8 group
tables, ABH map, Def 2.10 constructors, t17/t20/t22/t23/t24 code extracted by
AST with whitelists). Log: `verification/t25_zero_extension_audit.log` (283 lines).
