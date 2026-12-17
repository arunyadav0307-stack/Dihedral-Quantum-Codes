# T30 Part A — Source-level formula transcription (Def 2.10 vs Prop 2.9)

Source: `Di heral.pdf` (arXiv:2310.15092v3), unmodified.
Confirmation method: pymupdf render (150 dpi full pages `verification/src_p5.png`,
`verification/src_p6.png`; 300 dpi anchored bands `verification/band_p5_prop29.png`,
`verification/band_p6_def210.png`, located via `page.search_for`) + PDF text layer
(`page.get_text(clip=...)`) — both agree glyph-for-glyph. No OCR used as primary.

Glyph conventions as printed: transpose = `⊤` (renders as T-superscript); the
natural-sign glyph `♮` is printed as a **prefix** on A (`♮A`) and as a **suffix**
on B (`B♮`) — placement varies, glyph is the same, meaning unambiguous.

---

## 1. Proposition 2.9 — page 5 (verified on `band_p5_prop29.png`)

> **Proposition 2.9.** Let A ∈ Mat_{m_A×n_A}(F_q[G]), B ∈ Mat_{m_B×n_B}(F_q[G]) and define
>
>     ♮A := [L(a_ij)^⊤]_{1≤i≤m_A,1≤j≤n_A} ∈ Mat_{m_A×n_A}(F_q^{|G|×|G|}),
>     B♮ := [R(b_ij)]_{1≤i≤m_B,1≤j≤n_B}   ∈ Mat_{m_B×n_B}(F_q^{|G|×|G|}).
>
> Moreover we form block matrices³
>
>     H_X^♮ := [ ♮A ⊗ I_{m_B},  −I_{m_A} ⊗ B♮ ],        (2.5)
>     H_Z^♮ := [ I_{n_A} ⊗ B♮^⊤,  ♮A^⊤ ⊗ I_{n_B} ].
>
> Then we have
>
>     H_X^♮ (H_Z^♮)^⊤ = 0.

- Footnote 3 (page 5): "[A, B] denotes the m × (n_A + n_B) block matrix by placing B
  to the right of A."
- Proof starts page 5 ("Proof. We obtain H_X^♮(H_Z^♮)^⊤ = (♮A⊗I_{m_B})(I_{n_A}⊗B♮^⊤)
  + (−I_{m_A}⊗B♮)(♮A^⊤⊗I_{n_B}) = ...", block-matrix displays), ends on page 6 top:
  "where the last equality follows from Proposition 2.4, using that ♮a_ij = L(a_{i,j})^⊤,
  b♮_ij = R(b_{i,j}). □"
- Kron convention used: Definition 2.8 (page 5): A ⊗ B = [a_ij B] (scalar-times-block).

### Dimensions as printed (Prop 2.9)
| Object | Printed type | Total size (arithmetic) |
|---|---|---|
| A | Mat_{m_A×n_A}(F_q[G]) | m_A×n_A over F_q[G] |
| B | Mat_{m_B×n_B}(F_q[G]) | m_B×n_B over F_q[G] |
| ♮A | Mat_{m_A×n_A}(F_q^{\|G\|×\|G\|}) | (m_A\|G\|)×(n_A\|G\|) |
| B♮ | Mat_{m_B×n_B}(F_q^{\|G\|×\|G\|}) | (m_B\|G\|)×(n_B\|G\|) |
| H_X^♮ | — | rows m_A m_B \|G\|; cols (n_A m_B + m_A n_B)\|G\| |
| H_Z^♮ | — | rows n_A n_B \|G\|; cols (n_A m_B + m_A n_B)\|G\| |

Tensor factors in (2.5): I_{m_B} (size m_B), I_{m_A} (size m_A), I_{n_A} (size n_A),
I_{n_B} (size n_B). Signs: minus only on the second block of H_X; H_Z has NO sign
(both blocks added). Transposes: on L(a_ij) inside ♮A; on B♮ and ♮A in H_Z only;
H_X carries no transpose on its blocks.

---

## 2. Definition 2.10 — page 6 (verified on `band_p6_def210.png`)

> **Definition 2.10.** (Lifted Product Construction, see [14]) Let A ∈ Mat_{m_A×n_A}(F_q[G])
> and B ∈ Mat_{m_B×n_B}(F_q[G]), and define matrices over F_q by
>
>     H_X^♮ = [ ♮A ⊗ I_{m_B},  −I_{m_A} ⊗ B♮ ],
>     H_Z^♮ = [ I_{n_A} ⊗ (B♮)^⊤,  (♮A)^⊤ ⊗ I_{n_B} ],
>
> where ♮A := [L(a_ij)^⊤]_{1≤i≤m_A,1≤j≤n_A} and B♮ := [R(b_ij)]_{1≤i≤m_B,1≤j≤n_B}
> are the matrices where each entry a_ij of A (respectively b_ij of B) is replaced by
> its left, respectively right regular matrix representation. We then define the lifted
> product code LP(A, B) as the quantum CSS code with parity-check matrices H_X^♮ and
> H_Z^♮. Proposition 2.9 guarantees that LP(A, B) is a well-defined quantum CSS code.

### Dimensions (Def 2.10)
Same A, B hypotheses; the ♮-matrices are NOT re-declared with ∈ Mat(...) on this
page (explained in prose instead); H_X^♮, H_Z^♮ as in (2.5) — same totals as above.

---

## 3. Side-by-side comparison — every printed difference

| # | Aspect | Prop 2.9 (p5, (2.5)) | Def 2.10 (p6) | Difference? |
|---|---|---|---|---|
| 1 | H_X first block | ♮A ⊗ I_{m_B} | ♮A ⊗ I_{m_B} | none |
| 2 | H_X second block | −I_{m_A} ⊗ B♮ | −I_{m_A} ⊗ B♮ | none (minus present in both) |
| 3 | H_X connective | `:=` | `=` | typography only |
| 4 | **H_Z first block** | I_{n_A} ⊗ B♮^⊤ (**no parens**) | I_{n_A} ⊗ **(B♮)^⊤** (**parens**) | **parentheses only; same expression** |
| 5 | **H_Z second block** | ♮A^⊤ ⊗ I_{n_B} (**no parens**) | **(♮A)^⊤** ⊗ I_{n_B} (**parens**) | **parentheses only; same expression** |
| 6 | H_Z sign | none (plus) | none (plus) | none |
| 7 | H_Z block order | [I_{n_A}⊗· , ·⊗I_{n_B}] (B-block first) | same | none |
| 8 | ♮A definition | [L(a_ij)^⊤]_{1≤i≤m_A,1≤j≤n_A} ∈ Mat_{m_A×n_A}(F_q^{\|G\|×\|G\|}) | [L(a_ij)^⊤]_{1≤i≤m_A,1≤j≤n_A} (no ∈ Mat) | membership declared on p5 only |
| 9 | B♮ definition | [R(b_ij)]_{1≤i≤m_B,1≤j≤n_B} ∈ Mat_{m_B×n_B}(F_q^{\|G\|×\|G\|}) | [R(b_ij)]_{1≤i≤m_B,1≤j≤n_B} (no ∈ Mat) | membership declared on p5 only |
| 10 | L/R meaning | not restated | "replaced by its left, respectively right regular matrix representation" | prose added on p6 |
| 11 | CSS statement | states + proves H_X^♮(H_Z^♮)^⊤ = 0 | cites Prop 2.9 as guarantee | role differs, content consistent |
| 12 | block-matrix convention | footnote 3: [A,B] = A right-adjacent B | not restated | footnote on p5 only |
| 13 | glyph placement of ♮ | prefix on A, suffix on B | prefix on A, suffix on B | none |

**H_Z verdict (this comparison only):** Def 2.10 and Prop 2.9 print the *same*
formula — same two blocks, same order, both blocks transposed, plus sign, same
identity tensor factors I_{n_A}, I_{n_B}. The only printed difference is the presence
of parentheses `(B♮)^⊤`, `(♮A)^⊤` on p6 (mathematically vacuous).

Context note (factual, same page, not part of the requested comparison): page 6
bottom prints a third instance inside Proposition 2.12's proof —
`H_X^♮ = [A^♮ ⊗ I_{n_A}, −I_{n_B} ⊗ B♮], H_Z^♮ = [I_{n_A} ⊗ B♮^⊤, A^♮^⊤ ⊗ I_{n_B}]`
for A ∈ Mat_{n_B×n_A}, B ∈ Mat_{n_A×n_B} — same pattern as (2.5).

**Not done here (per instruction):** no reconciliation with the Theorem 3.8 proof's
printed H_Z; no correction proposed. That comparison is a later part of T30.

---

# T30 Part A (complete) — Theorem 3.8 transcription + exact comparison

Source pages 12–13 rendered at 300 dpi with self-identifying banners (image delivery
in this session proved unreliable, so every delivered image was verified against its
burned-in banner):
- `verification/LBL_p12a_thm38.png` — p.12 statement + proof start through H_X/H_Z (banner checked)
- `verification/LBL_p12b_reduced.png` — p.12 reduced matrices through Lemma 3.7 step (banner checked)
- `verification/LBL_p13_proofend.png` — p.13 proof remainder (banner checked)

Cross-check: PDF text layer (`page.get_text(clip=...)`) agrees glyph-for-glyph.
Codepoint audit on p.12: U+266F (♯) ×32; U+2111 (script ℐ) ×0 — the text layer maps
BOTH script-𝒥 and plain-I to "I", so the script/plain distinction was taken from the
banded renders (visible: curly script ℐ vs plain italic I).

## 4. Exact transcription — Theorem 3.8 (p.12), as printed

**Preamble.** "The following theorem is a variant of [9, Theorem 5], respectively
[12, Statement 12]. For completeness we include a proof for our case."

**Statement.**
> Theorem 3.8. Let G_A, G_B ⊆ D_{2n} be two proper subgroups such that G_AB := G_A ∩ G_B
> is abelian and normal in both G_A, G_B and [G_A : G_AB]·[G_B : G_AB]·|G_AB| = 2n.⁹ Let
> A ∈ Mat_{m_A}(F_q[G_A]), B ∈ Mat_{m_B}(F_q[G_B]) and define
> d₀ := min{d(C(A)), d(C(B)), d(C(A⊤)), d(C(B⊤))}.
> Then the minimum distance of the lifted product code LP(A, B) satisfies
> D ≥ ⌊d₀/|G_AB|⌋.

(Square matrices: single-subscript Mat_{m_A}, Mat_{m_B}. Floor brackets visible.
d₀ carries transposes on A⊤, B⊤.)

**Proof — definitions (p.12, verified on LBL_p12a):**
- ℓ_A := [G_A : G_AB],  ℓ_B := [G_B : G_AB].
- ♯A := [L_{G_AB}(a_{i,j})⊤]_{1≤i≤m_A,1≤j≤m_A}   ← index range 1≤i,j≤m_A (square), TRANSPOSE on L
- B♯ := [R_{G_AB}(b_{i,j})]_{1≤i≤m_B,1≤j≤m_B}    ← index range 1≤i,j≤m_B, NO transpose on R
- "left (respectively right) regular matrix representation with respect to a fixed
  basis of F_q[G_AB]"; footnote 9: replacements a_{i,j} ↦ ♯a_{i,j}, b_{i,j} ↦ b♯_{i,j}
  "yield homomorphisms into matrix algebras over F_q[G_AB]" (normality of G_AB).
- Bold (Def 2.3): **A** = ♯A ⊗ I_{ℓ_B},  **B** = I_{ℓ_A} ⊗ B♯   (bold A, bold B printed)

**Full parity-check matrices (p.12, bold H_X/H_Z printed):**
- H_X = [(♯A ⊗ I_{ℓ_B}) ⊗ I_{m_B},  −I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯)]
- H_Z = [I_{n_A} ⊗ (I_{ℓ_A} ⊗ B♯),  −(♯A ⊗ I_{ℓ_B}) ⊗ I_{n_B}]

Facts: H_Z has **NO ⊤ anywhere** and **carries a minus**; identities I_{n_A}, I_{n_B}
(subscripts n — n_A, n_B are **never defined** in the theorem: statement has only
m_A, m_B; text-layer counts: "InA" ×1, "InB" ×1, both solely in this H_Z line;
"ImA" ×2, "ImB" ×2 — one in H_X, one in the d₀… no: in H_X and reduced H_X).
H_X identities are I_{m_B}, I_{m_A} with the minus present (matches Def 2.10's H_X).
Block order: A-side first, B-side second in H_X; B-side first, A-side second in H_Z —
same order as Def 2.10/Prop 2.9 in both.

**Reduced matrices (p.12, LBL_p12b):**
- ♯A[I_A] := (♯a_{i,j})_{[m_Aℓ_A]×I_A},  B♯[I_B] := (b♯_{i,j})_{[m_Bℓ_B]×I_B}
- where I_A ⊆ [m_Aℓ_A], I_B ⊆ [m_Bℓ_B] (PLAIN italic) label the columns of ♯A, B♯
  incident to nonzero elements of c in H_X c = 0 (H_X bold here).
- "Let 𝒥_A, 𝒥_B be the index sets of all columns in the corresponding ♯A, B♯ and let
  𝒥 = 𝒥_A × [ℓ_B m_B] ∪ 𝒥_B × [ℓ_A m_A] be the labeling of all such columns in H_X."
  (SCRIPT ℐ in all three positions — visually curly, distinct from plain I.)
- "Each element of F_q[G_AB] corresponds to a block of size |G_AB|. Thus
  |𝒥_μ| = |G_AB|·|I_μ| ≤ |G_AB|·w_H(c),  μ ∈ {A, B}."  (script ℐ_μ left, plain I_μ right —
  the render shows the curly/plain distinction explicitly.)
- dim C(♯A[I_A]) = dim C(B♯[I_B]) = 0.
- Considering LP(♯A[I_A], B♯[I_B]) with
  - **H_X[𝒥] = [♯A[I_A] ⊗ I_{m_B},  −I_{m_A} ⊗ B♯[I_B]]**
  - **H_Z[𝒥] = [I_{|I_A|} ⊗ B♯⊤[I_B],  ♯A⊤[I_A] ⊗ I_{|I_B|}]**
  (script ℐ subscripts on H_X[·], H_Z[·]; transposes ⊤ PRESENT in H_Z[𝒥]; NO minus
  in H_Z[𝒥]; minus in H_X[𝒥]; identities I_{|I_A|}, I_{|I_B|} — plain-I cardinalities.)
- "Since G_AB is abelian … Lemma 3.7 gives dim LP(♯A[I_A], B♯[I_B]) = 0. But this
  implies C(H_X[𝒥]) = C(H_Z[𝒥])^⊥." (non-bold H here — the proof mixes bold and
  non-bold H_X/H_Z for the same objects; typographic only.)

**Proof remainder (p.13, LBL_p13):**
- "reduced vector c[𝒥] belongs to C(H_X[𝒥]) by construction. Hence c[𝒥] ∈ C(H_Z[𝒥])^⊥.
  Since c can be obtained from c[𝒥] by extending it with zeroes on the positions
  [2m_Am_B] \ 𝒥 we have c ∈ C(H_Z)^⊥. Similar arguments show that c ∈ C(H_Z) with
  w_H(c) < ⌊d₀/|G_AB|⌋ belongs to C(H_X)^⊥. □"
  (c[𝒥] script ℐ; positions "[2m_Am_B] \ 𝒥" exactly as printed — the integer 2m_Am_B
  with NO n and no |G| factor; recorded as printed, not interpreted here.)

## 5. EXACT COMPARISON TABLE — Def 2.10 / Prop 2.9 vs Theorem 3.8

Notation for verdicts: **[ID]** identical; **[NOT]** notation/scope only (no
mathematical content change); **[DISP]** genuine mathematical discrepancy;
**[UNDEF]** printed but undefined symbol; **[PAT]** deviation from the Def 2.10
pattern (dimension-level fact, no repair proposed).

| # | Element | Prop 2.9 (p.5, (2.5)) | Def 2.10 (p.6) | Thm 3.8 FULL (p.12) | Thm 3.8 REDUCED (p.12) | Verdict |
|---|---|---|---|---|---|---|
| 1 | A-entry map | ♮A := [L(a_ij)⊤]_{1≤i≤m_A,1≤j≤n_A} ∈ Mat_{m_A×n_A}(F_q^{\|G\|×\|G\|}) | same (no ∈ Mat) | ♯A := [L_{G_AB}(a_{i,j})⊤]_{1≤i,j≤m_A} (square range; over F_q[G_AB], ℓ_A×ℓ_A blocks) | (♯a_{i,j})_{[m_Aℓ_A]×I_A} = ♯A restricted to columns I_A | [NOT] different domain (G vs G_AB) + index range (m_A×n_A vs m_A×m_A) — dictated by theorem hypotheses; **transpose-on-L present in all three** [ID] |
| 2 | B-entry map | B♮ := [R(b_ij)]_{1≤i≤m_B,1≤j≤n_B}, no ⊤ | same | B♯ := [R_{G_AB}(b_{i,j})]_{1≤i,j≤m_B}, no ⊤ | (b♯_{i,j})_{[m_Bℓ_B]×I_B} | [NOT] as row 1; **no-transpose-on-R in all three** [ID] |
| 3 | H_X block 1 | ♮A ⊗ I_{m_B} | ♮A ⊗ I_{m_B} | (♯A ⊗ I_{ℓ_B}) ⊗ I_{m_B} = boldA ⊗ I_{m_B} | ♯A[I_A] ⊗ I_{m_B} | full: [NOT] ℓ_B absorbed by declared bold notation (Def 2.3) [ID] in pattern; reduced: identity I_{m_B} while its A-block has m_Aℓ_A rows — see row 12 |
| 4 | H_X block 2 | −I_{m_A} ⊗ B♮ | −I_{m_A} ⊗ B♮ | −I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯) = −I_{m_A} ⊗ boldB | −I_{m_A} ⊗ B♯[I_B] | **minus present in all four** [ID]; order identical |
| 5 | H_X order / connective | [A-part , B-part], right-adjacent (fn.3) | same | same | same | [ID] |
| 6 | H_Z block 1 | I_{n_A} ⊗ B♮⊤ (**⊤ present**, no parens) | I_{n_A} ⊗ (B♮)⊤ (**⊤ present**, parens) | I_{n_A} ⊗ (I_{ℓ_A} ⊗ B♯) — **NO ⊤** | I_{\|I_A\|} ⊗ B♯⊤[I_B] — **⊤ present** | **full: [DISP] ⊤ missing** vs both p.5 and p.6; reduced: [ID] with Def 2.10 pattern |
| 7 | H_Z block 2 | ♮A⊤ ⊗ I_{n_B} (**⊤ present**, plus sign) | (♮A)⊤ ⊗ I_{n_B} (**⊤ present**, plus) | −(♯A ⊗ I_{ℓ_B}) ⊗ I_{n_B} — **NO ⊤, MINUS present** | ♯A⊤[I_A] ⊗ I_{\|I_B\|} — **⊤ present, plus** | **full: [DISP] ⊤ missing AND − present** (two independent deviations); reduced: [ID] with Def 2.10 pattern |
| 8 | H_Z identity sizes | I_{n_A}, I_{n_B} | I_{n_A}, I_{n_B} | I_{n_A}, I_{n_B} (n_A,n_B **never defined** in Thm 3.8: statement gives only square m_A,m_B; H_X on the same line uses I_{m_A}, I_{m_B}) | I_{\|I_A\|}, I_{\|I_B\|} (cardinalities of plain sets) | labels match Def 2.10 [ID]; **[UNDEF] n_A/n_B in the theorem's own H_Z**; reduced sizes = Def 2.10's n_A,n_B role for the reduced LP (n_A^red=\|I_A\|) [NOT] |
| 9 | H_Z block order | [B-part , A-part] | [B-part , A-part] | [B-part , A-part] | [B-part , A-part] | [ID] all four |
| 10 | Reduced-pair sign/transpose pattern | (reference pattern) | (reference pattern) | — | minus in H_X, plus + both ⊤ in H_Z | reduced pair = Def 2.10/Prop 2.9 pattern [ID]; full H_Z printed ≠ that pattern [DISP] |
| 11 | Reduced H_X vs its own block dims | — | pattern forces I_{rows(B)} = I_{m_Bℓ_B}, I_{rows(A)} = I_{m_Aℓ_A} for LP(♯A[I_A],B♯[I_B]) | — | printed I_{m_B}, I_{m_A} (no ℓ factors); A-block rows m_Aℓ_A·m_B, B-block rows m_A·m_Bℓ_B | **[PAT]** printed identities omit ℓ_B/ℓ_A ⇒ block row counts equal only if ℓ_A=ℓ_B (matches T25 B.4a finding, now source-verified); H_Z[𝒥] row counts \|I_A\|\|I_B\| match [ID] |
| 12 | Ambient ring / bold convention | over F_q (blocks over F_q[G]) | over F_q | over F_q[G_AB] (bold Def 2.3), physical via regular expansion; footnote 9: homomorphism into matrix algebras over F_q[G_AB] | over F_q[G_AB] ("defined over F_q[G_AB]", invoked for Lemma 3.7) | [NOT] declared scope change (theorem hypothesis G_AB abelian/normal), not a discrepancy |
| 13 | Parens / connective typography | no parens; `:=` | parens on (B♮)⊤,(♮A)⊤; `=` | no parens in H_Z; bold H_X/H_Z (statement lines) vs non-bold (Lemma-3.7 lines) | no parens; non-bold | [NOT] typography only |

### Classification summary (source level only — no repairs, no derivation)

**Genuine mathematical discrepancies — Theorem 3.8's FULL H_Z vs BOTH verified
references (Prop 2.9 p.5 and Def 2.10 p.6, which agree with each other):**
1. missing transpose on block 1 (I_{n_A} ⊗ boldB should carry ⊤ on boldB to match);
2. missing transpose on block 2 (−boldA ⊗ I_{n_B} should carry ⊤ on boldA to match);
3. an extra minus sign on block 2 (references print plus).
Two independent defect classes (⊤ omission, sign). The references themselves differ
ONLY by vacuous parentheses in H_Z — they are mutually consistent.

**Printed inconsistency internal to Theorem 3.8:** I_{n_A}/I_{n_B} appear only in H_Z
while the theorem defines only m_A, m_B (square); H_X on the same line uses I_{m_A}/I_{m_B}.

**Notation/scope differences (NOT discrepancies):** ♮A vs ♯A domain (G vs G_AB) and
square index range; boldA=♯A⊗I_{ℓ_B}/boldB=I_{ℓ_A}⊗B♯ (declared Def 2.3 bold);
parentheses on p.6; := vs =; reduced sets over F_q[G_AB]; reduced identity sizes
|I_A|,|I_B| (correct Def 2.10 role for n_A^red,n_B^red).

**Pattern deviations recorded without repair:** reduced H_X[𝒥] omits ℓ_B/ℓ_A in its
identity sizes (row-compatible only when ℓ_A=ℓ_B; T25 B.4a, now source-verified);
proof mixes bold/non-bold H_X/H_Z; "[2m_Am_B] \ 𝒥" granularity as printed.

**Internal contrast (the source's own two pairs):** the REDUCED pair is printed in
the Def 2.10/Prop 2.9 pattern (⊤, plus), the FULL H_Z is not — recorded as printed,
reconciliation deferred to later T30 parts.

STOP — per instruction: no derivation, no matrix modification, no source edits.
