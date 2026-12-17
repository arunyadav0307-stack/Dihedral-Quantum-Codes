# T30 Part B — Reconciliation of Theorem 3.8 Full and Reduced H_Z

**Status: PARTIAL** (justification in §9)

Sources (all verified transcriptions, re-opened before this analysis):
- `verification/t30_partA_transcription.md` — Prop 2.9 (p.5), Def 2.10 (p.6), Thm 3.8 (pp.12–13), banner-checked renders `LBL_p12a_thm38.png`, `LBL_p12b_reduced.png`, `LBL_p13_proofend.png`, plus PDF text layer.
- Original `Di heral.pdf` — NOT modified; no source text edited; nothing silently substituted.

Scope: investigate the three confirmed discrepancies of the printed full H_Z (missing ⊤ on block 1, missing ⊤ on block 2, extra − on block 2), the undefined n_A/n_B, and whether the printed reduced pair is genuinely obtainable from the corrected full pair by the stated column restriction. **Part C not started.**

Notation: G := D_{2n} (|G| = 2n); square case (Thm 3.8 states A ∈ Mat_{m_A}, B ∈ Mat_{m_B}); Def 2.10's column counts satisfy n_A = m_A, n_B = m_B under the square reading (§6); ℓ_μ := [G_μ : G_AB]; R := F_q[G_AB] (commutative by hypothesis). Kron = Def 2.8 block convention (np.kron). Transpose ⊤ = matrical transpose (entries unchanged).

---

## 1. Reconstruction of the full pair from Definition 2.10

Def 2.10 (p.6, verified): for A ∈ Mat_{m_A×n_A}(F_q[G]), B ∈ Mat_{m_B×n_B}(F_q[G]),

    H_X = [ ♮A ⊗ I_{m_B},  −I_{m_A} ⊗ B♮ ],
    H_Z = [ I_{n_A} ⊗ (B♮)^⊤,  (♮A)^⊤ ⊗ I_{n_B} ],
    ♮A = [L_G(a_ij)^⊤]_{i≤m_A, j≤n_A},   B♮ = [R_G(b_ij)]_{i≤m_B, j≤n_B}.

Thm 3.8 hypotheses: A ∈ Mat_{m_A}(F_q[G_A]) with G_A ⊆ G, entries embedded into F_q[G]
(standard: F_q[G_A] ⊆ F_q[G]); square ⇒ n_A = m_A, n_B = m_B (§6). Reconstruction:

    H_X^2.10 = [ ♮A ⊗ I_{m_B},  −I_{m_A} ⊗ B♮ ]              (R1)
    H_Z^2.10 = [ I_{m_A} ⊗ (B♮)^⊤,  (♮A)^⊤ ⊗ I_{m_B} ]        (R2)

Dimensions (physical, |G| = 2n):

| Object | Size |
|---|---|
| ♮A | (m_A·2n) × (m_A·2n) |
| B♮ | (m_B·2n) × (m_B·2n) |
| H_X^2.10 | rows m_A m_B·2n; cols 2 m_A m_B·2n |
| H_Z^2.10 | rows m_A m_B·2n; cols 2 m_A m_B·2n |

(Def 2.10's H_Z rows = n_A n_B|G| = m_A m_B·2n in the square case; cols match H_X's
as required for CSS over a common column set.)

## 2. Expansion identities (bold over R ↔ physical over F_q)

These justify the proof's passage from Def 2.10 to the bold (Def 2.3) formulas. All
statements are proved; none is assumed.

**E1 (product).** |G_A G_B| = |G_A||G_B|/|G_AB| = ℓ_A ℓ_B |G_AB| = 2n = |G| ⇒ G = G_A·G_B.

**E2 (quotient bijection).** The map G_AB-cosets: (xG_AB, yG_AB) ↦ xyG_AB is a
bijection [ℓ_A]×[ℓ_B] → G/G_AB. Well-defined uses G_AB ⊴ G_B (y-side) and G_AB ⊴ G_A
(x-side); bijective by E1 and equal cardinality. Hence every g ∈ G is uniquely
g = g_k · g^{(j)} · λ with g_k a left-coset rep of G_AB in G_A (k ∈ [ℓ_A]), g^{(j)} a
left-coset rep of G_A in G (j ∈ [ℓ_B]), λ ∈ G_AB. Index bijection:

    g  ↔  (k, j, λ) ∈ [ℓ_A] × [ℓ_B] × G_AB.                 (E2*)

**E3 (A-side).** For a ∈ F_q[G_A]: left multiplication by a commutes with right
multiplication by F_q[G_AB] (subalgebra), so a acts R-linearly on M := F_q[G_A], which
is a free right R-module with basis {g_k} (left cosets). With respect to that basis the
action is an ℓ_A×ℓ_A matrix over R — this is the printed L_{G_AB}(a) ("left regular
matrix representation with respect to a fixed basis of F_q[G_AB]"; footnote 9: homomorphism
into matrix algebras over F_q[G_AB]). Expanding each R-entry to its |G_AB|-block gives
back exactly the operator of left multiplication by a in the group basis {g_k h}:

    expand( L_{G_AB}(a) ) = L_{G_A}(a)                       (E3)

(expand is R-linear entry-wise; both sides act as g_k λ ↦ (a g_k)λ.)

**E4 (lift to G).** For a ∈ F_q[G_A] ⊆ F_q[G]: left multiplication preserves each left
coset g^{(j)}G_A (since a's support lies in G_A), and on each coset the block equals
L_{G_A}(a) in the transported group basis:

    L_G(a) = I_{ℓ_B} ⊗ L_{G_A}(a)   (block-diagonal over j ∈ [ℓ_B])   (E4)

Combining E3–E4: L_G(a) corresponds to expand(♯a ⊗ I_{ℓ_B}) under (E2*), with ♯a = the
printed [L_{G_AB}(a_ij)^⊤]-data (the blockwise ⊤ in ♮A and in ♯A is the same blockwise
⊤ on both sides; expand commutes with entry-wise transpose over commutative R).

**E5 (B-side, mirrored).** For b ∈ F_q[G_B]: right multiplication commutes with left
F_q[G_B]-action; F_q[G_B] is free of rank ℓ_B over R with a left-module basis; R_G(b)
preserves the ℓ_A right cosets of G_B in G (E1), each block ≅ R_{G_B}(b):

    R_G(b) corresponds to expand( I_{ℓ_A} ⊗ b♯ ),  b♯ = printed R_{G_AB}(b)-data.   (E5)

**E6 (bold objects).** The printed bold definitions

    boldA = ♯A ⊗ I_{ℓ_B}  (size (m_A ℓ_A ℓ_B)² over R),  boldB = I_{ℓ_A} ⊗ B♯  (size (m_B ℓ_A ℓ_B)² over R)

satisfy: expand(boldA) has size (m_A·2n)² = ♮A's size (E2*: ℓ_Aℓ_B|G_AB| = 2n), and
likewise expand(boldB) = B♮'s size. Row/col totals:

| Object | over R | after expand (×|G_AB| per entry) |
|---|---|---|
| boldA | (m_A ℓ_A ℓ_B)² | (m_A·2n)² = ♮A ✓ |
| boldB | (m_B ℓ_A ℓ_B)² | (m_B·2n)² = B♮ ✓ |
| boldA ⊗ I_{m_B} | (m_A m_B ℓ_A ℓ_B)² | rows/cols m_A m_B·2n ✓ = H_X^2.10 block |
| I_{m_A} ⊗ boldB | (m_A m_B ℓ_A ℓ_B)² | ✓ |

**E7 (ordering caveat — recorded, not resolved here).** Literal entrywise equality of
the assembled matrices requires a fixed coordinate regrouping: the physical row index is
(i, g, s) = (i, (k,j,λ), s) whereas the bold-expanded index is (i, k, j, s, λ) — the
factors s (from ⊗I_{m_B}) and λ (the R-expansion) are interchanged. Thus

    expand( bold-H_X ) = P · H_X^2.10 · P'    for explicit fixed permutations P (rows), P' (columns),

and similarly on the B-side (E5). Row/column permutations preserve the code, its
distance, and CSS. The printed proof asserts literal equality without stating the
ordering convention; exhibiting P, P' entrywise is part of the identification task (M1,
later part). Nothing in Parts A–B depends on which convention is chosen.

## 3. Comparison: reconstructed vs printed (full pair)

With boldA, boldB as in E6 and n_A := m_A, n_B := m_B (§6):

| Piece | From Def 2.10 (R1)–(R2) | Printed Thm 3.8 (p.12) | Verdict |
|---|---|---|---|
| H_X block 1 | expand(boldA ⊗ I_{m_B}) | (♯A ⊗ I_{ℓ_B}) ⊗ I_{m_B} = boldA ⊗ I_{m_B} | **equal** (E6, up to E7 ordering) |
| H_X block 2 | −expand(I_{m_A} ⊗ boldB) | −I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯) = −I_{m_A} ⊗ boldB | **equal** (E6, up to E7) |
| H_Z block 1 | I_{m_A} ⊗ (boldB)^⊤ | I_{n_A} ⊗ boldB — **no ⊤** | **DISCREPANCY 1: ⊤ missing** |
| H_Z block 2 | (boldA)^⊤ ⊗ I_{m_B} | −boldA ⊗ I_{n_B} — **no ⊤, extra −** | **DISCREPANCY 2+3: ⊤ missing AND sign flipped** |
| H_Z identities | I_{m_A}, I_{m_B} (forced) | I_{n_A}, I_{n_B} (undefined symbols) | **DISCREPANCY 4 (notational): see §6** |
| block order [A-part, B-part] / [B-part, A-part] | as printed | as printed | equal |
| signs in H_X | minus on block 2 | minus on block 2 | equal |

### 3.1 CSS consequence — algebraic proof

Kron identities used: (X⊗I)(I⊗Y) = X⊗Y and (I⊗Y)(X⊗I) = X⊗Y (Def 2.8 convention;
entry-wise over the commutative ring R).

**Printed pair fails CSS.** H_Z^pr = [I_{m_A}⊗boldB , −boldA⊗I_{m_B}], so

    H_X · (H_Z^pr)^⊤ = (boldA⊗I_{m_B})(I_{m_A}⊗boldB)^⊤ + (−I_{m_A}⊗boldB)(−boldA⊗I_{m_B})^⊤
                     = (boldA⊗I_{m_B})(I_{m_A}⊗boldB^⊤) + (I_{m_A}⊗boldB)(boldA^⊤⊗I_{m_B})
                     = boldA⊗boldB^⊤ + boldA^⊤⊗boldB   ≠ 0 in general.

Scalar probe (m_A=m_B=ℓ=1): H_X = [a, −b], H_Z^pr = [b, −a] ⇒ H_X (H_Z^pr)^⊤ = ab + ba
= 2ab ≠ 0 for odd characteristic (e.g. a=b=2, q=7: 2·2·2 = 1 mod 7 ≠ 0).

**Corrected pair satisfies CSS identically.** H_Z^corr = [I_{m_A}⊗boldB^⊤ , boldA^⊤⊗I_{m_B}]:

    H_X · (H_Z^corr)^⊤ = (boldA⊗I_{m_B})(I_{m_A}⊗boldB^⊤)^⊤ + (−I_{m_A}⊗boldB)(boldA^⊤⊗I_{m_B})^⊤
                       = (boldA⊗I_{m_B})(I_{m_A}⊗boldB) − (I_{m_A}⊗boldB)(boldA⊗I_{m_B})
                       = boldA⊗boldB − boldA⊗boldB = 0.    ∎

Numeric confirmation (inline run, q = 7, m_A=2, m_B=3, ℓ_A=2, ℓ_B=3, random ♯A, B♯,
seed 3007 — output verbatim):

    shapes: HX (36, 72) | HZp (36, 72) | HZc (36, 72)
    CSS printed   HX*HZp^T==0 ? False | nnz = 1031
    CSS corrected HX*HZc^T==0 ? True  | nnz = 0
    scalar model: 2*a*b mod 7 with a=2,b=2 -> 1

**Consequence:** the printed full H_Z cannot be "the parity check matrices of LP(A,B)"
(Def 2.10's pair is, and is unique as such); the printed line is a misprint of (R2).
The corrected H_Z has identical dimensions to the printed one (transpose and sign do not
change shapes), so no dimension check detects the error — only the algebra does.

## 4. What changes in the proof if the printed H_Z is read literally

(i) The pair (H_X, H_Z^pr) is not CSS (§3.1), so C(H_Z^pr)^⊥-statements in the proof's
last paragraph ("c ∈ C(H_Z)^⊥", "c ∈ C(H_Z) … ∈ C(H_X)^⊥") would refer to a code that is
not LP(A,B) — the theorem's D is the distance of LP(A,B) as defined in Def 2.10.
(ii) Therefore every downstream use of H_Z in the proof must be read against (R2); the
printed formula cannot be repaired by reinterpretation alone — it is a misprint (§7, P1–P3).
(iii) No step of the proof *computes* with H_Z before the final paragraph, so the three
discrepancies do not affect the intermediate arguments (ℓ, ♯, I_A/I_B/ℐ, dim C = 0,
Lemma 3.7 invocation) — they bite exactly at the two zero-extension conclusions.

## 5. The reduced pair: can it be obtained from the corrected full pair by the stated restriction?

Stated procedure (p.12, verbatim from Part A): I_A ⊆ [m_Aℓ_A], I_B ⊆ [m_Bℓ_B] plain
label the columns of ♯A, B♯ incident to nonzero elements of c in H_X c = 0; script
𝒥_A, 𝒥_B = "index sets of all columns in the corresponding ♯A, B♯"; 𝒥 = 𝒥_A×[ℓ_B m_B] ∪
𝒥_B×[ℓ_A m_A]; |𝒥_μ| = |G_AB|·|I_μ| ≤ |G_AB| w_H(c); reduced matrices
♯A[I_A] := (♯a_{i,j})_{[m_Aℓ_A]×I_A}, B♯[I_B] := (b♯_{i,j})_{[m_Bℓ_B]×I_B} (column
restrictions, all rows kept); then the printed pair

    H_X[𝒥] = [ ♯A[I_A] ⊗ I_{m_B},  −I_{m_A} ⊗ B♯[I_B] ]                       (P-X)
    H_Z[𝒥] = [ I_{|I_A|} ⊗ B♯^⊤[I_B],  ♯A^⊤[I_A] ⊗ I_{|I_B|} ]                (P-Z)

Reading of 𝒥: the equation |𝒥_μ| = |G_AB||I_μ| forces 𝒥_μ = I_μ × [G_AB] (each kept
R-column expands to |G_AB| physical columns), so the 𝒥_A-side of H_X is
{ (♯-column κ ∈ I_A, λ ∈ G_AB) } × [ℓ_B] × [m_B] — a product set in the full column
coordinates (E6/E7 ordering aside). This is the only reading under which the printed
inequality |𝒥_μ| = |G_AB||I_μ| holds. (The later "[2m_Am_B] \ 𝒥" granularity tension is
recorded as U2 — not resolved here.)

### 5.1 Derivation (a): column restriction of the corrected full H_X

Restricting columns of [boldA ⊗ I_{m_B} | −I_{m_A} ⊗ boldB] to the 𝒥 product sets
(κ ∈ I_A resp. x ∈ I_B; all complementary factors kept):

    A-part:  boldA[cols κ∈I_A] ⊗ I_{m_B} = (♯A[I_A] ⊗ I_{ℓ_B}) ⊗ I_{m_B} = ♯A[I_A] ⊗ I_{ℓ_B m_B}
    B-part: −I_{m_A} ⊗ boldB[cols x∈I_B] = −I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯[I_B]) = −I_{m_A ℓ_A} ⊗ B♯[I_B]

    H_X^res = [ ♯A[I_A] ⊗ I_{ℓ_B m_B},  −I_{m_A ℓ_A} ⊗ B♯[I_B] ]              (D-X)

Rows: m_Aℓ_A·ℓ_B m_B = m_A m_B ℓ_A ℓ_B on both blocks ✓ (equal — restriction of a
well-formed pair stays well-formed). Cols: |I_A| ℓ_B m_B + m_A ℓ_A |I_B| (over R).

### 5.2 Derivation (b): Def 2.10 pattern applied to the reduced LP

The proof introduces LP(♯A[I_A], B♯[I_B]) over R with A' = ♯A[I_A] ∈ Mat_{m_Aℓ_A × |I_A|}(R),
B' = B♯[I_B] ∈ Mat_{m_Bℓ_B × |I_B|}(R). Def 2.10's H_X pattern for (A', B') is
[A' ⊗ I_{rows(B')}, −I_{rows(A')} ⊗ B'] = [♯A[I_A] ⊗ I_{m_B ℓ_B}, −I_{m_A ℓ_A} ⊗ B♯[I_B]] —
**identical to (D-X)**. The two independent derivations agree exactly.

Def 2.10's H_Z pattern for (A', B') is [I_{cols(A')} ⊗ (B')^⊤, (A')^⊤ ⊗ I_{cols(B')}] =
[ I_{|I_A|} ⊗ (B♯[I_B])^⊤, (♯A[I_A])^⊤ ⊗ I_{|I_B|} ] — **identical to the printed (P-Z)**.

### 5.3 Derivation (c): column restriction of the corrected full H_Z

Restricting columns of [I_{m_A}⊗boldB^⊤ | boldA^⊤⊗I_{m_B}] to the same 𝒥 sets (in the
column coordinates shared with H_X per §2/E7):

    block 1: I_{m_A} ⊗ I_{ℓ_A} ⊗ B♯^⊤[cols x∈I_B] = I_{m_A ℓ_A} ⊗ B♯^⊤[I_B-cols]
    block 2: ♯A^⊤[cols κ∈I_A] ⊗ I_{ℓ_B} ⊗ I_{m_B} = ♯A^⊤[I_A-cols] ⊗ I_{ℓ_B m_B}

    H_Z^res = [ I_{m_A ℓ_A} ⊗ B♯^⊤[I_B-cols],  ♯A^⊤[I_A-cols] ⊗ I_{ℓ_B m_B} ]  (D-Z)

Rows: m_Aℓ_A·m_Bℓ_B = m_A m_B ℓ_A ℓ_B (= full H_Z rows ✓ — column restriction never
changes rows). Cols: m_Aℓ_A|I_B| + |I_A|ℓ_B m_B — **same total as (P-Z)** ✓.

### 5.4 The three-way comparison (this is the crux)

| Quantity | Printed (P-X)/(P-Z) | Restriction of corrected full (D-X)/(D-Z) | Def 2.10 pattern of reduced LP | 
|---|---|---|---|
| H_X identities | I_{m_B}, I_{m_A} | I_{ℓ_B m_B}, I_{m_A ℓ_A} | I_{ℓ_B m_B}, I_{m_A ℓ_A} (= D-X) |
| H_X rows (A-part / B-part) | m_Aℓ_A m_B vs m_A m_B ℓ_B — **unequal unless ℓ_A=ℓ_B** | m_A m_B ℓ_A ℓ_B both ✓ | = D-X ✓ |
| H_X cols (over R) | \|I_A\| m_B + m_A \|I_B\| | \|I_A\| ℓ_B m_B + m_A ℓ_A \|I_B\| | = D-X ✓ |
| H_Z identities | I_{\|I_A\|}, I_{\|I_B\|} | I_{m_Aℓ_A}, I_{ℓ_B m_B} | I_{\|I_A\|}, I_{\|I_B\|} (= printed) |
| H_Z rows | \|I_A\|\|I_B\| | m_A m_B ℓ_A ℓ_B (full rows) | \|I_A\|\|I_B\| (= printed) |
| H_Z cols (over R) | \|I_A\| m_B ℓ_B + m_A ℓ_A \|I_B\| | m_A ℓ_A \|I_B\| + \|I_A\| ℓ_B m_B — **same total** ✓ | = printed ✓ |
| ⊤ / sign in H_Z | ⊤, plus ✓ | ⊤, plus ✓ | ⊤, plus ✓ (all three agree) |

Answers to the instruction's question:

1. **Reduced H_X: the printed (P-X) is NOT the column restriction of the full H_X.**
   The true restriction is (D-X); the printed formula drops ⊗I_{ℓ_B} (A-side) and
   ⊗I_{ℓ_A} (B-side). Numeric confirmation (same run): A-part restriction == ♯A[I_A]⊗I_{ℓ_B m_B}
   → **True**; printed shape (12, 6) vs true (36, 18) → **match? False**; B-part
   restriction == −I_{m_Aℓ_A}⊗B♯[I_B] → **True**; printed (18, 6) vs true (36, 12) →
   **False**; printed rows 12 vs 18 → **unequal** (ℓ_A=2 ≠ ℓ_B=3); true rows 36 = 36 ✓.
   Moreover (D-X) = Def 2.10 pattern of the reduced LP (§5.2), so **both legitimate
   derivations coincide and both disagree with the printed formula** ⇒ misprint P5.
2. **Reduced H_Z: the printed (P-Z) IS the Def 2.10 pattern of the reduced LP, but is
   NOT the column restriction of the corrected full H_Z.** The restriction (D-Z) has
   rows m_A m_B ℓ_A ℓ_B (full rows) and identities I_{m_Aℓ_A}, I_{ℓ_B m_B}; the printed
   pattern has rows |I_A||I_B| and identities |I_A|, |I_B|. These agree only if
   I_A, I_B are the full column sets (|I_A| = m_Aℓ_A, |I_B| = m_Bℓ_B) — not in general.
   Numeric: H_Z block-1 restriction shape (36, 12) vs printed reduced (6, 18) →
   **match? False**; printed rows 6 vs full rows 36. Column totals do agree (both
   |I_A| m_B ℓ_B + m_A ℓ_A |I_B| over R) — the divergence is in the row/identity side.
3. **Length/type check of "c[𝒥] ∈ C(H_X[𝒥]) by construction".** |𝒥| = |G_AB|(|I_A| ℓ_B m_B
   + |I_B| ℓ_A m_A). Printed (P-X) physical columns = |G_AB|(|I_A| m_B + m_A |I_B|)
   (each R-column expands by |G_AB|) — **≠ |𝒥| unless ℓ_A = ℓ_B = 1**. The corrected
   (D-X) physical columns = |G_AB|(|I_A| ℓ_B m_B + m_A ℓ_A |I_B|) = **|𝒥| exactly**
   (numeric bookkeeping: |𝒥| = 240, printed = 96, corrected = 240 → corrected == |𝒥|?
   **True**). So as printed, the sentence is not even type-correct (vector length ≠
   column count) whenever ℓ_A or ℓ_B exceeds 1; with P5's correction it type-checks.
   Given ℐ ⊇ supp(c) (the natural reading of "incident": every 𝒥-coordinate of a
   nonzero c-position is included), the identity H_X[:,𝒥]·c[𝒥] = H_X·c = 0 then holds
   — but the phrase's exact index-level meaning is left as U2.
4. **The final zero-extension step does not follow from any of the above.** From
   c[𝒥] ∈ C(H_Z[𝒥])^⊥ = rowspace(H_Z[𝒥]) one needs: the 𝒥-zero-extension of every row
   of H_Z[𝒥] lies in rowspace(H_Z^full). Since H_Z[𝒥] (= P-Z = reduced-LP pattern) is
   **not** a submatrix of H_Z^full (rows/identities differ — §5.4), this embedding is
   not a restriction property and is not established anywhere in the printed proof.
   **Unresolved identification step U1 (core of M1).**

### 5.5 Full checklist (transposes, signs, tensor factors, rows, cols, index order)

| Check | Full printed | Full corrected | Reduced printed | Reduced (D-X)/(D-Z) |
|---|---|---|---|---|
| ⊤ block 1 H_Z | MISSING ✗ | present ✓ | present ✓ | present ✓ |
| ⊤ block 2 H_Z | MISSING ✗ | present ✓ | present ✓ | present ✓ |
| sign H_Z block 2 | − ✗ | + ✓ | + ✓ | + ✓ |
| sign H_X block 2 | − ✓ | − ✓ | − ✓ | − ✓ |
| tensor factors H_X | boldA⊗I_{m_B}, I_{m_A}⊗boldB ✓ | same ✓ | ℓ_B/ℓ_A MISSING ✗ | I_{ℓ_B m_B}, I_{m_Aℓ_A} ✓ |
| tensor factors H_Z | I_{n_A}⊗boldB, −boldA⊗I_{n_B} (n undefined) | I_{m_A}⊗boldB^⊤, boldA^⊤⊗I_{m_B} | I_{\|I_A\|}, I_{\|I_B\|} ✓ pattern | I_{m_Aℓ_A}, I_{ℓ_B m_B} |
| rows H_X blocks | m_A m_B ℓ_Aℓ_B both ✓ | same ✓ | m_Aℓ_A m_B vs m_A m_Bℓ_B ✗ (ℓ_A≠ℓ_B) | equal ✓ |
| rows H_Z blocks | equal under n:=m ✓ | m_A m_B·2n ✓ | \|I_A\|\|I_B\| both ✓ | m_A m_B ℓ_Aℓ_B both ✓ |
| cols (H_X = H_Z) | 2 m_A m_B·2n ✓ | 2 m_A m_B·2n ✓ | cols(H_X^r) = \|I_A\|m_B+m_A\|I_B\| ≠ cols(H_Z^r) = \|I_A\|m_Bℓ_B+m_Aℓ_A\|I_B\| **unless ℓ=1** ✗ | cols agree ✓ (= \|𝒥\|/|G_AB|) |
| index order [A,B]/[B,A] | as Def 2.10 ✓ | as Def 2.10 ✓ | as Def 2.10 ✓ | as Def 2.10 ✓ |
| E7 ordering (s ↔ λ) | caveat applies | caveat applies | caveat applies | caveat applies |

Note the extra internal defect surfaced by the checklist: the printed reduced pair's own
H_X and H_Z have **different column counts** unless ℓ_A = ℓ_B = 1 (cols(P-X) = |I_A|m_B +
m_A|I_B| vs cols(P-Z) = |I_A|m_Bℓ_B + m_Aℓ_A|I_B|), so as printed it is not a
well-defined CSS pair over a common length in general. With P5's correction both equal
|𝒥|/|G_AB| ✓.

## 6. The undefined n_A and n_B

Evidence from the surrounding source (no invented definitions):

1. Def 2.10 (p.6): n_A, n_B = column counts of A ∈ Mat_{m_A×n_A}, B ∈ Mat_{m_B×n_B};
   they appear as I_{n_A}, I_{n_B} in H_Z — the exact syntactic pattern the Thm 3.8 H_Z
   line copies.
2. Thm 3.8 statement (p.12): A ∈ Mat_{m_A}(F_q[G_A]), B ∈ Mat_{m_B}(F_q[G_B]) — square;
   only m_A, m_B are bound. Text-layer audit (Part A): "InA"/"InB" occur exactly once
   each on p.12 — solely in the H_Z line; the same line's H_X uses I_{m_A}, I_{m_B}.
   Pages 11 and 13 contain no n_A/n_B (Notation 3.6 and Lemma 3.7 use m only).
3. Dimension forcing: for the printed H_Z to have equal block rows and total columns
   matching H_X (both required for any CSS pair of the Def 2.10 shape):
   - block rows equal: n_A·ℓ_A m_B ℓ_B = m_A ℓ_A ℓ_B·n_B ⇒ n_A m_B = m_A n_B;
   - total cols = H_X cols: ℓ_Aℓ_B(n_A m_B + m_A n_B) = 2 m_A m_B ℓ_A ℓ_B ⇒
     n_A m_B + m_A n_B = 2 m_A m_B;
   solving: n_A m_B = m_A n_B = m_A m_B ⇒ **n_A = m_A, n_B = m_B** (unique).
   Independently, E6/Def 2.10 pattern requires boldB's physical row count n_B|G| with
   boldB giving m_B|G| ⇒ n_B = m_B, likewise n_A = m_A.
4. Corroboration: H_X on the same printed line uses I_{m_A}, I_{m_B}.

**Conclusion:** the only source-consistent reading is the square-case substitution
n_A := m_A, n_B := m_B — a carry-over of Def 2.10's subscripts that the theorem never
re-declares. This is a notational misprint (P4), not a free parameter; no alternative
interpretation (e.g. n_μ = column counts |I_μ| of the reduced matrices) is compatible
with items 3–4, and none is attempted.

## 7. Findings, separated as instructed

### 7.1 Confirmed source misprints (printed text ≠ any valid reading)

- **P1.** Thm 3.8 full H_Z block 1: `I_{n_A} ⊗ (I_{ℓ_A} ⊗ B♯)` — missing ⊤ (references
  Prop 2.9 (2.5) and Def 2.10 both print (B-side)^⊤).
- **P2.** Full H_Z block 2: `−(♯A ⊗ I_{ℓ_B}) ⊗ I_{n_B}` — missing ⊤.
- **P3.** Full H_Z block 2: extra minus (references print plus/concatenation only).
- **P4.** Symbols n_A, n_B used in H_Z, never defined in the theorem (§6; forced
  n_A = m_A, n_B = m_B).
- **P5.** Reduced H_X[𝒥] identities I_{m_B}, I_{m_A} must be I_{ℓ_B m_B}, I_{m_A ℓ_A}
  (two independent derivations agree: column restriction of the corrected full pair (§5.1)
  and Def 2.10 pattern of the reduced LP (§5.2); as printed, block rows are unequal for
  ℓ_A ≠ ℓ_B, columns are incompatible with |𝒥|, and cols(H_X[𝒥]) ≠ cols(H_Z[𝒥]) unless
  ℓ_A = ℓ_B = 1).

P1–P3 are exactly the three discrepancies confirmed in Part A; P4–P5 surface from the
dimension/derivation work of this part.

### 7.2 Mathematically derivable corrections (unique, from Def 2.10 + hypotheses; not applied to any file)

- **C1 (full H_Z):**

      H_Z^corr = [ I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯)^⊤ , (♯A ⊗ I_{ℓ_B})^⊤ ⊗ I_{m_B} ]

  obtained from Def 2.10's [I_{n_A} ⊗ (B-side)^⊤, (A-side)^⊤ ⊗ I_{n_B}] with
  B-side ↦ boldB, A-side ↦ boldA, n_A := m_A, n_B := m_B. Uniqueness: the references
  agree with each other (Part A), the substitution n := m is forced (§6), and E6 pins
  boldA/boldB. CSS: H_X (H_Z^corr)^⊤ = 0 identically (§3.1, numeric ✓).
- **C2 (reduced H_X):** H_X[𝒥]^corr = [♯A[I_A] ⊗ I_{ℓ_B m_B}, −I_{m_A ℓ_A} ⊗ B♯[I_B]] —
  agrees across both derivations (§5.1–5.2) and matches |𝒥| in columns and full rows.
- **C3 (n_A, n_B):** read as m_A, m_B (§6).
- **C4 (reduced H_Z):** the printed (P-Z) is already the Def 2.10 pattern of the reduced
  LP — no correction to the pattern itself; but it must NOT be described as a column
  restriction of the full H_Z (rows/identities differ, §5.4) — the proof text does not
  claim otherwise ("Considering LP(♯A[I_A], B♯[I_B]) with …"), and this part does not
  conflate the two.

No source or manuscript file was edited; corrections are stated only in this document.

### 7.3 Unresolved identification steps (neither proved nor needed to be resolved here)

- **U1 (core of M1).** 𝒥-zero-extension of rowspace(H_Z[𝒥]) ⊆ rowspace(H_Z^full) —
  asserted by the proof's one-line zero-extension sentence; H_Z[𝒥] is not a submatrix
  of H_Z^full (§5.4), so the claim requires an argument that does not exist in the
  printed text. Not established here.
- **U2.** Exact index-level meaning of "columns incident to nonzero elements of c" and
  of 𝒥: the |𝒥_μ| = |G_AB||I_μ| equation forces the expansion reading used in §5, but
  the later "[2m_Am_B] \ 𝒥" (no |G|, no n) is at a different granularity than |𝒥|
  (which carries |G_AB| factors); the two printed descriptions cannot both be literal
  at physical granularity for |G_AB| > 1. Recorded, not resolved (belongs to the
  identification part).
- **U3.** The explicit coordinate permutations P, P' of E7 (bold ↔ physical ordering,
  s ↔ λ) — required for entrywise identification, not for any claim in this part.
- **U4.** The symmetric sentence ("c ∈ C(H_Z) … belongs to C(H_X)^⊥") inherits U1–U3.
- **U5.** Lemma 3.7 hypotheses for the reduced pair (full column rank of ♯A[I_A],
  B♯[I_B] from "at most d₀−1 columns") — the gate analysis is Part E; not attempted
  here per instruction.

### 7.4 Implications for the proof of the distance bound

- **As printed, the proof does not go through:** the printed full H_Z is not CSS
  (§3.1), so it cannot define LP(A,B); the printed reduced H_X is ill-formed for
  ℓ_A ≠ ℓ_B and length-incompatible with c[𝒥] (§5.4); cols(H_X[𝒥]) ≠ cols(H_Z[𝒥]) in
  general. These are repairable at source level (P1–P5, C1–C3).
- **With C1–C3 applied in the reader's mind,** the algebraic spine of the proof is
  restored for the steps that only involve H_X and the reduced pair: H_X^corr = printed
  H_X (equal), H_X[𝒥]^corr = restriction = Def 2.10 pattern, and Lemma 3.7 would give
  C(H_X[𝒥]) = C(H_Z[𝒥])^⊥ for the reduced pair **if** its hypotheses hold (U5, Part E).
- **The bound still does not follow:** the two final conclusions (zero-extension both
  ways) depend on U1–U4, which remain unestablished; nothing in this part establishes
  them. Accordingly: **the general distance bound D ≥ ⌊d₀/|G_AB|⌋ is NEITHER proved
  NOR disproved by Part B** (standing constraint observed; finite algebraic checks
  above are existence proofs about these formulas, not about the bound).
- Prior audit results are unchanged and preserved (no artifact modified).

## 8. Verification record (this part)

- Inline numeric suite (q = 7, seed 3007, m_A=2, m_B=3, ℓ_A=2, ℓ_B=3, |I_A|=2,
  |I_B|=3): CSS printed FAIL (nnz 1031), CSS corrected PASS (nnz 0); restriction
  identities (D-X) both blocks True; printed reduced shapes/rows mismatched (12,6)/(18,6)
  vs (36,18)/(36,12), rows 12≠18; H_Z restriction (36,12) vs printed (6,18);
  |𝒥| = 240 = corrected columns, printed 96. All outputs quoted verbatim in §3.1, §5.1,
  §5.4. No files created other than this one.

## 9. Final status: PARTIAL

- **Established (PASS components):** all three full-H_Z discrepancies isolated with
  algebraic consequences (printed pair fails CSS — proved and numerically confirmed;
  corrected pair satisfies CSS — proved and numerically confirmed); unique correction
  C1 derived from Def 2.10; n_A/n_B resolved as forced substitution (§6); printed
  reduced H_X shown NOT to be the stated column restriction, with the correct
  restriction derived and cross-confirmed by a second independent derivation (P5/C2);
  printed reduced H_Z identified as the Def 2.10 pattern of the reduced LP and shown
  NOT to coincide with the full pair's restriction; |𝒥| length bookkeeping resolved.
- **Not established (why not PASS):** the bridge from the reduced pair back to the full
  pair — U1 (zero-extension embedding), U2 (index-level meaning of 𝒥 vs [2m_Am_B]),
  U3 (coordinate permutations) — is exactly the identification the proof needs and it
  remains open; U5 (Lemma 3.7 gate) is deferred to Part E.
- **Not BLOCKED:** every question this part was asked has a definite answer; the open
  items are properly-scoped subsequent work, not impediments.

**STOP** — Part C not started; source PDF and all prior artifacts untouched.
