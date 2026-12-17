# RESULTS_LOG.md — record of completed work, verification results, unresolved issues

## Session 1 — original paper read
- Extracted full text of "Dihedral Quantum Codes" (arXiv:2310.15092v3) → extracted_text.txt (19 pp).
- Structure captured: §1 Intro; §2 Preliminaries (2.1 classical, 2.2 CSS, 2.3 group codes,
  2.4 lifted product); §3 (3.1 dimension formula Thm 3.3; 3.2 induced codes Thms 3.4–3.5;
  3.3 distance bound Lem 3.7/Thm 3.8, Rem 3.9, Example 3.10, Tables 1–4 in appendix);
  §4 Conclusion; refs [1]–[21].
- Definition 2.10 re-read verbatim at the planning gate: H_X^♮ = [♮A ⊗ I_{m_B}, −I_{m_A} ⊗ B♮],
  H_Z^♮ = [I_{n_A} ⊗ (B♮)^⊤, (♮A)^⊤ ⊗ I_{n_B}], ♮A = [L(a_ij)^⊤], B♮ = [R(b_ij)].

## Session 2 — preliminary plan (v1) + structure check
- Literature searches run; preliminary feasibility noted: F_q[Q₈] ≅ F_q[D₈] ≅ F_q⁴ ⊕ Mat₂(F_q).
- check_q8.py written (group algebra structure probe). **Caveat (corrected later):**
  commutativity test valid (all arithmetic mod q); rank outputs were floating-point ranks of
  entry-reduced matrices — NOT valid mod-q ranks. Do not cite those rank values.
  Phase-1 script must use mod-q Gaussian elimination (P0.6).

## Session 3 — pre-approval audit (six items)

### Item 1 — distance bound (floor vs ceiling)
- pymupdf glyph extraction (rawdict): theorem statement uses LMMathExtension10 slots
  U+0016/U+0017 (only occurrence in document); proof uses explicit U+230A/U+230B (⌊⌋) twice
  (pp. 12–13). No U+2308/U+2309 (ceiling) anywhere in the document.
- 900-dpi render of the statement (bound_zoom.png): both delimiters feet-at-bottom = FLOOR.
- **RESULT: original states D ≥ ⌊d₀/|G_AB|⌋.** (Audit note: the proof's key estimate also
  works under the weaker real hypothesis w(c) < d₀/|G_AB|, which would give ⌈d₀/|G_AB|⌉ —
  recorded for completeness only.) **Per user instruction (planning gate): ceiling is
  EXCLUDED from the paper; floor is the working result; stronger bound = separate future
  work only after complete rigorous proof.** Example design: even d₀ so bound = d₀/2 exactly.

### Item 2 — group-algebra decomposition
- Rigorous proof assembled: primitive central idempotents e_χ = (1/8)Σχ(g)g (4 linear),
  e_ρ = (1−z)/2, Σ_χ e_χ = (1+z)/2, dims 1,1,1,1,4; Wedderburn–Artin; finite-field division
  algebras are fields (Wedderburn little theorem) ⇒ Mat₂(F_q). Same argument for D₈.
- Character-table correspondence specified with explicit class map:
  {1}↦{1}, {−1}↦{r²}, {±i}↦{r,r³}, {±j}↦{s,sr²}, {±k}↦{sr,sr³}; linear chars (ε,δ) match;
  2-dim rows (2, −2 at central class, 0) coincide. Tables equal ONLY under this correspondence.
- Explicit F_q-rep of Q₈: ρ(i)=[[0,1],[−1,0]], ρ(j)=[[p,q],[q,−p]], p²+q²=−1 (q=11: p=1,q=3).
- Preservation: K transport via component images (rigorous); D, sparsity, subgroup-based
  theorems NOT transported.
- Prior art: Dai–Li arXiv:2205.00435 (ℂ[D₈]≅ℂ[Q₈]); arXiv:2512.07354 (F_{q²} case);
  Willenborg arXiv:2501.01502 (classical Q_{4n} block components).

### Item 3 — Theorem 3.8 line-by-line audit (Q₈: ⟨i⟩, ⟨j⟩, Z)
- All hypotheses ✓ (indices 2·2·2=8; Z abelian; all subgroups normal — Hamiltonian;
  single double coset since ⟨i⟩⟨j⟩=Q₈; trivial intersection impossible — every nontrivial
  subgroup contains −1; G_A=Z forces G_B=Q₈; C₄∩C₄ index product 4≠8).
- Two addenda identified and sufficient (spec'd as T3a/T3b with proof obligations in plan §4):
  (A) Z-block lemma: Z central ⇒ every Z-coset block of L_G(a), R_G(b) lies in F_q[Z]
      (original's B-side block form needs centrality, not mere abelianness — imprecision
      noted; harmless for Q₈).
  (B) Single-ordering reduction: product structures L_{G_A}⊗I and I⊗R_{G_B} coexist in one
      group-element ordering iff G_AB trivial; for G_AB = Z re-derive directly on the true
      code's matrices in the Z-coset basis — all original steps then apply verbatim.
- Remaining steps (support bookkeeping |I_µ| ≤ |G_AB|·w(c); column independence via d₀;
  Lem 3.7; extension by zeros; symmetric Z-side) ✓. Floor enters only via hypothesis.

### Item 4 — code length (derived from Def. 2.10, step-by-step at planning gate)
- ♮A ∈ Mat_{m_A|G|×n_A|G|}, B♮ ∈ Mat_{m_B|G|×n_B|G|};
  H_X = [♮A ⊗ I_{m_B}, −I_{m_A} ⊗ B♮] ∈ Mat_{m_A m_B|G| × (n_A m_B + m_A n_B)|G|};
  H_Z = [I_{n_A} ⊗ (B♮)^⊤, (♮A)^⊤ ⊗ I_{n_B}] ∈ Mat_{n_A n_B|G| × (n_A m_B + m_A n_B)|G|};
  columns agree (CSS) ⇒ **N = (n_A m_B + m_A n_B)|G| = 2m²|G|** (square) = **16m²** for Q₈
  → 16, 64, 144, 256, 400. Cross-check vs original Table 1: 2m²·180 = 360m² → 360, 1440,
  3240, 5760, 9000 ✓ matches their table exactly. Values confirmed.

### Item 5 — literature & novelty (+ dataset verification, planning gate)
- Metadata verified (arXiv/HAL): base paper (J. Algebra Appl., DOI 10.1142/S0219498825410282);
  Lin–Pryadko PRA 109, 022407 (2024)/arXiv:2306.16400; Wang–Lin–Pryadko arXiv:2305.06890;
  Willenborg arXiv:2501.01502; Sales-Cabrera et al. arXiv:2512.07354; Grassl et al.
  arXiv:2412.09695; Bag–Panario arXiv:2412.13616; Dai–Li arXiv:2205.00435; mitten codes
  arXiv:2607.28795; Hirasaki–Lee arXiv:2607.28621; Panteleev–Kalachev (base refs [14,15]).
- Searches run (six queries; recorded): "quaternion group Q8 quantum error correcting code
  lifted product"; "quantum codes from non-abelian group algebras Q8 quaternion";
  "'quaternion group' CSS quantum code group algebra dimension formula distance";
  "quantum MDPC codes nonabelian group algebra quaternion Q8 lifted product arxiv";
  "'quaternion' 'lifted product' CSS quantum code Q8 construction"; "quantum MDPC codes
  non-abelian quaternion group Q8 arxiv 2025 2026". Result: no Q₈ LP-CSS theory paper
  found. **Verified search, not proof of absence** — systematic sweep = Phase 0 (P0.1).

#### Dataset audit — CORRECTED at planning gate (supersedes the first pass below)
- Source: github.com/QEC-pages/2BGA-codes (re-cloned), archives nonabelian.zip/abelian.zip.
- Convention (README verbatim): row = [ℓ, m, k, d, [a-indices], [b-indices]]; m = group number
  **in the GAP Small Groups Library**; indices in GAP default element order; a = 1+Σg_i,
  b = 1+Σg_j; **n = 2ℓ** (README + kd.sh); field GF(2) (2BGA.gap `F := GF(2)`); column 2 = GAP id
  confirmed by 2BGA.gap `ss := IdSmallGroup(grp)[2]`.
- **CORRECTION to our first pass: Q₈ = SmallGroup(8,4), NOT (8,5).** Verified against four
  independent sources: Groupprops "Quaternion group" (GAP ID (8,4), SmallGroup(8,4) example);
  Groupprops "Elementary abelian group:E8" (**GAP ID (8,5) = C₂³**); GAP forum archive
  ("SmallGroup(8.5) is the elementary abelian group of order 8"); Jack Schmidt GAP transcript
  (`StructureDescription(SmallGroup(8,4)); "Q8"`, `IdGroup(DihedralGroup(8)); [8,3]`);
  pGroupCohomology docs ("SmallGroup(8,3), which is the Dihedral Group of order 8").
  Final GAP order-8 numbering: (8,1)=C₈, (8,2)=C₄×C₂, **(8,3)=D₈, (8,4)=Q₈**, (8,5)=C₂³.
  (Our earlier (8,5)=Q₈ was GAP-3-catalogue/Hall-Senior numbering — conflated, now fixed.)
- Other ids verified: order 10: (10,1)=D₁₀, (10,2)=C₁₀ (Groupprops "Groups of order 10" table);
  order 12: (12,1)=Dic₁₂, (12,2)=C₁₂, (12,3)=A₄, (12,4)=D₁₂, (12,5)=C₆×C₂ (Groupprops table +
  Schmidt `SmallGroupsInformation(12)` transcript).
- **Archive partition consistency check PASSED**: order 8: abelian.zip ids {1,2,5} = {C₈,C₄×C₂,C₂³},
  nonabelian.zip ids {3,4} = {D₈,Q₈}; order 10: {2}={C₁₀} vs {1}={D₁₀}; order 12:
  {2,5}={C₁₂,C₆×C₂} vs {1,3,4}={Dic₁₂,A₄,D₁₂}; order 16: 5 vs 9 (total 14 ✓). Convention
  is internally consistent — no ambiguity remains (supersedes the "label inconsistency" note
  of the first pass, which was caused by our (8,5) error).
- **Q₈ rows = rows with columns `8 4 …`, all in nonabelian.zip** (exact files in plan §6.2):
  14 rows total, e.g. `diswtnonabelian_wt6wtL2_order8_k4.txt`: `8 4 4 4 [2] [2,3,7]` → [[16,4,4]]₂;
  `diswtnonabelian_wt8wtL4_order8_k6.txt`: `8 4 6 4 [2,3,5] [2,3,8]` → [[16,6,4]]₂;
  `diswtnonabelian_wt8wtL4_order8_k2.txt`: `8 4 2 4 [2,3,4] [2,3,6]` → [[16,2,4]]₂;
  plus [[16,4,3]]₂ ×2, [[16,4,2]]₂, [[16,6,2]]₂, [[16,8,2]]₂ ×2, [[16,10,2]]₂, [[16,2,4]]₂ ×4.
- **CONCLUSION: binary 1×1 Q₈ LP codes already exist in the published enumeration**
  (best: [[16,6,4]]₂, [[16,4,4]]₂). Novelty repositioned: theory + q-ary + MDPC, NOT
  "first Q₈ LP codes". D₈ rows (id 3) extracted for the future comparison table.

### Item 6 — corrected plan delivered
- RESEARCH_PLAN.md v2.1: theorem specifications with hypotheses/proof obligations (T1,
  T2a, T2b, T3a, T3b, T4), Def 2.10 N-derivation, contribution separation (known /
  transferred / new / computationally verified), scope limits, Phase-0 checklist.

### Errors & fixes this session
- pymupdf text extraction: binary/ligature issues → rawdict + `grep -a` + renders.
- check_q8.py: parse bugs fixed iteratively; structural conclusion now rests on the rigorous
  idempotent proof (Item 2), not on earlier float-rank outputs.
- fontTools could not open raw CFF → floor/ceiling resolved by high-dpi rendering instead.
- **Wrong GAP id for Q₈ (first pass said (8,5)) → corrected to (8,4) with four sources**;
  dataset conclusions of the first pass superseded by the corrected section above.
- /tmp clone wiped between sessions → re-cloned (ephemeral; re-clone if missing).

## Session 4 — Z-block lemma (T3a), accepted with corrections

- Lemma derivation accepted (conventions: (L(a))_{h,g} = a_{hg⁻¹}, (R(a))_{h,g} = a_{g⁻¹h};
  transversal T = {1,i,j,k} of Z = {1,z}, z = −1 in Q₈).
- Plan T3a corrected per user: general c ∈ F[Z] (not single ε ∈ Z); left homomorphism
  Φ(ab) = Φ(a)Φ(b); right anti-homomorphism Ψ(ab) = Ψ(b)Ψ(a) (⇔ R(ab) = R(b)R(a));
  transpose-invariance (blocks [[α,β],[β,α]] symmetric ⇒ ♮A = [L(a)^⊤] convention safe).
- **Corrected explicit example (a = 1 + i; a₁ = aᵢ = 1, all other coefficients 0):**
  cᵛᵤ = a_{uv⁻¹} + a_{uv⁻¹z}z, rows u, columns v in order T = [1, i, j, k],
  I = L_Z(1) = [[1,0],[0,1]], X = L_Z(z) = [[0,1],[1,0]], 0 = zero block:

  ```
  Phi(1+i) = [ I  X  0  0
              I  I  0  0
              0  0  I  X
              0  0  I  I ]
  ```

  **Correction to the previous report:** block (u=1, v=j) was wrongly given as X; in fact
  uv⁻¹ = 1·j⁻¹ = −j, so α = a_{−j} = 0 and β = a_{j} = 0 ⇒ block = 0 (the error was
  treating a_j as 1; a = 1+i has support only on {1, i}). All other entries re-derived
  and confirmed; spot-check (u=1, v=i): entries a_{−i}=0, a_i=1, a_i=1, a_{−i}=0 ⇒ X ✓;
  spot-check (u=i, v=k): uv⁻¹ = i(−k) = j ⇒ α = a_j = 0, β = a_{−j} = 0 ⇒ 0 ✓.

## Session 5 — dimension formula over Q₈ (derived + verified; awaiting approval)

Formula (q odd prime power, −1 = p²+r² in F_q, A: m_A×n_A, B: m_B×n_B over F_q[Q₈],
N = (n_A m_B + m_A n_B)·8, ranks over F_q):

- rank H_X = Σ_{p=1..4} rank_q[M_A^{(p)} ⊗ I_{m_B}, −I_{m_A} ⊗ M_B^{(p)}]
             + rank_q[A⁽⁵⁾ ⊗ I_{2m_B}, −I_{2m_A} ⊗ B⁽⁵⁾]
- rank H_Z = Σ_{p=1..4} rank_q[I_{n_A} ⊗ (M_B^{(p)})ᵀ, (M_A^{(p)})ᵀ ⊗ I_{n_B}]
             + rank_q[I_{2n_A} ⊗ B̅⁽⁵⁾, Ã⁽⁵⁾ ⊗ I_{2n_B}]
- K = dim LP = N − rank H_X − rank H_Z.

with M^{(p)} = [χ_p(entry)], χ_{ε,δ}: 1↦1, −1↦1, i↦ε, j↦δ, k↦εδ;
A⁽⁵⁾ = [ρ(a_ij)ᵀ] (2m_A×2n_A), B⁽⁵⁾ = [ρ(b_ij)ᵀ] (2m_B×2n_B),
B̅⁽⁵⁾: (β,β')-block = ρ(b_{β'β}) (2n_B×2m_B), Ã⁽⁵⁾: (j,i)-block = ρ(a_{ij}) (2n_A×2m_A);
ρ(i) = [[0,1],[−1,0]], ρ(j) = [[p,r],[r,−p]], ρ(k) = ρ(i)ρ(j), ρ(−g) = −ρ(g).

**CORRECTION to earlier internal note (Key Results):** the comp-5 H_Z term carries NO
factor 2. The claim "rank H_Z^{(5)} = 2·rank[I_{n_A}⊗B̅, Ã⊗I_{n_B}]" is FALSE: the
half-size bracket has no common trivial 2-slot (u carries ρ(a) in term2 but δ in term1),
and a concrete counterexample exists (q=5, rand1x1 #2: full = 3, 2×half = 4; the 2×
version would predict rZ = 8 ≠ 7 = direct). Verified formula uses the full 4n_An_B-row
matrix; 130/130 direct-vs-formula comparisons match.

Wedderburn: F_q[Q₈] ≅ F_q⁴ ⊕ M₂(F_q) (Maschke; 5 class sums; dims 1,1,1,1,2);
e_χ = (1/8)Σχ(g)g, e_ρ = (1−z)/2; ρ(F_q[Q₈]) = M₂(F_q) (I,ρ(i),ρ(j),ρ(k) independent
since p²+r² = −1 ≠ 0). F-rank vs M₂-rank: neither H_X^{(5)} nor H_Z^{(5)} is M₂-linear,
so no module-rank primitive is used — comp-5 contributions are plain F_q-ranks of the
doubled (4×-sized) matrices; rank_F = 2·rank_{M₂} applies only to genuinely M₂-linear
maps, which do not arise here.

Verification: verification/dim_formula_q8.py (+ dim_formula_run.log) — exact mod-q
Gaussian elimination, no floats. q ∈ {5,11,13,17,19}; shapes 1×1, 2×2, 3×3, 1×2/2×1,
2×1/1×2, binary-sparse; 130 cases: direct rank = component formula (rX and rZ
separately), H_X H_Zᵀ = 0 in every case; algebra checks (χ multiplicative, ρ
homomorphism, e_χ/e_ρ idempotents + orthogonality + sum 1, ρ spanning M₂) OK for all 5 q.
Hand checks: a=b=1 → (8,8,K=0); a=b=1+z → (4,4,K=8); a=i,b=1 → (8,8,K=0) ✓.

OPEN gaps: (i) prime-power q (GF(p^k)) untested — script covers primes only;
(ii) explicit change-of-basis S not written out (existence rigorous via Wedderburn +
Schur/Burnside; R-side transpose forced by anti-homomorphism); placement-level
identities verified computationally, symbolic writeup pending; (iii) char 2 excluded.

## Session 6 — M2-component basis pinning (H_X + H_Z), exact entry-wise forms

The Wedderburn component blocks are now derived with explicit bases (script
verification/m2_component_hx.py + m2_component_hz.py, logs alongside). Key results:

- Explicit decomposition: S = [char vectors | O_g = e_g - e_{-g}] (8x8); transport
  T: odd coords -> matrix units (T columns = vec(2 rho(g))); slot u = matrix-row
  (L-slot), slot w = matrix-col (R-slot).
- Exact operator identities (proved by index computation): L(a)^T = L(a^iota) in the
  group basis (a^iota = sum a_g g^{-1}); R(x)^T = R(x^iota); rho(x^iota) = J rho(x)^T J^{-1};
  rho(x^iota)^T = -J rho(x) J; J(-J rho J)J^{-1} = rho.  J = rho(i).
- H_X component (approved): raw = [rho(a^iota) (x) I, -I (x) rho(b)^T]; the proposed
  [A5 (x) I, -I (x) B5], A5=[rho(a)^T], is EXACT after the unique twist J on the u-slot.
- H_Z component (this session): raw term1 = I (x) (-J rho(b) J) [group-basis transpose
  of R(b)], raw term2 = Atilde (x) I (untransposed, exact). The proposed
  [I_{2nA} (x) Bbar, Atilde (x) I_{2nB}] is EXACT after J on the **w-slot** — NOT the
  H_X twist. Schur uniqueness: H_X forces P ~ J^{-1} (x) I, H_Z forces P ~ I (x) J^{-1};
  no single basis change serves both matrices (J not scalar). Ranks identical across
  all variants (verified: 4/4/4, 15/15/15, 8/8/8 at q=5,13) so the rank-level dimension
  formula is unaffected; CSS orthogonality remains verified in the raw g-basis.

OPEN: assembly equalities confirmed by exact computation on tested shapes
(q in {5,13}; 1x1, 2x2, 1x2/2x1) — analytic chain given in the derivation; prime-power q
still untested; no simultaneous single-basis form for H_X and H_Z (proven impossible).

## Session 7 — complete Q₈ LP dimension formula: proof assembly (derived + verified)

Task: prove the full formula from the approved inputs (4 linear-character
components + H_X^(5) + H_Z^(5) derivations), items 1–5; no distance, no
manuscript. Analytic content delivered in the derivation; computational
support in `verification/dim_formula_proof.py` (log:
`verification/dim_formula_proof.log`).

- **[1] Invertible block decomposition:** Wedderburn F_q[Q8] ≅ F_q⁴ ⊕ M₂(F_q);
  S (4 char columns + O_g = e_g−e_{−g} columns) invertible (char table rank 4,
  odd basis rank 4, direct sum → rank 8); every entry operator of H_X, H_Z is
  one of L(x), R(x), L(x^ι), R(x^ι) (group-basis transposes = iota) — all four
  are F_q[Q8]-module endomorphisms, hence simultaneously block-diagonalized by
  the SAME pair U = D·S⁻¹ (row g-slots), V = S·D⁻¹ (col g-slots), D = I₄⊕T.
  U H V = ⊕_{p=1..5} H^(p) exactly (off-component blocks vanish).
- **[2] Rank additivity:** two-sided invertible equivalence + block-diagonal ⇒
  rank H = Σ_p rank H^(p); extracted blocks summed == direct rank for both
  matrices (checked entrywise/rank-wise, all instances).
- **[3] Separate twists:** scalar comps entrywise == approved χ-formulas with
  NO twist (χ(g⁻¹)=χ(g) since χ(−1)=1); M₂: raw H_X = [ρ(a^ι)⊗I, −I⊗ρ(b)ᵀ],
  raw H_Z = [I⊗(−Jρ(b)J), ρ(a)⊗I]; J on u-slot (rows+cols, both registers)
  turns raw H_X into proposed exactly; J on w-slot turns raw H_Z into proposed
  exactly; CROSS application fails (w-twist wrong for X, u-twist wrong for Z)
  → no common twist required or possible; each twist is a two-sided similarity
  ⇒ rank-neutral (Schur: unique up to scalar per matrix).
- **[4] K:** N = (n_A m_B + m_A n_B)·8 from Def 2.10 shapes; CSS counting
  (abelian by Prop 2.9, generators independent ⇒ |Stab| = q^{rX+rZ}) ⇒
  **K = N − rank H_X − rank H_Z**; verified against explicit nullspace of the
  ORIGINAL H_Z: dim ker H_Z = N − r_Z, K = dim − r_X (equal in all instances;
  K = 0,0,8,8,8 for the five shapes at both q).
- **[5] CSS orthogonality:** analytic = Prop 2.9 (index proof reproduced:
  X1Z1ᵀ + X2Z2ᵀ blocks = L(a)ᵀR(b) − R(b)L(a)ᵀ = 0 by Prop 2.4); computational
  = H_X H_Zᵀ == 0 on the ORIGINAL matrices, all instances. Negative control:
  after the rank-transforms the pairing has nnz 16–530 > 0 in all 10 instances
  → orthogonality is NOT inherited through component transforms; never assumed
  there (twists are rank devices only).
- Verification: `python3 verification/dim_formula_proof.py` → exit 0,
  ALL CHECKS PASSED; 10 instances (q ∈ {5,13} × shapes 1×1, 2×2, 1×2/2×1,
  2×1/1×2, 3×2/2×3); checks A1–A5 (S, Wedderburn, even=diag χ for all four
  operator types, 4 odd-block claims, J-identities), B1–B3, C1–C4, D1–D2, E1.
- Gaps (stated in derivation): analytic argument covers all odd q;
  proof-support computation covers q ∈ {5,13} (rank-equality breadth q ∈
  {5,11,13,17,19} from dim_formula_q8, 130/130); entrywise identities verified
  on test instances, not machine-proven for all A, B, q; Def 2.10 transcription
  from PDF cross-checked against extracted text + Prop 2.9 orthogonality
  (structural consistency). Distance excluded by instruction.
- **Correction (user-flagged, applied):** the original Lemma 3 justification
  "L(x) is left multiplication ⇒ F_q[Q8]-linear" was wrong — L(x) is
  left-module-linear only for x ∈ Z(F_q[Q8]) (R(x) always is). Replaced by the
  central-idempotent projector argument: for central e, P_e = R(e) = L(e) is a
  projector; L(x)R(e) = R(e)L(x) (both send v↦(xv)e); R(x) commutes with P_e
  since xe = ex; hence L(x), R(x), L(x^ι), R(x^ι) each preserve every component
  V_e = im P_e (dims 1,1,1,1,4) ⇒ simultaneous block decomposition for both
  H_X and H_Z in one basis. Conclusions unchanged: S, T, U, V, rank
  additivity, separate J-twists (u for X, w for Z), the formula, K,
  orthogonality all stand — no mathematical error in the formula was revealed.
  New check A6 (projector facts) added to dim_formula_proof.py; full re-run
  exit 0, ALL CHECKS PASSED (log regenerated).

## Session 8 — Task 11: Q₈ transfer of Thm 3.8 distance bound (verdict: PARTIAL)

Analytic line-by-line rebuild of the Theorem 3.8 proof for G_A=⟨i⟩, G_B=⟨j⟩, H=Z={±1}.

- **Parts A–D hold:** hypotheses ✓ (proper subgroups, H abelian central, indices 2·2·2=8,
  transversal T={1,i,j,k}, (t,u)↦tu product form ✓); explicit H-blocks derived:
  ℓ_a(t'←t)=a_{t t'^{-1}... } (left mult, t-slot), ρ_b(u'←u) (right mult, u-slot), entries in
  F_q[H], Φ homomorphism / Ψ anti-homomorphism ✓; **four flatten identities verified** (mod q,
  m=1 and m=2): X-reg1 = σ-conj·flat_{G_A}(A) (σ swaps ±1), X-reg2 = −flat_{G_B}(B),
  Z-reg2 = flat_{G_A}(A^T), **Z-reg1 = flat_{G_B}(B)^T** (correction: NOT flat(B^T) —
  caught numerically; hand-derivation had inverted the u-argument);
  reduced column counts ≤ 2w_H < d₀ ⇒ independence ⇒ dim C(red)=0 ⇒ Lemma 3.7 applies
  (blocks over abelian F_q[{±1}]; Q₈ nonabelian nature bypassed — ambient codes are C₄'s);
  reduced K=0 ⇒ c[I] ∈ rowspace(LP-built Z-reduced) in its own coordinates.
- **OBSTRUCTION at the final "extension by zeros" step (exact location found):** the
  X-reduction selects register-1 columns by c¹ (A-structure: (j,t)-support) but the Z-reduction
  must select them by (μ,u)-support (B-structure) — crosswise. (i) H_Z[I]:=LP-built-Z lives in
  coordinates J≠I (register-wise counts 2m_A|Ĩ_B| vs 2m_B|Ĩ_A|), so c[I]⊥ker(LP-Z) is not the
  physical ⟨c,z⟩ inner product; (ii) H_Z[I]:=H_Z[:,I] is NOT CSS — computed:
  H_X[:,I]H_Z[:,I]ᵀ entry = (ℓ)_{t̃,t}(ρ^T)_{ũ,u}·([t̃∈Ĩ_A']−[ũ∈Ĩ_B']) ≠ 0 for partial
  selections (full pair: ✓ orthogonal, Prop 2.9); (iii) zero-extension false: M=[1 1 1] over F_q,
  I={1,2}: (1,1,0)∈ext(rowspace M[:,I]) ∉ rowspace(M) (verified). T3b-O2(b) fails likewise.
- **Strongest justified:** reduced-stage theorem only (statement above); D≥⌊d₀/2⌋ for Q₈
  remains OPEN (no code-level counterexample; gap is in the transfer proof, not the bound);
  repair needs a column-alignment/connectedness lemma (Pryadko–Lin [12] route) — not present
  in extracted text. RESEARCH_PLAN §3-(v) "extension by zeros ✓" and T3b O3 not confirmed by
  the rebuild; recommend recording the gap (T3a/T3b addenda still needed for Parts B–C).
- Computational checks (supplementary, NOT proof): subgroup/coset/product checks ✓; four
  flatten identities ✓ (3 seeds); full H_XH_Zᵀ=0 ✓ vs partial [:,I]-pair ≠ 0 ✓;
  extension counterexample ✓. All exact mod q=5.

## Session 9 — Task 12: physical-coordinate alignment audit (Q₈)

**VERDICT: ALIGNMENT PROVED** (under the only well-typed, Def-2.10-consistent reading) —
but the zero-extension implication, which the alignment exists to serve, still FAILS with
Q₈-specific examples, so the Task-11 proof gap is CONFIRMED and now isolated to exactly one
step. Task 11 refined: its "crosswise J≠I" and "reduced K=0" obstacles were artifacts of a
row-restricted misreading of `Z[I]` — under the columns-only reading those dissolve; the
sole surviving gap is zero-extension.

- Sources: Def 2.10 (935–998), Def 2.3/Prop 2.4/Lem 2.7 (196–340; L(a)_{g,h}=a_{g h⁻¹},
  R(b)_{g,h}=b_{h⁻¹g}, L(a*)=L(a)ᵀ), Thm 3.8 proof (1465–1545).
- Scripts: `verification/alignment_audit.py` (audit; exit 1 = expected findings),
  `verification/alignment_followup.py` (witnesses). Exact F_q, q=5.
- **Convention fix:** audit originally built Lreg with a_{g⁻¹h}; Def 2.3 requires a_{g h⁻¹}.
  Fixed in Lreg/Lreg_g/Lreg_D (Rreg was already correct). All headline results were obtained
  on central a (a=1+z, a=1+z) where the two conventions coincide — unaffected; non-central
  variant-sweep rows re-run after the fix (CSS now passes for all 6 pairs).
- **Part A (indexing):** g = (t,u,h), t∈{1,i}, u∈{1,j}, h∈H — bijective (4·2·2=8);
  8 H-blocks × 2 positions = 16 disjoint column labels; F_q[H]-col ↔ physical bijection.
  Surrogate H_X built from sharp-A/B-sharp blocks == physical H_X (3 instances, exact);
  surrogate H_Z == physical H_Z (3 instances, exact, Def-consistent orientations:
  reg1 = B-sharpᵀ-slot, reg2 = A-sharpᵀ-slot).
- **Part B:** under the columns-only reading (rows all kept, columns Î⊆[16]),
  LP-built Z[I] = physical H_Z[:,I] EXACTLY — alignment holds. Row-restricted reading
  (alternative parse) is ill-typed: rows 2|I_A||I_B| vs physical 8 (e.g. 2×8 rank 2 vs
  8×8 rank 3) — rejected. Literal proof formula "B♯ ⊗ I" (no transpose) ≠ Def's
  I⊗B♮ᵀ for non-symmetric b: b=1+j at (u,u')=(1,j): literal b_{j⁻¹}=b_{−j}=0 vs
  physical b_j=1 — transcription slip, flag only.
- **Part C (N&S):** (all-vectors) ext(rowspace(M[:,I])) ⊆ rowspace(M); (specific, given
  witness y₀) c ∈ rowspace(M) ⟺ ∃k ∈ ker(M[:,I]ᵀ): c[Iᶜ]=(y₀+k)ᵀM[:,Iᶜ].
  Q₈-specific failures (exact): (α) c=4δ₀+δ₁, w_H=1, IA={0}, IB=∅, Î={0,1,4,5}:
  c[Î]∈ker(H_X[:,Î]) ✓ but c[Î]∉rowspace(H_Z[:,Î]) (ranks 2 vs augmented 3) ⇒ the
  chain's premise-transfer claim "Hence c[I]∈C(H_Z[I])^⊥" FALSE; (β) zero-extension:
  v=ext((H_Z row 0)|Î)=(1,1,0,…,0): v[Î]∈rowspace(H_Z[:,Î]) but v∉rowspace(H_Z) ⇒
  implication refuted on the Q₈ instance (v not in ker H_X — honest limit noted).
  Good/bad row structure: rows of H_Z supported on I: 0–2 of 8; bad-row property is
  group-agnostic ⇒ centrality/product-form do not rescue it.
- **Part D:** explicit A,B (m=1, a=b=1+z, q=5): d₀=2, ⌊d₀/2⌋=1; reduced matrices
  H_X[:,Î] 8×4 rank 2, H_Z[:,Î] 8×4 rank 2; c[Î]∉rowspace(H_Z[:,Î]) by rank 2≠3;
  c∉rowspace(H_Z). Counterexample to the PROOF STEP, not the bound: lemma
  d₀ ≤ 2w_H(c) holds for all 14064 (Q₈) + 32 (D₄) found c; no c with w_H<⌊d₀/2⌋
  (d₀=2: none; d₀=4 variant a=1+i,b=1+j: all found c have w_H=2); premise-true c:
  16/14064, conclusion true in all 16.
- **Part E (dihedral):** D₄ instance (G_A=⟨r⟩, G_B=⟨s⟩, H={1}): CSS OK; ext-containment
  fails 32/32; premise fails for all found c; lemma d₀≤2w_H holds. Bad-row/crosswise
  structure uses only product form + abelian H ⇒ same obstruction present; no additional
  subgroup property found that justifies zero-extension (source proofs [9,12] not in
  extracted text — caveat recorded).
- Register-pure lemma PROVEN: c supported in one register + supp(c)⊆Î ⇒ a_ij or b_rs
  single-H-block-supported ⇒ d₀ ≤ 2w_H(c).
- Open: ker-restricted class (prem ⇒ concl) not refuted (16/16 held; β-witness ∉ ker);
  full K=0 instances not swept for supported-kernel obstructions.


## Session 10 — Task 13: kernel-restricted zero-extension audit (Q₈)

**VERDICT: 3 — UNRESOLVED in general (computational evidence + partial analytic proof);
NO counterexample found.** The kernel-restricted implication
[c∈ker H_X, supp(c)⊆I, c[I]∈rowspace(H_Z[:,I])] ⇒ [c∈rowspace(H_Z)]
is PROVEN analytically for m=1 with a,b∈span{1,z} (includes the main instance a=b=1+z)
and trivially for K=0 instances; exhaustively verified by complete search on every other
tested instance (m=1 sweep 416 K>0 instances × 15 special I; named non-central K>0
instances; m=2 three instances × 255 I; mA=2,mB=1 × 63 I): **0 witnesses**.
General (arbitrary a,b, all m) proof OPEN — obstruction identified (below).

- Script: `verification/kernel_restricted_audit.py`; log `verification/kernel_restricted_audit.log`
  (948 lines, exit 0, ALL CHECKS PASS). Exact F_q, q=5. Scratch: `verification/debug_char.py`.
- **What Thm 3.8 actually needs (proof quote, extracted p.13):** premise
  c[I]∈C(H_Z[I])^⊥ comes from reduced Lemma 3.7 + K=0 of the reduced LP (T12 alignment
  identifies LP-built H_Z[I] = H_Z[:,I]); then "Since c can be obtained from c[I] by
  extending it with zeroes … we have c ∈ C(H_Z)^⊥" — read with the standing hypothesis
  c ∈ C(H_X) (stated at proof start) and supp(c)⊆I, the needed implication is exactly the
  KERNEL-RESTRICTED form (task's four conditions). Paper's phrasing alone reads
  unrestricted — misleading but the kernel hypothesis is in scope. Plan §3-(v) "✓" still
  contradicted for the general case.
- **Part B (α),(β) re-verified with every membership/rank/support check (all OK):**
  a=b=1+z, d₀=2, ranks 4/4, K=8. (α) c=4δ₀+δ₁: in ker, premise3 FALSE (rank 2 vs 3),
  NOT a KR witness; refutes the restricted-code orthogonality step
  (dim ker(H_X[:,I])=3 > dim∩ = 2). (β) v=ext(H_Z row0|I): premise3 TRUE, conclusion
  FALSE, **v∉ker H_X** ⇒ refutes unrestricted only; all 8 row-extensions swept:
  0 nontrivial bad extensions lie in ker H_X (4 zero skipped).
- **Part C search principle (proved):** failure ⟺ ∃special I, r∈R:=rowspace(H_Z):
  c=D_I r ∈ ker H_X∖R (then all four hypotheses hold w.r.t. I(c); conversely any witness
  arises so with I=I(c)); per-I test Λ=null(H_X D_I B), fail iff rank([B|D_I BΛ])>rank B.
  K=0 ⇒ trivial (rowspace=ker). Complete results: 0 witnesses (423 instance-lines clean).
- **Validation (all OK):** (1) control — artificial CSS with planted failure (r=δ₀+δ₁+δ₈+δ₉,
  ker={v₀=v₁,v₈=v₉}); search finds it and verifies all four hypotheses ⇒ machinery sound.
  (2) exact m=1 characterization cross-validated 300/300 IN THE COMMUTING REGIME
  a,b∈span{1,z}: with masks D₁(D₂) of special I on reg0(reg1), W=D₁−D₂:
  c∈ker H_X ⟺ R(b)L(a*)Wλ=0 (Prop 2.4); c∈R ⟺ Wλ∈ker R(b)+ker L(a*);
  failure ⇒ Wλ∈ker(R(b)L(a*))∖(kerR+kerL). (3) containment lemma
  ker(R(b)L(a*)) ⊆ ker R(b)+ker L(a*) — algebraic proof (F_q[G]≅F⁴⊕M₂: linear chars
  trivial; M₂: singular ⟹ B=uvᵀ, Xu=αw₀, x=αw₀y₁ᵀ+z with zu=0) + exhaustive check on
  ALL 136,161 both-singular pairs (q=5): 0 failures.
- **Analytic subclass theorem:** for m=1, a,b∈span{1,z}: cell-masks commute with
  R(b),L(a*) (supp⊆{±1} preserves cells {t,−t}) and R(b)=R(b)ᵀ (symmetric), so the chain
  above + containment lemma ⇒ no failure ⇒ KR holds (includes main instance; hand proof:
  R={(x,x): x even}, ker H_X={c₁−c₂ odd}, masks preserve parity ⇒ c∈R).
  K=0 instances trivial. **General obstruction:** for b=1+j the mask {1,−1} does NOT
  commute with R(b) (R[1,j]=b_j≠0 crosses cells) and R(b)≠R(b)ᵀ ⇒ exact chain invalid;
  m≥2: kernel equation does not factor (L(a_ij) fails to commute with G_B-coset masks).
  General case covered by exhaustive search only (evidence, not proof).
- **Part D:** verdict 3. Distance bound D≥⌊d₀/2⌋: fully provable for instances where KR
  is proven (analytic subclass + K=0, given T11 weight chain + T12 alignment); open for
  the general class pending KR. No failure of KR found anywhere; no claim that an
  intermediate-step failure would disprove the bound (and none was found).

### Session 11 (2026-12-14) — Task 14: reduced-stage Lemma 3.7 + CSS orthogonality audit (Q8, m=1)
- Script/log: `verification/t14_restricted_css.py` (exit 0, all checks OK), `verification/t14_restricted_css.log` (135 lines).
- **Part A — restricted CSS**: exact condition `H_X[:,I]H_Z[:,I]^T=0` iff for all g,g': sum_{p in I0} L(a)_{p,g} R(b)_{p,g'} = sum_{q in I1} R(b)_{g,q-8} L(a)_{g',q-8}` (verified on all 15 I x 3 instances); 14/15 cell-I give NONZERO product (only I=full vanishes) in all 3 instances; full H_X H_Z^T=0 does NOT imply restricted (exact counterexample (alpha): I-hat={0,1,4,5}, product entry (0,0)=2 != 0); (alpha) c[I-hat] in ker (dims 2=2) but not in rowspace (aug rank 3>2), rowspace not in ker (4/8 rows); K_red=0 for 6/15 but restricted CSS holds for 0/15; no zero column of H_X => weight-1 ker vacuous (d0<=4 regime); d0 = 2, 4, 2. **Theorem 3.8's step "c[I] in C(H_X[I]) hence c[I] in C(H_Z[I])^perp" is the exact failing implication.**
- **A5 bridge (Def-2.10 mirror over G_AB vs physical columns)**: X-side mirror == H_X[:,I] for **15/15**; Z-side == H_Z[:,I] only for I=full (**1/15**) => paper's reduced system != physical restriction on Z; Def-mirror pair is CSS for all 15 but k_def != 0 everywhere (2..8; equals physical K at full I). A6: Lemma-3.7 hypothesis dim C=0 holds on **8/8 in-regime** reduced matrices (|I_A|,|I_B|<=1, d0=4) but FAILS for the main out-of-regime instance (rank-deficient; regime vacuous there).
- **Part B — Lemma 3.7**: original = SQUARE A in Mat_{m_A}(F_q[H]), B square, H abelian, dim C(A)=dim C(B)=0 => dim LP(A,B)=0. Rank-count argument for naive rectangular (n<=m and n'<=m') is INVALID: mm'+nn' >= nm'+mn' - no forced deficit. Sweep (valid shapes, neither square): **60/60 k=0** — no counterexample; square 15/15; corrected (A square OR B square) 34/34. **Proof (deliverable): Künneth over semisimple F_q[H] (char q does not divide |H|)** — LP = H_1 of tensor of two two-term complexes; full col rank => both complexes injective => H_1=0 => k=0; squareness unnecessary => rectangular Lemma 3.7 **PROVED** (hypotheses: dim C=0 i.e. expanded full col rank, H abelian, char not dividing |H|). (An earlier (2,1,1,2) counterexample attempt was invalid — shape violates n<=m.)
- **Part C chain**: premise (dim LP_red=0) broken under BOTH readings for physical matrices (K_red>0 for 9/15; Z-bridge fails; d0-independence argument does not transfer across expansion levels); kernel-restricted equivalence (T12) only needs H_X[:,I]c=0 (holds by T13), not restricted CSS => T13 witness step stands alone; gap = reduced-stage premise => c[I] in C(H_Z[I])^perp. Alternative classical argument (no CSS needed): only helps if some special I has C(H_X[I])={0} (determinantal locus, not guaranteed in d0<=4); general route = zero-dimensionality of C(H_X[I]) for ALL special I (Lemma 3.7-rect DOES deliver this — premise verified in-regime via A6), whose closure is the missing lemma.
- **Part D verdicts**: (1) restricted CSS **DISPROVED** (exact (alpha) counterexample; full => restricted fails); (2) rectangular Lemma 3.7 **PROVED** (Künneth; 109 instances agree); (3) central m=1 distance **UNRESOLVED** (open lemma identified, d0 in {2, infinity} classification recorded); (4) general Q8 bound **UNRESOLVED**.

### Session 12 (2026-12-14) — Task 15: full-column-rank criterion audit (Q8)
- Script/log: `verification/t15_full_col_rank.py` (exit 0, 53 checks OK), `verification/t15_full_col_rank.log` (376 lines).
- **Weight-counting theorem (analytic, deliverable):** dependence among columns of H_X[:,I] yields nonzero c' in ker H_X with weight <= |I|; hence **|I| < d0 => rank(H_X[:,I]) = |I|**. Structural caveat: for the weight argument's own c (supp(c) subset I) one always has d0 <= |c| <= |I|, so **|I| < d0 is impossible for the chain's c** — the counting theorem is vacuous exactly where the route needs it.
- **Criterion DISPROVED (Part A/E.1):** 113/113 admissible c (paper's w_H(c) < floor(d0/2), c in ker H_X, I = I(c)) across q in {5,7,11}, m=(1,1) central+non-central, (2,1), (2,2) had rank(H_X[:,I]) < |I|; plus 3 constructive counterexamples. Explicit primary (q=5): a = 2 + j, b = 1 + j, d0 = 4, c = (2,3,0,0,1,4,0,0 | 0...) weight 4, w_H = 1 < 2, I = {0,1,4,5} (one t-fiber), selected matrix rows show rank 3 < 4, selected-kernel vector (3,2,4,1); also q=7 (a = 6+j, kv (1,1,1,1)), q=11 (I = {2,3,6,7}, kv (1,1,1,1)). Also fails on T14's own in-regime instance a=1+i,b=1+j (d0=4: |I|=8, rank 6) and m=(2,1) (|I|=8, rank 7, d0 >= 5). For every reported c: H_Z[:,I] c[I] != 0 — the chain's selected-vector conclusion ALSO fails for these admissible c (in-regime; distinct from T13's KR condition, no contradiction with T13).
- **Structure (Part B):** g = tuh cells; fibers of the canonical t-part (resp. u-part) have size 4 (= |G|/2 because the canonical t/u-parts take 2 values each), not |G_AB| = 2 — this factor-2 gap is why w_H < floor(d0/2) does not control |I| (|I| = 4(|I_A|+|I_B|), reaching 8 already at w_H = 1). Within a cell, different r-slots are auto-independent (delta_sr row separation); same-slot columns are rows of L(a_ij) at the t-fiber, independent iff no left-kernel vector is supported on the fiber — not forced by the block structure (counterexamples) nor by the weight bound.
- **Part D (separate):** independent R-module construction of the LP complex (slice arithmetic, no kron): d1 = [A_nat, -B_nat] (Def 2.10 HX), d2 = [B_nat; A_nat] with HZ = d2^T; verified d1@d2 = 0 (uses Prop 2.4 L(a)^T R(b) = R(b) L(a)^T), dims (8mm', 8(nm'+mn'), 8nn'), Kunneth k = dim H_1 = 0 on 9 fresh full-col-rank instances (q = 5,7,11; shapes (2,3,2,3) neither square, (3,3,2,3) A square); m=1 identification HX == d1, HZ == d2^T vs build_H_gen; hypotheses: semisimple F_q[G] (char q not dividing |H| = 8), full column rank (dim C = 0), H = G abelian. Rectangular Lemma 3.7 remains PROVED (consistent with T14's 109 instances).
- **Part E verdicts:** (1) full-column-rank criterion **DISPROVED** (113/113 + 3 constructive; counting theorem vacuous for chain c); (2) rectangular Lemma 3.7 **PROVED** (independent re-derivation + fresh checks); (3) central m=1 distance **PROVED** (case analysis d0 in {2, infinity}: d0=2 => RHS=1<=D trivial; d0=infinity => K=0 => D=infinity; paper's chain never engages); (4) general Q8 bound **UNRESOLVED**.
- Approved results untouched; no manuscript drafted; no distance theorem claimed from finite searches (the 113/113 sweep is evidence for the DISPROOF direction only, anchored by explicit exact counterexamples).

### Session 13 (2026-12-14) — Task 16: repair of the rectangular Lemma 3.7 setting + independent certification of the T15 q=5 counterexample
- Script/log: `verification/t16_repair_certify.py` (exit 0, 0 FAIL), `verification/t16_repair_certify.log` (142 lines).

**Part A — repaired algebraic setting (analytic, checks computational):**
- (1) Coefficient algebra of the reduced matrices: **F_q[Z], Z = G_AB = {1,z} = <i> ∩ <j>** — four coset-block indices in Q8 (reps 1,i,j,k), two in G_A and two in G_B; L = R on F_q[Z] (commutative), verified. The paper itself confirms: "since the algebra F_q[G_AB] is commutative, we do not need to distinguish between left and right" + "Since G_ab is abelian and both matrices ... are defined over F_q[G_ab], Lemma 3.7 gives ..." (extracted_text L1465-1532).
- (2) NOT a product of scalar fields: fresh Q8 table from defining relations; 5 conjugacy classes => dim Z(F_5[Q8]) = 5; four orthogonal central primitive idempotents from the four linear characters; explicit 2-dim irrep rho: Q8 -> GL_2(F_5) homomorphism with rho(F_5[Q8]) = M_2(F_5) (rank 4) => F_5[Q8] ~= F_5^4 (+) M_2(F_5), semisimple by Maschke (5 ∤ 8).
- (3) Dimensions: full LP complex C2 = R^{n n'}, C1 = R^{n m'} (+) R^{m n'}, C0 = R^{m m'} (R = F_q[Q8]): rank over R = (nn', nm'+mn', mm'); as F_q[Z]-modules x4; over F_q x8 (m=(1,1): 8/16/8; m=(2,1): 16/32/16). Reduced: F_q[G_A]^{mA} rank 2mA over F_q[Z] (dim 4mA); C0_red rank 4 mA mB over F_q[Z] = dim 8 mA mB over F_q = full C0.
- (4) Factor complexes: A-factor RIGHT R-modules (A-natural = L(a)^T commutes with R(r), NOT with L(r) for non-central a — variance explicit), B-factor LEFT R-modules (R(b) commutes with L(r)); d2(x,y) = (x.B, A.y), d1(u,v) = A.u - v.B with explicit source/target labels; d1 d2 = 0 verified entrywise = Prop 2.4 L(a)^T R(b) = R(b) L(a)^T (fresh 20-pair check). HX is a map of LEFT F_q[Z]-modules: P_rows HX = HX P_cols (central Z-action).
- (5) ENTRYWISE identity: tensor-derived d1 == HX and d2^T == HZ as exact integer matrices under the label basis (reg0 (j,r,g), reg1 (i,t,g)) — 3 random instances, exact equality.
- (6) Kunneth conclusion k = 0 PROVED under repaired hypotheses: semisimplicity (Maschke) needed; commutativity NOT needed (right (x)_R left-module tensor); flatness/projectivity automatic; "dim C = 0" = F_q-linear expansion injective <=> factor map injective as module map. No "full column rank over the group algebra" without this meaning. The full statement extends: reduced Lemma 3.7 (H abelian) + semisimple full complex.
- T15 Part D's "Q8 abelian" phrasing CORRECTED: Q8 nonabelian; F_q[Q8] not scalar fields; only the REDUCED stage is over the abelian F_q[Z].

**Part B — independent certification (clean-room: own Q8 table from relations, own Def 2.3/2.10 builders, exact F_5):**
- a = 2*1+j, b = 1+j, c = (2,3,0,0,1,4,0,0|0_8), I = {0,1,4,5}: complete 16x16 HX, HZ printed in log; **HX HZ^T = 0** (CSS full); **HX c^T = 0**; supp(c) = {0,1,4,5} = {1,-1,j,-j} all in reg0; **w_H(c) = 1** (single block (reg0, j-slot)).
- **d0 = min{wt(v): 0≠v∈ker HX} = 4** (exact enumeration, no kernel vector of weight < 4); wt(c) = 4 = d0, floor(d0/2) = 2, w_H = 1 < 2 => admissible, in-regime.
- **HX[:,I] = [[2,0,1,0],[0,2,0,1],[0,0,0,0],[0,0,0,0],[0,1,2,0],[1,0,0,2],[0,0,0,0],[0,0,0,0]]** — matches T15 report exactly; **rank 3**; kernel vector **(3,2,4,1)** nonzero; dim ker HX[:,I] = 1 (unique up to scale).
- **HZ[:,I] c[I] = (3,2,0,0,4,1,0,0) ≠ 0**: the selected-vector conclusion FAILS; also c[I] ∈ rowspace(H_Z[:,I]) (so c is NOT a kernel-restricted witness), K = 0, c ∈ rowspace(H_Z).
- (7) Invalidated implication: the Thm 3.8 proof step "w_H(c) < floor(d0/2), supp(c) ⊆ I, c[I] ∈ ker H_X[I] hence c[I] ∈ C(H_Z[I])^⊥" — i.e. **c[I] ∈ C(H_X[I]) ⇒ H_Z[:,I]c[I] = 0** fails at an admissible in-regime instance; it also refutes the T15 full-column-rank alternative (3 < 4). Invalidates the proof step, NOT the bound D ≥ floor(d0/2).

**Part C verdicts:** 1. coefficient algebra/module formulation: REPAIRED & VERIFIED (F_q[Z] reduced, F_q[Q8] = F^4 (+) M_2 full, variance explicit). 2. rectangular Lemma 3.7: PROVED under repaired hypotheses (abelian reduced stage + semisimple full stage; squareness unnecessary). 3. T15 q=5 counterexample: INDEPENDENTLY VERIFIED (clean-room, exact). 4. general Q8 distance bound: UNRESOLVED — exact obstruction: no replacement lemma for the reduced-stage premise c[I] ∈ C(H_Z[I])^⊥ for weight-bounded c (now refuted in-regime), and T13's general no-witness step remains computational.
### Session 14 (2026-12-14) — Task 17: exact Theorem 3.8 implication audit (Q8)

- Script/log: `verification/t17_implication_audit.py` (exit 0, 13 checks OK), `verification/t17_implication_audit.log` (193 lines). Source convention enforced: **C(M) = ker(M), C(M)^perp = rowspace(M)**; exact implication = `c[I] ∈ ker(H_X[I]) ⇒ c[I] ∈ rowspace(H_Z[I])`, NOT `H_Z[I]c[I]^T = 0`.
- **Part A — interpretation corrections (all verified clean-room):**
  - (A1) `H_Z[I]c[I]^T ≠ 0` tests `c[I] ∈ ker(H_Z[I]) = rowspace^⊥`; membership is a different condition; for nonzero c[I] they are MUTUALLY EXCLUSIVE (both would give c ⊥ c ⇒ c = 0). T16's example: product ≠ 0 AND membership HOLDS simultaneously — product ≠ 0 refutes nothing.
  - (A2) T14's α (a=b=1+z, c=4δ₀+δ₁, I={0,1,4,5}): membership failure REPRODUCED clean-room, but d0(theorem) = 2 ⇒ w_H = 1 < floor(2/2)=1 is FALSE ⇒ OUT OF REGIME (premise false). T14's headline "restricted CSS disproved" tested the PRODUCT H_X[:,I]H_Z[:,I]^T = 0 (reverse inclusion rowspace ⊆ ker) on fixed I's without the weight premise — a stronger/different condition; it did NOT disprove the in-regime implication.
  - (A3) T16 q=5 example: augmented-rank test, correct orientation (c[I] stacked on top): rank(H_Z[:,I]) = 3 = rank([c[I]; H_Z[:,I]]) ⇒ **membership HOLDS** ⇒ T16's example does NOT refute the required inclusion; T16 verdicts 3/4 require correction (the T15 full-column-rank failure itself still stands).
  - (A4) Three relations distinguished on the T16 instance: product=0 ⟺ rowspace ⊆ ker (reverse); needed = ker ⊆ rowspace (membership direction); equality needs both + equal dims. Thm 3.8 needs only membership for the adaptive I.
- **CRITICAL d0 correction:** Thm 3.8 defines **d0 := min{d(C(A)), d(C(B)), d(C(A^T)), d(C(B^T))}** (factor-code distances) — NOT min-weight-ker(H_X) as Tasks 14–16 used. Recomputed throughout (`theorem_d0`). For T16's example both = 4 (so T16's regime label survives); for α both = 2; they differ elsewhere (e.g. q5-rand0: thm 8 vs HX 6).
- **Part B — exact I reconstruction:** block decomposition g = a·b·h (a ∈ ⟨i⟩-coset, b ∈ ⟨j⟩-coset, h ∈ Z; G = G_A·G_B, G_A∩G_B = Z). Paper's rule: I_A-phys = {(j,r,g) : (j, a-coset(g)) ∈ IA} with r,b,h free (each sharA column carries ℓ_B·m_B·|Z| = 4 physical columns); IB from reg1 support. **Verified: T16's I = {0,1,4,5} is exactly the paper's construction** (IA = [(0,0)], IB = ∅). Bounds: |IA|,|IB| ≤ w_H(c) ✓; reduced column counts ≤ d0−1 ✓. Paper's displayed bound |I_µ| ≤ |G_AB|w_H(c) undercounts the free-slot factor (physical |I_A| = 4 > 2) — T11's factor gap; what the proof needs (|IA| ≤ w_H < d0/|G_AB|) holds.
- **Part C — genuine in-regime counterexample search (exact F_q; 25 instances: q=5,7,11, central/noncentral, m=1 and m=(2,1); admissible c enumerated completely via block-support subspaces):** **1321 admissible c tested, 102 membership failures in 2 instances; 6 counterexamples recorded and ALL VALIDATED** (c ∈ ker H_X; 0 < w_H=1 < floor(d0/2)=2 under the theorem's d0; I from the paper's rule; premise c[I] ∈ ker(H_X[:,I]); membership fails). Instances: **q5-rand4 (6/7 fail)**, **q7-rand3 (96/114 fail)**; T16's example passes (12/12); all other m=1 (incl. q5/q7/q11 central, d0=2 → no admissible c) and all m=(2,1) (1104 c) pass. Diagnostics at failures: |I| = 8 (full side), rank(H_X[:,I]) = 5–7 < 8 (physical columns DEPENDENT — the classical-fact range |I| ≤ d0−1 = 3 is exceeded), K = 2 ≠ 0, c ∉ rowspace(H_Z) full (the theorem's final c-claim also fails there). **D(LP) = 4 ≥ floor(d0/2) = 2 at both failing instances ⇒ the theorem's STATEMENT survives even where the proof-step fails.**
- **Part D — reduced-stage rectangular lemma (kept separate from the full Q8 complex):** over F_q[Z] (abelian, Maschke): C₂ = F_q[Z]^{c_A c_B} → C₁ = F_q[Z]^{c_A r_B} ⊕ F_q[Z]^{r_A c_B} → C₀ = F_q[Z]^{r_A r_B}, d₂(x,y) = (x·B♯, ♯A·y), d₁(u,v) = ♯A·u − v·B♯ (A-factor right, B-factor left); injective factor maps (hypotheses) ⇒ d₁ injective by Künneth over a semisimple ring ⇒ H₁ = 0; squareness unnecessary. GAP CONFIRMED REAL: the classical-fact transfer to the reduced/incident columns is unjustified, the conclusion genuinely fails in-regime (Part C), and for one-sided-support c the paper's reduced H_Z[I] formula is ILL-DEFINED (|I_B| = 0 ⇒ 0-row matrix).
- **Part E verdicts:** 1. T14 disproved the product/reverse inclusion on unhyped fixed I + an out-of-regime membership failure — NOT the in-regime implication. 2. T16 example does NOT refute the inclusion (membership holds; wrong condition tested) — T16 verdicts 3/4 corrected. 3. Exact reduced-stage implication: **DISPROVED as a universal statement** (6 validated in-regime counterexamples; 23/25 instances satisfy it; caveats: I-rule calibrated on T16, one-sided degeneracy, finite search). 4. Q8 distance bound D ≥ ⌊d0/|G_AB|⌋: **UNRESOLVED** — statement held in all 25 instances but the proof's key step is refuted; obstruction = classical-fact transfer + degenerate one-sided construction. Analytic proofs (lemma, exclusivity) separated from computational evidence throughout; no manuscript text.
### Session 15 (2026-12-14) — Task 18: forensic verification of the six claimed Q8 counterexamples

- Script/log: `verification/t18_forensic_audit.py` (exit 0, 60 checks OK), `verification/t18_forensic_audit.log` (363 lines, `T18 DONE` verified). Loads T17's exact machinery (`def210`, `build_I`, `theorem_d0`, `wH`, `in_rowspace`) from the T17 definition section; **a,b recovered by exact replay of T17's rng seed 1700** — q5-rand4: a=[0,4,4,4,1,3,1,4], b=[4,4,4,2,0,1,2,1]; q7-rand3: a=[3,3,5,6,1,4,1,6], b=[3,6,2,0,1,4,1,4] (session memory's "a=1+j, b=1+z" was WRONG; six c vectors from the T17 log were correct: A-side I=[0..7], B-side I=[8..15]).
- **Part A:** T17's mutual-exclusivity claim RETRACTED — explicit isotropic example over F5: M=[[1,2],[2,4]] (rank 1, M²=0), v=(1,2)=row 1 of M: v≠0, v∈rowspace(M), Mvᵀ=(5,10)≡0, v·v=1+4=0. Three tests kept separate: (i) c[I]∈ker H_X[I] premise; (ii) c[I]∈rowspace H_Z[I] — **the only inclusion Thm 3.8 needs** (⟺ C(H_X[I])⊆C(H_Z[I])^⊥, L1492–1494); (iii) H_X[I]H_Z[I]ᵀ=0 orthogonality; H_Z[I]c[I]ᵀ=0 tests the reverse inclusion (not needed). T16 example: membership HOLDS while product ≠ 0.
- **Part B (all six: q∈{5,7}, d0=4, w_H=1, |I|=8, one-sided):** exact a,b,c printed; d₀ components q5: d(C(A))=8, d(C(B))=4, d(C(Aᵀ))=8, d(C(Bᵀ))=4 → 4; q7: 5,4,5,4 → 4; H_X cᵀ=0 verified each; paper's I rule: A-side I=[0..7] IA=[(0,0),(0,1)] IB=∅, B-side I=[8..15] IA=∅ IB=[(0,0),(0,1)]; **physical rank tests: c[I]∈ker H_X[:,I] TRUE, membership FALSE on all six** (rank H_Z[I]=6,7,7,5,5,5 < augmented 7,8,8,6,6,6); reduced sharA/Bsharp printed (2×2 over F_q[Z], e.g. sharA=[[0+4z,4+4z],[4+4z,0+4z]]); H_X^red=4×4, H_Z^red=0×4 — **sizes differ from physical 8×8/8×8 → no permutation can identify them; paper states no permutation** (grep: permutation/reorder/coordinate → 0 hits).
- **Part C:** scalar F_q column counts of reduced matrices = 4 (physical |I|=8 never substituted); sharA[I_A]/Bsharp[I_B] full column rank 4/4; **each H_X^red 4×4 rank 4 → dim C = 0 → rectangular Lemma 3.7 hypothesis HOLDS, conclusion C(H_X^red)=C(H_Z^red)^⊥ holds ({0}={0}, trivially)**; reduced equality holds on all six — trivially (both sides {0}), says nothing about physical c[I]∈F⁸.
- **Part D (one-sided, never discarded):** reduced matrices defined (H_X^red 4×4, H_Z^red 0×4); rowspace H_Z^red={0}; zero-extension of the reduced rowspace = {0} ≠ physical rowspace (rank 5–7); row(H_X[:,I])=row(H_X) only on CEX#0 (7=7), fails on other five (6,6,5,5,5 vs 7); c∈ker H_X (full) on all six. Precise gap: the proof's reduced→physical bridge is undefined for one-sided I (0-row H_Z^red, 4-dim reduced space vs 8-dim c[I]); justified interpretation = the exact physical rank test (no reduced machinery needed) ⇒ all six COUNT as proof-step counterexamples.
- **Part E (five reports):** (1) **6/6 fully valid in-regime counterexamples to the proof-step implication; 0/6 counterexamples to Thm 3.8's statement** (D ≥ ⌊d₀/2⌋ held in T17's scan). (2) Exact reduced-stage implication: HOLDS on all six — trivially ({0}={0}); not disproved there; the disproof is physical (E1). (3) Rectangular Lemma 3.7: **remains valid AND applies** (dim C=0 everywhere; conclusion holds) — neither refuted nor the culprit. (4) Failure location: **physical-reduced identification** (size mismatch, no permutation, c has no reduced counterpart) + zero-extension of the reduced rowspace ({0} vs rank 5–7) + classical-fact non-transfer (reduced scalar cols 4=d₀ borderline, yet independent; physical |I|=8 with rank 5–7 dependent) — NOT Lemma 3.7, NOT build_I. (5) General Q8 distance bound: **UNRESOLVED** — statement unrefuted, proof step refuted, identification gap is the obstruction.
(see RESEARCH_PLAN.md §10 — six items; none block approval; ceiling excluded by instruction.)
- **S16 (Task 19 — Exact Physical-to-Reduced Matrix Identification, Theorem 3.8):** source = paper's exact Thm 3.8 / Def 2.10 / Notation 3.6 (`Di heral.pdf` p.12–13, rendered `proof_p12/13.png` — supersedes OCR); script `verification/t19_identification_audit.py` + `.log` (215 lines, **13 OK / 0 FAIL**, exit 0), T17 def210 prefix + in-regime instance seed 1900 (q=5, a=[3,1,0,3,0,0,0,0] supp ⊆ G_A, b=[2,3,0,0,3,2,0,0] supp ⊆ G_B). **Part A:** dims over F_q[G_AB] and F_q with all ℓ factors: ♯A, B♯ = (m_μℓ_μ)²; boldA = ♯A⊗I_{ℓ_B} (m_Aℓ_Aℓ_B)²; HX/HZ rows = m_Aℓ_Aℓ_Bm_B, F_q rows = 8m_Am_B (m=1: 8×16) — ℓ_A,ℓ_B not omitable (they carry the free coset slots). **Part B (entrywise, explicit permutations):** g↔(pa,qa,h) with **shifted ĥ = h + qa·pa** (A-part of g = i^pa z^ĥ; j^qa conjugates i past z) — proof-form full HX == Def 2.10 HX entrywise ✓; Def-faithful HZ rewrite (transposes, no minus) == Def 2.10 HZ ✓; **PDF's full HZ line (spurious '−', missing transposes) differs from Def 2.10 in 48/128 entries → TYPOGRAPHICAL** (the reduced HZ[𝓘] line carries the transposes); corrected HX[:,I] and HZ[:,I] == physical on 4/4 index-set cases (full/empty/partial, one-sided never discarded) ✓. **Part C (no silent repair):** (1) HX[𝓘] missing I_{ℓ_B}/I_{ℓ_A} → **typo** (adding them: entrywise 4/4 + reduced-LP dims + full line above has them); (2) HZ[𝓘] = reduced LP's HZ (correct object) but ≠ HZ[:,I] — rows |I_A||I_B| vs full, ill-formed one-sided, cols(HX[𝓘])≠cols(HZ[𝓘]) unless ℓ=1 → C-equality ill-typed → **genuine gap** (bridge needs rowspace identification, unstated & false); (3) full HZ line minus/no-transposes → typo. **Part D:** six T18 examples reanalysed: all **out of regime** (a,b ∉ subgroup algebras); dims corrected==physical (8×8) but entrywise fails (32/32, 32/24 diffs) → identification FALSE off-regime; physical membership fails (ranks 6v7,7v8,5v6); corrected HX^red rank 8/8, ker=0 → **Lemma 3.7 HOLDS** on all six; → **not counterexamples to Thm 3.8 (out of regime), not to the corrected in-regime bridge; counterexamples only to an extended (arbitrary F_q[Q8]) identification claim**. **Part E (5 verdicts):** (i) displayed formulas **INCORRECT** (HX typo + HZ genuine gap + full-HZ typo); (ii) corrected restricted-matrix formula **PROVED** in-regime (analytic δ-structure + 4/4 finite), false off-regime; (iii) six = **neither** theorem nor corrected-bridge counterexamples; (iv) rectangular Lemma 3.7 **valid & applicable** (not the culprit; classical-fact |I_μ|≤w_H false — correct bound carries ℓ_μ → T11 gap confirmed on p.12); (v) general Q₈ bound D≥⌊d₀/|G_AB|⌋ **UNRESOLVED** (statement unrefuted, bridge broken as displayed, identification repaired in-regime, ℓ-gap persists). Analytic proof separated from finite computation throughout.
- **S17 (Task 20 — Rigorous Repair of the Q8 Theorem 3.8 Distance-Proof Bridge):** source = `Di heral.pdf` Def 2.10 / Notation 3.6 / Lemma 3.7 / Thm 3.8 (proof L1496–1560 re-read; rendered proof_p12/13.png); **T19 conclusions NOT assumed** — everything re-derived fresh. Script `verification/t20_repair_audit.py` + `.log` (208 lines, **52 OK / 0 FAIL**, exit 0), T17 def210 prefix + fresh in-regime instances (seed 2001: q=5, a=4+i, b=4+j; seed 2002 m=2). **Part A (physical restriction, no printed-formula reliance):** Def 2.10 derivation of H_X[:,I], H_Z[:,I] with block dims before concatenation (row sets never restricted; only columns) — corrected formulas == def210 entrywise **0 diffs at m=1 AND m=2** (block-(r,s)-level transposes; ĥ=(hh+qa·pa) mod 2), σ_A/σ_B bijections verified (8/8 = 2·2·2); column counts match |I_μ|·m·|G|/ℓ on all 5 index-set cases incl. both-empty; **restricted pairing H_X[:,I]H_Z[:,I]ᵀ = 0 FAILS for one-sided I** (Prop 2.9 only holds in full); reduced-HZ candidates: **R1 = paper's printed HZ[I] (R-1 reading B♯ᵀ[I_B]=(B♯ᵀ)[:,I_B]) ≠ physical rowspace in EVERY nonempty config** (one-sided: 0 rows vs rank 8; partial: ranks 2 vs 6; full: union rank 9 > 8) → genuine gap reconfirmed without T19; **R3 = F_q[Z]-contraction of physical along row+column Z-orbits (pattern a,a / b,b per2×2) exists and matches physical rowspace in all 5 cases** → a reduced HZ with identification EXISTS (but is not the paper's, and σ is never stated). **Part B (rectangular Lemma 3.7, NOT inferred from square):** paper's pair (L25 ℓ-corrected per T19, L26–27 R-1 reading) is **CSS-ill-typed for every config except both-full** (9-config dim table: row/col mismatches 0/0…2/1; literal L25 also col-mismatched 4 vs 8) → the proof's application to the partial/one-sided I of an actual weight-w_H vector is **not well-defined as printed**; where well-formed (full I): **CSS ✓ and LP = dim ker HX − rank HZ = 0 on 16/16 random full-column-rank pairs, square cross-check 8/8**; zero-column edges: pair ill-formed but substantive ker HX = {0} ✓; rank-deficient negative control: dim ker HX = 8 > 0 ✓ (hypothesis necessary); in-regime full instance (seed 2001): CSS ✓, LP = 0 ✓ (CSS-code dim 6 reported separately, not the lemma's quantity). **Part C (in-regime classical bound):** explicit CEX q=5, a=4+i, b=4+j: d₀=4 (ann = span{1+i+i²+i³}, both factors), c = A-side block (0,0) = u⊗δ with (4+i³)u=5u=0 ⇒ H_X c = 0, **w_H(c)=1, |I_A|=2 > 1 → |I_μ| ≤ w_H(c) FALSE in-regime**, live premise w_H < ⌊d₀/2⌋ = 2 HOLDS (first CEX with live premise), **#A[I_A] rank 3/4 → Lemma 3.7 hypothesis fails for this c**, D(LP)=4 ≥ 2 (statement unrefuted); corrected bound |I_μ| ≤ ℓ_μ·w_H(c): 16/16 random instances hold; paper's bound violated on 3/11 random in-regime kernel vectors. **Part D (zero-extension implication, in-regime):** premise c[I] ∈ ker H_X[:,I] holds everywhere (supp ⊆ I) but **conclusion c[I] ∈ rowspace H_Z[:,I] DISPROVED by the Part C c** (rank 6 vs augmented 7) **and by 8/21 random in-regime trials** (both-nonempty and one-sided) → T13's UNRESOLVED implication is now DISPROVED in-regime; paper's zero-extension step (c ∈ rowspace H_Z after zero-fill) fails on the same instances. **Part E (6 verdicts):** E1 physical restriction PROVED (analytic+finite m=1,2); E2 reduced-HZ identification EXISTS (R3) but paper's printed HZ[I] DISPROVED as bridge matrix + zero-extension DISPROVED; E3 rectangular Lemma 3.7 COMPUTATIONALLY SUPPORTED ONLY (well-formed regime) + analytic sketch (semisimplicity F_q[Z]≅F_q×F_q, Küneth) in report, printed application ill-typed for partial I; E4 |I_μ|≤w_H(c) DISPROVED in-regime (live premise), ℓ-corrected bound SUPPORTED ONLY; E5 implication + zero-extension DISPROVED in-regime; E6 general Q₈ bound D ≥ ⌊d₀/|G_AB|⌋ **UNRESOLVED** (statement unrefuted; proof chain contains a disproved step E4, an ill-typed application E3, an identification gap E2, and a disproved implication E5). Analytic/finite separation maintained; no theorem-level bound claimed.
- **S18 (Task 21 — Correct Hamming-Weight Convention; Re-audit of Task 20):** convention verified from source: Notation 3.6 (extracted_text.txt L1465–71) expands c ∈ [F_q[G]]^m to the block vector c ∈ F_q^{|G|m} and Section 2 (L62) defines Hamming distance on F_q^n ⇒ **w_H(c) = ordinary SCALAR Hamming weight of the expanded F_q-vector**; T17's `wH = len(blocks_of)` (nonzero (reg,a1,a2) |G|-blocks) is a BLOCK count and was used in T20's regime check (source-checked) ⇒ T20's convention error confirmed. Script `verification/t21_weight_audit.py` + `.log` (171 lines, **25 OK / 0 FAIL**, exit 0); reuses T17 prefix + AST-extracted T20 helpers (phys_cols_from_sets, find_kernel_vec, test_implication) so the audited logic is identical. **Part A:** `w_scalar(c) = count_nonzero(c mod q)` implemented; `w_block` kept diagnostic-only; distinguishing tests: full |G|-block (1 vs 8), equal case (2 vs 2), w_scalar ≥ w_block on 50 random vectors, T20's Part C vector (block 1 vs scalar 4). **Part B (claimed CEX q=5, a=4+i, b=4+j, u=1+i+i²+i³):** d(C(A))=d(C(B))=d(C(Aᵀ))=d(C(Bᵀ))=(4,4,4,4) → **d₀=4**, ⌊d₀/2⌋=2; H_X c=0 intact; **scalar w_H(c)=4** (u has 4 nonzero coefficients), block=1; exact **I_A=[(0,0),(0,1)], I_B=[]**, physical |I|=8; **hypothesis 4 < 2 FALSE → claimed counterexample does NOT satisfy the theorem's weight premise (OUT of regime)**; under block weight it looked live (1<2) — precisely the T20 error; **inequality holds: |I_A|=2 ≤ 4** → T20's E4 disproof RETRACTED; T20's implication/zero-ext failure for this c reproduces (prem/concl/zext = T/F/F) but is out-of-regime ⇒ may not challenge a proof step; D(LP)=4 ≥ 2 statement unrefuted. **Part C (all 21 T20 trials, seed 2030 exact replication):** population 21 (12 both, 9 one-sided) ✓; premise holds 21/21 ✓; the eight conclusion failures reproduce exactly [7,8,10,11,14,15,19,23] (ranks identical to T20 log) — **regime classification: 0 in-regime failures; all 8 OUT-of-regime** (w_scalar ∈ {2,3,4} vs ⌊d₀/2⌋ ∈ {1,2}: trials with d₀=2,3 need w<1 impossible; d₀=4 needs w=1, impossible since HX has no zero columns → min w_scalar=2); **only trial 5 satisfies the premise (d₀ = None = ∞, all four factor codes trivial, premise vacuously true): its conclusion AND zero-extension both HOLD, and LP dim = 0 → D=∞ → theorem statement consistent** (statement probe: no d₀=∞ counterexample exists). **Part D (|I_μ| ≤ w_H(c) scalar):** 0 violations on Part C c + 21 trials + 11 fresh seed-2021 kernel vectors; block-weight violations reproduce 3/11 on the same population (T20's number) → convention demonstrably matters; **analytic proof: I_μ = image of supp(c) under p ↦ (slot,cosp(p)) (paper: "columns incident to nonzero elements of c" = build_I rule), distinct I_μ elements have disjoint preimages ⇒ |I_μ| ≤ |supp(c)| = w_scalar(c)** → inequality PROVED ANALYTICALLY; no in-regime counterexample exists → not claimed disproved. **Part E (corrected verdicts):** E1 physical restriction PROVED (unchanged); E2 printed-HZ identification gap unchanged (matrix identity, convention-independent); E3 rectangular Lemma 3.7 SUPPORTED ONLY (unchanged); **E4 |I_μ| ≤ w_H(c): PROVED ANALYTICALLY + finite, T20's in-regime disproof RETRACTED (convention error + example out of regime + inequality actually holds)**; **E5 implication/zero-extension: UNRESOLVED — T20's in-regime disproof RETRACTED (8/8 failures out-of-regime; sole in-regime trial passes); not proved either (zero-extension still unjustified in text, E2 gap)**; **E6 Q₈ bound D ≥ ⌊d₀/|G_AB|⌋: UNRESOLVED — no valid low-weight counterexample to the statement exists; no bound failure claimed; remaining gaps = E2 identification + E3 ill-typed application + E5 unresolved**. Analytic/finite separated; no manuscript; no commits.
- **S19 (Task 22 — Construct and Audit Genuine Low-Weight Q8 Cases, scalar convention):** coefficient restrictions enforced (A over F_q[G_A], B over F_q[G_B] only; odd primes q=3,5); w_H = SCALAR weight (T21 convention). Script `verification/t22_lowweight_audit.py` + `.log` (301 lines, **21 OK / 0 FAIL**, exit 0); T17 def210 prefix + fresh exact helpers (`ker_min_weight`: kernel enumeration for dim ≤ 6 else ascending-weight with Singleton bound; `factor_ds` four distances; `find_loww_c` exhaustive by weight; independent `theorem_d0` cross-checks). **Part A — construction:** exhaustive m=1 landscapes: q=3 all 6400 pairs and q=5 all 389376 pairs with exact factor distances → **NO finite d₀ ≥ 6 at m=1** (q=3 distances {2,4}∪∞; q=5 {2,3,4}∪∞ — 3 occurs because −1=2² is a square mod 5; max finite = 4), cross-checked vs theorem_d0 (60 pairs, agree); **w=1 impossible** (no zero H_X columns, 1244 pairs); **w=2 FOUND: 64/1244 both-unit pairs** (cross-block proportional columns with equal support SUBSETS — δ-type units have singleton supports; earlier "equal cosets" obstruction RETRACTED, each pair rechecked H_Xc=0 + weight 2). A4: **82 instances examined** (40 random m=2, 12 structured diag/sym/rowdup, 24 mixed m_A=1/m_B=2 with A a unit, 6 crafted): d₀-histogram {2:9, 3:2, 4:47, 6:3, 8:5} + crafted → **11 finite d₀ ≥ 6 instances CONSTRUCTED** (8 random/structured incl. mixed, d₀ ∈ {6,8}; 3 targeted): targeted construction **det(A) = 1 − e_ψ** (e_ψ character idempotent of G_A → determinant vanishes at exactly ONE character → single-place annihilator) gives **d(A) = 8 at m=2 (all 4 crafts, dim ker expand(A)=2) and 12 at m=3**, d(Aᵀ) ∈ {4,8}/{4,12} (transpose carries one-sided annihilator vectors → half the crafts fall out at d₀=4); theorem_d0 agrees on all 4 m=2 crafts. **Part B — the three memberships on every eligible instance (14, all d₀=∞ m=1 units, w ∈ {2,4}):** premise c[I] ∈ ker H_X[:,I] 14/14; c[I] ∈ rowspace H_Z[:,I] **14/14 TRUE (rank 6 = augmented 6)**; zero-extension c ∈ rowspace H_Z **14/14 TRUE (rank 8 = augmented 8)** → **0 failures** (ranks printed for all). **Part C — strategy + obstructions S1–S6:** exhaustive m=1 (both primes), structured coefficient families, targeted d₀ ≥ 6 searches, weight-exact c search (never block-weight); **S6 STRUCTURAL OBSTRUCTION** for a finite-d₀ ≥ 6 instance WITH in-regime c (explains class 4, not search range): w=1 impossible; **w=2 at m ≥ 2 forces proportional BLOCK columns (A-part rows have s fixed/i free, B-part i fixed/s-free → row sets cannot coincide) → det lands in the character radical → factor distance ≤ 4 → d₀ ≤ 4, out of regime**; w=3 mixed-support circuits need q^{-8} cross-subgroup coincidences or determinant collapse (none in any search); m=2 crafts exhaustively verified: min ker weight ≥ 4 > regime cap 3 → **no in-regime c exists** for them; m=3 partial (w ≤ 3 of allowed ≤ 5 searched, C(144,4)=1.7e7 not run); d₀=∞ no-c instances = **SEARCH-RANGE** (dim ker H_X = 16–33 nontrivial, heavier c is in regime, C(64,5) cost). **Part D — classification:** class 1 (genuine in-regime CEX) = **0**; class 2 (in-regime, implication holds) = **14**; class 3 (out-of-regime examined) = **61**; class 4 (eligible shape, no in-regime c) = **21** (11 finite-d₀ structural/partial + 10 d₀=∞ search-range); classification consistency asserted (14/14, 61/61, 21/21). **Verdict:** no genuine in-regime counterexample exists among tested instances; the restricted-membership + zero-extension implication is **UNRESOLVED with positive in-regime support (14/14)**; the Q8 distance bound is **NEITHER proved NOR disproved** (statement not claimed either way, per instruction); no manuscript text, no GitHub commits.
- **S20 (Task 23 — Finite-d₀ Low-Weight Search & Structural Verification): PARTIAL/OPEN with major positive results.** Script `verification/t23_finite_d0_search.py`, log `verification/t23_finite_d0_search.log` (175 lines, **29 OK / 0 FAIL**, exit 0, 731 s). Bootstrap = T17 def210 prefix + T20 phys_cols + T22 AST helpers. **Part A (new finite-d₀≥6 constructions):** cross-pair crafts (single-nonzero δ-matched column on both sides; place/two-place det on the m≥3 side): **X-family 10/10 eligible (d₀=8, w=2 < 4)** at (1,3),(3,1),(3,3),(3,2),(2,3); **Y-family two-place det: 3× d₀=6 eligible (w=2 < 3)** (d(A) observed 9/12, d(Aᵀ) 4/6); Z fresh m3-place: d₀∈{8,12}, min weight >3 (not eligible); CTRL (nontrivial side m=2): d₀=4 ×3 (blocked). **Part B (reopen T22's 11):** replay from `default_rng(2202)` recovered **exactly the 11 tags + d₀ values** (82 instances, 11 finite≥6); all four factor distances re-verified; exact MITM min scalar weight (physical-column splits 1|1+1|1+2|2+2|2+3, exact through w=5): d₀=6→min≥3, d₀=8→min≥4, m3-place-psi0 (d₀=12)→**min>5** ⇒ **0/11 eligible** (search complete through the theorem-permitted weight — no weight-3-only inference). **Part C:** **13 eligible vectors** (10×d₀=8, 3×d₀=6) all with w=2: premise c[I]∈ker H_X[:,I] ∧ c[I]∈rowspace H_Z[:,I] **TRUE 13/13** (exact ranks printed, e.g. r1=r2=13/14/17/18/22), conclusions c∈rowspace H_Z **TRUE 13/13**, zero-extension rH=rHz **TRUE 13/13** (findings printed, not asserted — polarity rule). **Part D (T22 S6 claim NOT accepted as theorem):** assumptions stated; P1 proportional-columns DERIVED (both scalars ≠0, field fact) + cross structure VERIFIED on instance (zeros, row-match, gp-match, delta-supports); same-block entrywise (det=0) → **PROVED d≤8**, observed d₀≤2 (60 draws {2:59,1:1}); m=2 place+zero → (d(A),d(Aᵀ))=(8,4) ×60 **SUPPORTED** (one-sided argument, not proved); cross m=2 → d₀=4 ×60 (0 exceptions) **SUPPORTED**; **cross m≥3: claim DISPROVED** (family X: w=2 with d₀=8 at all 5 shape pairs); general m=2 cross statement **UNRESOLVED**. **Part E:** 30 constructions = 26 finite ≥6 / 4 <6 / 0 ∞; eligible = **13** (d₀∈{6,8}); **genuine finite-d₀ low-weight vector FOUND: YES (13×, w=2)**; these are in-regime eligible instances but none violates the implication ⇒ **Q8 bound NEITHER proved NOR disproved** (per T22 instruction). No manuscript text, no commits.
- **S21 (Task 24 — Independent Audit of T23 + General Algebraic Proof): PASS** — deliverables `verification/t24_independent_audit.py` (1446 lines), `verification/t24_independent_audit.log` (310 lines, **31 OK/0 FAIL**, exit 0, 38 s), `verification/T24_MATHEMATICAL_REPORT.md`; no manuscript text, no commits, no theorem claimed from finite evidence. **Part A [INDEP+REPLAY]:** 14 T23 crafts recovered (seed 2301); own exact dmin == T22 factor_ds == T23 log 14/14; d0=min of four; coefficients subgroup-supported; exactly 13 eligible (10×d0=8, 3×d0=6), all scalar w=2 < floor(d0/2), HX c=0, replay weight == independent search weight. **Part B [INDEP, physical only]:** stmt1 c[I]∈ker HX[:,I] (residual 0), stmt2 c[I]∈rowspace HZ[:,I] (augmented ranks), stmt3 c∈rowspace HZ (ranks + explicit certificate HZ^T y=c, |supp y|=1), supp(c)⊆I — all 13/13; own build_I==T17, own phys cols==T20; dims/ranks/residuals/ABH printed per instance; reduced HZ never substituted. **Part C [INDEP, PROVED]:** iff for HX c=0 at w=2 — cross case: A[·,j] zero except row u', B[·,t'] zero except row r (slot match), -b_{r,t'}[gp'⁻¹g]=λ·a_{u',j}[gp·g⁻¹] ∀g; A-A: r=r' and a_ij[x]=λ⁻¹a_ij'[(gp'gp⁻¹)x]; B-B: u=u' and b_st[x]=λ⁻¹b_st'[(gp⁻¹gp')x] (A/B translations are INVERSES); λ=−α/β; verified on all 13 + exhaustive iff on 6576 pairs of 2 fresh instances + constructed A-A/B-B positives with wrong-λ rejection (C.1–C.3). **Part D:** PROVED supp(c)⊆I ⇒ stmt2⇒stmt3; PROVED T18's six CEX are scalar-out-of-regime (w_scalar=4 ≥ floor(4/2)=2, w_block=1) hence not CEX of the scalar statement; same-block experiment: 40 trials, 0 with d0≥6 (cross-block universal among eligible — observation, not necessity proof); no eligible w≥3 anywhere searched (UNRESOLVED); implication UNRESOLVED with precise missing lemma = physical–reduced identification (T21 obligation; sizes differ by |G_AB|, F_q[Q8] non-abelian). **Part E:** rectangular Lemma 3.7 PROVED (Künneth: LP=C_A⊗C_B over semisimple F_q[H], Tor=0, ker A=ker B=0 ⇒ H1=0 ⇒ k=0; squareness unused) + k=0 on 48/48 full-col-rank trials incl. neither-square shapes + negative control k>0 14/100; hypotheses DO NOT apply to Task 23 physical partial matrices (abelian vs F_q[Q8], |I|=2·script_cols, rows=2·reduced rows on X-(3,3)#2) — reduced-only, no substitution. **Part F verdicts:** (1) T23 13 examples INDEPENDENTLY VERIFIED; (2) cross-block condition PROVED; (3) restricted-membership UNRESOLVED (27/27 positive, 0 scalar-regime CEX); (4) zero-extension UNRESOLVED in general, stmt2⇒stmt3 PROVED; (5) rect Lemma 3.7 PROVED as statement, physical applicability NOT ESTABLISHED; (6) Q8 bound D≥⌊d₀/2⌋ NEITHER proved NOR disproved. (see RESEARCH_PLAN.md §10 …)
- **S22 (Task 25 — Physical-to-Reduced Identification and Zero-Extension Proof Audit): PASS** — deliverables `verification/t25_zero_extension_audit.py`, `verification/t25_zero_extension_audit.log` (283 lines, **17 OK/0 FAIL**, exit 0, ~11 s), `verification/T25_MATHEMATICAL_REPORT.md`; no manuscript text, no commits, no distance-bound claim either way; published formulas evaluated literally, never modified. **Part A [PROVED/REFUTED]:** exact N&S condition for stmt2+supp(c)⊆I ⇒ stmt3 = the affine intersection S ∩ K ≠ ∅ with S = {y : H_Z[:,I]ᵀy = c[I]}, K = ker(H_Z[:,Iᶜ]ᵀ) (equivalently the leakage y₀ᵀH_Z[:,Iᶜ] lies in K's leakage coset); **exact counterexample** H_Z=[1 1], I={0}, c=(1,0): stmt2 ✓ stmt3 ✗ with supp ⊆ I ⇒ **T24's general stmt2⇒stmt3 step DISPROVED as an argument** (A.4 located its verbatim claim: it conflates the TRUE vector identity c=zero-ext(c[I], T21 E4) with the coefficient certificate); T24's instance-level stmt3 conclusions survive (independent full solves, re-verified in D); sufficient condition H_Z[:,Iᶜ]=0 FAILS on all 13 (rank gap); on the 13 the affine condition holds and the **canonical** certificate has ZERO leakage (instance fact, not implication). **Part B [DISPROVED as printed / SUPPORTED corrected]:** literal evaluation of Thm 3.8's reduced pair (ℓ_A=ℓ_B=2): printed HZ[I] rows = |I_A||I_B| = 1 over F_q[Z] (2 expanded) vs physical rank 13–22 — rowspace genuinely smaller, NOT invertibly related (B.2); printed HX[I] cols (|I_A|m_B+m_A|I_B| = 4) vs printed HZ[I] cols (|I_A|ℓ_Bm_B+m_Aℓ_A|IB| = 8) — **CSS pair inconsistent as printed** (B.3); missing-factor inventory (B.4): dropped ℓ_B/ℓ_A tensor factors in restricted HX, row-side ℓ/m factors replaced by size-|I| index, proof's minus on HZ blk2 vs Def/no-minus, proof's untransposed B♮ vs printed (B♮)ᵀ; Z-stability of rowspace(H_Z[:,I]) under central-z column permutation PROVED structurally + verified 4/4 (B.5); **candidate corrected reduced HX (with ℓ restored, free h-index kept) == physical H_X[:,I] ENTRYWISE on both tested instances (diffs=0, (24,16) and (72,24))** (B.6); expansion-iso argument: a reduced representative EXISTS (related invertibly to the physical rowspace) but is NOT the printed one (B.7). **Part C:** rectangular Lemma 3.7 re-proved independently (Künneth over the field; squareness unused; full column rank operative) + exact k = h₁A·h₀B + h₀A·h₁B on 40/40 random rectangular F_q[Z] pairs (expanded F_5; CSS via kron-commutation); F_q[Z]≠F_q[Q8]: Maschke ⇒ both semisimple (q∤8) but commutativity needed for L=R and the ± tensor signs; **physical partial matrices do NOT satisfy the hypotheses** (H_X[:,I] is a column subset, not [A'⊗I,−I⊗B']); minimal extra hypothesis = an IDENTIFICATION of the partial pair with an expanded LP pair over F_q[Z]. **Part D [13/13]:** ranks r(H_Z[:,I]) ∈ {13,14,17,18,22} = r(Transpose), full r(H_Z) ∈ {24,48,72}; stmt2 ✓ stmt3 ✓ 13/13 with explicit coefficients; **canonical restricted certificate leak = 0 on all 13** (equals the unique full-system solution); adjusted (full-system) coefficients also leak 0; H_Z[:,Iᶜ]=0 structurally FALSE 13/13. **Part E:** no structural theorem established for all admissible matrices (corrected candidate verified on 2 only); fresh counterexample search seeds 2511–2515: **69 eligible instances, 0 stmt2-true/stmt3-false, 0 membership failures** — absence is NOT a proof (finite evidence). **Part F verdicts:** (1) zero-extension implication DISPROVED in general (A.3), exact condition = S∩K≠∅, holds canonically on the 13; (2) printed physical-to-reduced identification DISPROVED (size+rank+CSS), corrected existence SUPPORTED not proved in general; (3) rect Lemma 3.7 PROVED as statement, physical applicability NOT established (needs identification); (4) applicability to Q8 matrices conditional on (2); (5) Q8 bound D≥⌊d₀/2⌋ **NEITHER proved NOR disproved**. (see RESEARCH_PLAN.md §10 …)
- **S23 (Task 26 — Construct the Corrected Reduced Q8 Matrix Pair): PASS** — deliverables `verification/t26_corrected_reduced_pair.py`, `verification/t26_corrected_reduced_pair.log` (310 lines, **19 OK/0 FAIL**, exit 0, ~11 s), `verification/T26_MATHEMATICAL_REPORT.md`; no manuscript text, no commits; published formulas never modified. **Part A [INDEP]:** independent Def 2.10 reconstruction (dense L/R path) == t24 my_def210 entrywise on 2 instances, both matrices (diffs 0); all ℓ/transpose/sign/tensor conventions explicit (L(a)[g,h]=a[gh⁻¹], R(b)[g,h]=b[h⁻¹g], ℮A=[Lᵀ], HX minus on B-block, HZ no minus — proof-vs-Def sign/transpose disagreement stands per T25 B.4); restrictions H_X[:,I], H_Z[:,I] shapes (8m_Am_B, |I|) and paper's I-formula |I_A|=|IA|ℓ_Bm_B|Z|, |I_B|=|IB|ℓ_Am_A|Z| verified 13/13 (splits 12/4, 4/12, 12/12, 8/12); I is z-stable 13/13 (ABH: pa,qa invariant under g↦gz, h flips). **Part B [PROVED as reduction]:** corrected pair H_X^red = R(H_X[:,I]), H_Z^red = R(H_Z[:,I]) by central-z orbit folding — exact maps: rows/cols = orbits of g↦gz (fixed-point-free involution), entry α+βz with α=H[r₀,c₀], β=H[r₀,c₀z]; expansion E = entrywise ρ(α+βz)=[[α,β],[β,α]]; E∘R = identity on both restrictions 13/13 + 30 fresh; reduced sizes exactly half; representative-independence (h=1 reps) 13/13; **structural proof for ARBITRARY admissible matrices**: every Def 2.10 entry is a coefficient at a product of group coordinates (a[g'g⁻¹] etc.), z central ⇒ simultaneous-flip invariant ⇒ reduction well-defined (uses only z central, |Z|=2, entry formulas); H_Z^red constructed INDEPENDENTLY of T25's H_X candidate (task requirement); Def 2.10 size system over F_q[Z] (m_A'm_B'=R, n_A'm_B'=C_A, m_A'n_B'=C_B) solver-exact, solutions exist on all tested (e.g. (2,1,6,1) on (1,3), (6,1,6,1) on (3,3)) — sizes satisfiable, so CSS is decisive. **Part C [DISPROVED]:** expansion is a *-homomorphism E(MNᵀ)=E(M)E(N)ᵀ (ρ algebra hom + symmetric; 20 random exact trials) ⇒ **reduced CSS ⟺ physical restricted CSS** with the SAME orbit maps; physical H_X H_Zᵀ=0 (full) but **H_X[:,I]H_Z[:,I]ᵀ ≠ 0 on 13/13 + 30/30 fresh** (76/576 nonzero on X-(1,3)#0; E.3: CSS holds on 0/43 analyzed); identity E(H_X^red(H_Z^red)ᵀ)=H_X[:,I]H_Z[:,I]ᵀ exact on all (css_red = css_phys/2: 76→38, 176→88); therefore corrected pair NOT CSS ⇒ **not an LP pair over F_q[Z]** (every LP pair is CSS, Prop 2.9); independent column transforms DO NOT preserve CSS: full pair CSS=0 but HZ-only random column permutation → 301/576 nonzero (C.5); no representative choice or common transform can change the verdict (C.1). **Part D:** Lemma 3.7 hypotheses enumerated: (i) Z abelian + z central VERIFIED (exact tables); (ii) pair = LP(A^red,B^red) over F_q[Z] DISPROVED by C.4; (iii) dim C(A^red)=dim C(B^red)=0 not instantiable → **lemma NOT applied**; precise obstruction = restricted CSS failure (def 2.10 orthogonality is full-only; restriction to low-weight I breaks it — T20 reproduced); **weakest additional condition = H_X[:,I]H_Z[:,I]ᵀ = 0** (everything else — z-stability, flip-invariance, F_q[Z]-reduction, size system, CSS-equivalence — is automatic), frequency 0/43 in sample; alternative route = proof's reduced pair (CSS by construction) + T25 A.1 affine condition for zero-extension. **Part E:** 13 T23 examples + both T25 corrected-HX examples (continuity: candidate == H_X[:,I] diffs 0) + **67 fresh eligible (seeds 2601–2605), 30 analyzed** — ranks/dims/maps/residuals per instance (e.g. X-(1,3)#0: r HX_I=14, r HZ_I=13, red (12,8)); structural correspondence (flip+roundtrip+identity+size-exact) 43/43. **Part F verdicts:** (1) corrected reduced H_X PROVED as reduction; (2) corrected reduced H_Z PROVED (independent construction); (3) pairwise CSS DISPROVED (general claim; universality beyond sample not claimed) ⇒ pair not LP over F_q[Z]; (4) rect Lemma 3.7 applicability NOT ESTABLISHED (blocked by (3); weakest condition identified; lemma statement itself not disputed); (5) Q8 bound D≥⌊d₀/2⌋ **NEITHER proved NOR disproved**. (see RESEARCH_PLAN.md §10 …)

- **S24 (Task 27 — Prove the Zero-Extension Condition for Eligible Q8 Low-Weight Vectors): VERIFIED.**
  Strictly continued T24–T26 (the corrected reduced matrices of T26 unchanged; no
  redesign). Part A **proved the affine-certificate criterion**: for supp(c) subset I,
  c in rowspace(H_Z) <=> S n K nonempty (S = {y: H_Z[:,I]^T y = c[I]},
  K = ker(H_Z[:,I^c]^T)) — both directions, same vector, exact dimensions — and
  proved sharpness with the exact counterexample H_Z = [1 1], I = {0}, c = (1,0)
  (S nonempty, S n K empty, c nevertheless in rowspace: stmt2 alone never implies
  stmt3, so restricted solves are recorded only as evidence, never as proof).
  Part B audited all 112 eligible examples (13 T23 seed-2301 + 69 T25-fresh
  seeds 2511–2515 + 30 T26-fresh-analyzed seeds 2601–2605) with six recorded
  fields each: every instance satisfies stmt2, S n K, canonical y0 in K, and the
  independent full-system solve — paths agree 112/112; supp(c) subset I 112/112;
  representative X-(1,3)#0: d0=8, w=2, supp={0,24}, |I|=16. Part C tested
  candidate conditions separately: admissibility and z-stability are automatic
  (non-discriminating, 112/112); H_Z[:,I^c] = 0 fails on 112/112; support
  containment alone is refuted by the A.2 counterexample; the only working
  condition is the **single-row certificate c = lambda H_Z[k,.], which holds on
  112/112 audited instances** (lambda=1, k=0 in every sample, matching T24's
  |supp y| = 1) and yields a proved construction-specific theorem: single-row +
  supp containment => lambda e_k in S n K (C.4, constructive, verified on
  112/112). Part D searched for counterexamples (finite d0, scalar w < floor(d0/2),
  c in ker H_X, supp(c) subset I, c[I] in rowspace(H_Z[:,I]), c not in
  rowspace(H_Z)) over 10 seeds (2701-2710) x 14 recipes: 130 eligible candidates,
  0 counterexamples (all c are scalar multiples of H_Z rows; scope-stated, finite
  absence is evidence only). Part E verdicts: (1) affine-certificate criterion
  PROVED (sharp); (2) zero-extension for ALL admissible Q8 instances UNRESOLVED;
  (3) zero-extension for the T23 construction UNRESOLVED as a family statement
  with strong construction-specific evidence (112/112 single-row); (4) a general
  sufficient condition PROVED only as the conditional theorem C.4, universal
  applicability UNRESOLVED; (5) D >= floor(d0/2) NEITHER PROVED NOR DISPROVED.
  Artifacts: `verification/t27_zero_extension_proof.py` (15/15 checks OK, exit 0),
  `verification/t27_zero_extension_proof.log` (433 lines), report
  `T27_MATHEMATICAL_REPORT.md`. (see RESEARCH_PLAN.md §10 …)

- **S25 (Task 28 — Prove the Single-Row Certificate for the Task 23 Q8 Construction): VERIFIED.**
  Continued T23-T27; the Q8 distance-bound statement untouched. Part A recovered
  the exact construction from `t23_finite_d0_search.py` (source, not inference):
  A,B from make_cross_craft place/two recipes (column 0 = delta_e on both sides),
  selected HZ row k=0 = (j=0,t=0,g=e), lambda=1, physical ordering
  (j*mB+r)*8+gi / 8*nA*mB+(u*nB+t)*8+gi / (j*nB+t)*8+gi with gi=MY_IDX[g],
  I = build_I(c), c = min_scalar_weight MITM output with cap = min(5,d0//2-1).
  Part B **proved symbolically, for every admissible parameter choice and ANY
  random draw**: (i) no zero column of HX (craft row 0 != 0) so w=1 is
  unreachable; (ii) col_0 has single-row support (0,0,e) with value 1;
  (iii) the only columns proportional to col_0 are col_0 and col_{8*nA*mB}
  (= -col_0, craft column-0 pattern + delta entries); (iv) the MITM singles
  dict at q_=0,b=1 therefore returns e_0 + e_{8*nA*mB} before any other pair
  (exotic pairs at q_>=1 never reached); (v) Def 2.10 evaluation of HZ row
  (0,0,e) gives the same vector -- so **c = HZ[0,:] exactly (lambda=1, k=0),
  no permutation or sign change needed**. Part C proved supp(HZ[0,:]) subset I
  from the zero-pattern and subgroup structure (IA contains (0,pa(e)=0), IB
  contains (0,qa(e)=0)). Part D: Theorem D.1 -- for the whole T23 family
  c in rowspace(HZ), and y=e_0 in S n K, so by T27 A.1 the restricted
  certificate extends to a full certificate; counterexample branch: none
  (identity exact for all draws). Part E verified 252 instances (13 T23
  seed-2301 + 69 T25-fresh seeds 2511-2515 + 30 T26-fresh seeds 2601-2605 +
  **140 fresh seeds 2801-2810**), every check against an INDEPENDENT rebuild
  of Def 2.10 (explicit L/R regular matrices + delta-coupled block placement
  from the paper text, equal to the audited builder on 252/252, CSS on all).
  Part F **corrected the T27 report**: for H_Z=[1 1], I={0}, c=(1,0) the row
  space is {(a,a)} so **c not-in rowspace(H_Z)**; the example demonstrates
  failure of the implication from restricted membership (stmt2) to full
  membership (stmt3) -- the earlier report sentence "c = 1*H_Z[0,:] in
  rowspace" was false and has been replaced (the T27 script/log were already
  correct, stmt3=False). **Correction of S24:** the S24 parenthetical "c
  nevertheless in rowspace" is likewise wrong and is superseded by this
  statement (c not-in rowspace). Artifacts:
  `verification/t28_single_row_certificate.py` (59/59 checks OK, exit 0),
  `verification/t28_single_row_certificate.log` (157 lines), report
  `T28_MATHEMATICAL_REPORT.md`, corrected `T27_MATHEMATICAL_REPORT.md`.
  The zero-extension step is now proved for the Task 23 family only; no claim
  about D >= floor(d0/2) (standing rule). (see RESEARCH_PLAN.md §10 …)

- **S26 (Task 29 — Complete the Q8 Distance-Bound Proof Audit): VERIFIED.**
  Audited the full proof of D >= floor(d0/2) (Theorem 3.8, Q8 case) against the
  rendered source (proof_p12/p13, superseding OCR); distance-bound statement
  untouched; no general claim. Part A reconstructed the exact implication chain
  I1-I6 (hypothesis c in C(HX), w < floor(d0/|G_AB|); support -> index sets
  with the IDENTIFICATION as implicit hypothesis; <= d0-1 columns -> full
  column rank -> dim C = 0; Lemma 3.7 -> dim LP = 0 -> C(HX[J]) = C(HZ[J])^p;
  zero-extension -> c in C(HZ)^p; symmetric step -> the bound) and marked each
  step's status. Part B fixed Task 28's scope: proved ONLY for the T23
  recipe's specific c (obligations re-verified 252/252 here), NOT for arbitrary
  admissible matrices (craft structure used) and NOT for arbitrary low-weight
  codewords (the theorem's quantifier). Part C audited the reduced-pair step
  with THREE objects kept separate: (1) physical restrictions H_X[:,I],
  H_Z[:,I] -- CSS fails because restriction drops the outside-I outer products,
  measured 0/252 here (nnz 76/68/176 as in T26); (2) the corrected orbit
  reduction -- genuine but CSS <=> restricted CSS, cannot substitute; (3) THE
  PROOF'S OWN REDUCED PAIR (sharpA[I_A], B^sharp[I_B] over abelian F_q[G_AB]
  with HX[J]/HZ[J] in Def 2.10 pattern) -- CSS BY CONSTRUCTION (Prop 2.9;
  numerically 40/40 in Part B), with the printed identification to physical
  DISPROVED (T25 B.2 rowspace 2 vs 13/22; B.3 shape mismatch -- re-verified
  252/252: printed HX[J] cols exactly half of printed HZ[J] cols) and the
  corrected identification unproved in general (T26 F.2). Also catalogued the
  source inconsistency M3 (proof's full HZ has a minus and no transposes vs
  Def 2.10). Part D: Lemma 3.7 exact hypotheses (H abelian, square factors,
  dim C = 0) and its rectangular extension (Kunneth: full column rank is the
  operative hypothesis, squareness unused -- re-verified 20/20 + 20/20 here);
  applicability matrix: proof's own pair YES given I2, corrected reduction
  gate FAILS (CSS 0/252; weakest extra condition H_X[:,I]H_Z[:,I]^T = 0),
  physical partial pair NOT an LP form (T25 C.5). Part E verdicts: (1) T23
  construction-specific zero-extension PROVED (T28 D.1, subject-verified);
  (2) full Q8 bound NEITHER PROVED NOR DISPROVED -- gaps I2 (M1: entrywise
  identification for all admissible matrices) and I5 (M2: S n K != empty for
  every low-weight c; bare implication false per A.3 replayed here), plus M3
  (source HZ reconciliation) and M4 (exotic weight-2 pairs + no-weight-3 for
  the family-wide bound); (3) narrower families: membership/zero-extension for
  the recipe's c PROVED, D >= 2 for the craft family PROVED (no zero column of
  HX), D >= floor(d0/2) for the family NOT established; (4) valid counterexample
  to the bound NONE FOUND (T25 69+14, T27 130, all obligations hold on 252 --
  evidence only). Executable checks for all previously established examples:
  13 T23 (2301) + 69 T25-fresh (2511-2515) + 30 T26-fresh (2601-2605) + 140
  fresh (2801-2810) = 252 instances, every T28/T27 obligation + restricted-CSS
  + printed-shape measurements. Artifacts:
  `verification/t29_bound_proof_audit.py` (52/52 checks OK, exit 0),
  `verification/t29_bound_proof_audit.log` (219 lines), report
  `T29_MATHEMATICAL_REPORT.md` (includes the proof-dependency diagram).
  (see RESEARCH_PLAN.md §10 …)
