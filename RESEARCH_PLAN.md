# RESEARCH_PLAN.md — v2.1 (planning-gate revision of v2)

**Project:** Quaternion Quantum Codes based on Q₈ — extension of *Dihedral Quantum Codes*
(Willenborg, Borello, Horlemann, Islam; arXiv:2310.15092v3; J. Algebra Appl.,
DOI 10.1142/S0219498825410282).

**Status:** post-audit planning gate. Direction provisionally accepted by user; manuscript
NOT approved. This document is a plan only. No manuscript section has been written; the
original PDF is untouched.

**Scope limits (binding):** odd characteristic only (char ≠ 2); no asymptotic theory; no
decoding algorithms; no Q_{4n} generalization (future work only); no equivalence/
classification theory for 2BGA codes; **the distance bound is the floor bound only** — a
stronger (ceiling-type) bound is excluded from this paper and may be investigated only
separately, after a complete rigorous proof and explicit approval.

---

## 0. Audit summary — six items, outcome

| # | Issue | v1 claim | Audit outcome | v2.1 position |
|---|-------|----------|---------------|---------------|
| 1 | Distance bound | ⌈d₀/2⌉ | Original states **floor** ⌊d₀/|G_AB|⌋ — confirmed by 900-dpi render (statement glyphs have feet at bottom), proof uses literal Unicode floor U+230A/U+230B twice, no ceiling glyph exists in the document | **Working result: D ≥ ⌊d₀/2⌋** (verbatim transfer). Ceiling excluded from the paper per instruction; possible separate future investigation only after rigorous proof |
| 2 | F_q[Q₈] ≅ F_q[D₈] ≅ F_q⁴ ⊕ Mat₂ | asserted via "identical character tables" | Valid; proven rigorously with explicit idempotents, explicit class correspondence, and a precise preservation analysis | §2 (lemma, cited/reproved, not claimed as novel) |
| 3 | Theorem 3.8 transfers | "statement and proof carry over" | All hypotheses verified; two explicit addenda required (Z-block lemma; single-ordering reduction); one imprecision in the original noted (B-side blocks need centrality, not just abelianness — automatic for Q₈) | §3 audit + §4 theorem specifications with proof obligations |
| 4 | N = 16m² | asserted | **Confirmed** by step-by-step derivation from Definition 2.10 (§5) and cross-checked against the original's Table 1 | Kept: 16, 64, 144, 256, 400 |
| 5 | Novelty | "no Q₈ LP CSS paper found" | Verified searches + dataset audit: **binary 1×1 Q₈ LP (2BGA) codes exist in Lin–Pryadko's enumeration** (GAP id (8,4), `nonabelian.zip`; best found [[16,6,4]]₂ and [[16,4,4]]₂). Dataset column convention and GAP ids independently verified this session (§6.2) | Novelty = Q₈ theory package + q-ary odd-characteristic MDPC constructions; *not* first Q₈ LP codes |
| 6 | — | — | Corrected plan: transfer table, contribution split, workflow, Phase-0 checklist | §§7–10 |

Side correction: an earlier quick structure script used floating-point ranks; its
commutativity test was valid (arithmetic mod q) but its rank outputs were not mod-q ranks.
All verification in Phase 1+ uses proper mod-q Gaussian elimination (§9, task P0.6).

---

## 1. Issue 1 — distance bound (floor), decision and rationale

### 1.1 What the original states (verified evidence)
- Theorem 3.8 statement (p. 12): `D ≥ ⌊ d₀ / |G_AB| ⌋`.
  Evidence: 900-dpi render of both delimiters (feet at bottom = floor); glyphs are
  LMMathExtension10 slots used nowhere else; the proof contains explicit U+230A/U+230B
  ("w_H(c) < ⌊d₀/|G_AB|⌋", twice, pp. 12–13); no ceiling glyph anywhere in the document.
- Proof key estimate: hypothesis w_H(c) < ⌊d₀/|G_AB|⌋ gives
  |I_µ| = |G_AB|·(#block-columns) ≤ |G_AB|·w(c) ≤ d₀−1 ⇒ reduced matrices have ≤ d₀−1
  columns ⇒ (d(C(•)) = d₀) all columns independent ⇒ dim C(reduced) = 0 ⇒ Lemma 3.7 ⇒
  C(H_X[I]) = C(H_Z[I])^⊥ ⇒ c ∈ C(H_Z)^⊥; symmetric on the Z side.

### 1.2 Decision (binding)
- **The working theorem bound for the paper is D ≥ ⌊d₀/|G_AB|⌋ = ⌊d₀/2⌋ for Q₈.**
- No ceiling statement, theorem, remark, or claim will appear in the manuscript at this
  stage. (The audit observed where a ceiling could come from — a one-line weakening of
  the proof's hypothesis — but per instruction this is excluded; any stronger bound is a
  separate future project requiring a complete rigorous proof first.)
- Example design rule: choose classical codes with **even d₀**, so the floor bound equals
  d₀/2 exactly.

---

## 2. Issue 2 — F_q[Q₈] ≅ F_q[D₈] ≅ F_q⁴ ⊕ Mat₂(F_q) (odd q)

### 2.1 Structural proof (to appear as a cited lemma, not a claimed novelty)
Q₈ classes {1},{−1},{±i},{±j},{±k}; D₈ classes {1},{r²},{r,r³},{s,sr²},{sr,sr³}.

**Class correspondence (explicit):** {1}↦{1}, {−1}↦{r²}, {±i}↦{r,r³}, {±j}↦{s,sr²},
{±k}↦{sr,sr³} (unique up to swapping the roles of r and s). Linear characters
χ₍ε,δ₎ (χ(i)=ε, χ(j)=δ) correspond to χ₍ε,δ₎ (χ(r)=ε, χ(s)=δ); the 2-dim character rows
(2 at identity, −2 at the central class, 0 elsewhere) coincide under the map.
Character tables are therefore equal **under this stated correspondence** — never
"literally identical".

**Idempotents:** e_χ = (1/8)·Σ_g χ(g)·g for the four linear χ (values ±1);
e_ρ = (1−z)/2 with z = −1; Σ_χ e_χ = (1+z)/2; e_χ e_ψ = δ_{χψ}e_χ; e_ρ e_χ = 0;
e_ρ + Σ e_χ = 1. Component dims 1,1,1,1,4; the e_ρ-component is noncommutative
(computed for q = 5,11,13,17,19) hence ≅ Mat₂(F_q) (over a finite field every
finite-dimensional division algebra is the field — Wedderburn's little theorem).
Same argument for D₈ ⇒ F_q[Q₈] ≅ F_q[D₈] for all odd q (Wedderburn–Artin).

**Explicit isomorphism:** identity on the four linear components under the class
correspondence; on Mat₂: ρ_D₈ ∘ ρ_Q₈⁻¹ (conjugation by a fixed matrix), with
ρ_Q₈: ρ(i) = [[0,1],[−1,0]], ρ(j) = [[p,q],[q,−p]], p²+q² = −1 in F_q
(e.g. q = 11: p = 1, q = 3 ⇒ ρ(j) = [[1,3],[3,−1]]).

**Preservation:** preserves algebra structure, regular representations, and **the LP
dimension K** (component-rank argument: eq. (3.2)-type decomposition depends only on
component images). Does **not** preserve: distances D (no coordinate-monomial
intertwiner), MDPC sparsity (entry 1+i is sparse in Q₈-basis, dense in D₈-basis), or
subgroup constructions (φ(F_q[⟨i⟩]) is not F_q[H] for any H ≤ D₈; Q₈ has three C₄'s,
D₈ one).

**Prior art to cite:** Dai–Li arXiv:2205.00435 (ℂ[D₈]≅ℂ[Q₈] with idempotents);
Sales-Cabrera et al. arXiv:2512.07354 (F_{q²}[Qₙ]≅F_{q²}[D_{₂n}]); Willenborg
arXiv:2501.01502 (block components of F_q[Q_{4n}] codes).

---

## 3. Issue 3a — Theorem 3.8 line-by-line audit for the Q₈ configuration

Configuration: G = Q₈, G_A = ⟨i⟩ = {±1,±i}, G_B = ⟨j⟩, G_AB = Z = {±1}, ℓ_A = ℓ_B = 2.

**Hypotheses (all verified):** proper subgroups ✓; G_AB abelian ✓; G_AB normal in both
✓ (Q₈ Hamiltonian); [G_A:G_AB][G_B:G_AB]|G_AB| = 2·2·2 = 8 = |G| ✓; connectedness —
single double coset since ⟨i⟩⟨j⟩ = Q₈ ✓ (footnote 9); Lemma 3.7 applicable (H = Z
abelian) ✓; d₀ = min{d(C(A)), d(C(B)), d(C(Aᵀ)), d(C(Bᵀ))} with classical codes of
length n_A·|G_A| = 4m (resp. 4m) ✓.

**Trivial intersection impossible:** every nontrivial subgroup of Q₈ contains z = −1
(unique element of order 2); G_A = Z forces G_B = Q₈ (not proper) by the index
condition; G_A = G_B = C₄ gives 4 ≠ 8. Hence the admissible pairs are exactly the three
unordered pairs of distinct order-4 subgroups.

**Automorphism equivalence (corrected statement):** the action of Aut(Q₈) ≅ S₄ on the
set {⟨i⟩, ⟨j⟩, ⟨k⟩} is **not faithful**: its kernel is exactly Inn(Q₈) ≅ V₄ — every
inner automorphism fixes each (normal) subgroup setwise, and conversely an automorphism
fixing all three setwise has φ(i) = ±i, φ(j) = ±j with the consistency constraint
φ(k) = φ(i)φ(j), giving exactly the four sign patterns (1,1,1), (1,−1,−1),
(−1,1,−1), (−1,−1,1), i.e. conjugation by 1, i, j, k — all inner. The induced action of
Out(Q₈) = Aut(Q₈)/Inn(Q₈) ≅ S₃ is faithful (image order = 24/4 = 6) and transitive, so
the three pairs form a single Aut(Q₈)-orbit: choosing (⟨i⟩, ⟨j⟩) loses no generality,
and the configuration is unique **up to an automorphism of Q₈ and swapping G_A ↔ G_B**;
Remark 3.9 must be rewritten accordingly.

**Proof-step audit:** (i) block reduction over F_q[G_AB] — ✓ with Lemma A below
(the original's B-side blocks are conjugation-twisted unless b centralizes G_AB;
harmless here since Z is central — note this imprecision in our write-up); (ii) the
proof's tensor display equals the true Def. 2.10 code only for trivial G_AB — ✓ with
Lemma B below; (iii) support bookkeeping |I_µ| ≤ |G_AB|·w_H(c) ✓; (iv) column
independence via d₀ ✓; (v) Lemma 3.7 + extension by zeros ✓; (vi) symmetric Z-side ✓;
(vii) conclusion with floor: **D ≥ ⌊d₀/2⌋** ✓.

---

## 4. Issue 3b — exact hypotheses and proof obligations (the four theorem objects)

These are plan-level specifications. Exact wording of statements will be finalized in
Phases 1–4; nothing here is manuscript text.

### T1 — Q₈ dimension formula (analog of base-paper Theorem 3.3)

**Hypotheses:**
- H1. q odd prime power; G = Q₈; F = F_q; A ∈ Mat_{m_A×n_A}(F_q[Q₈]),
  B ∈ Mat_{m_B×n_B}(F_q[Q₈]).
- H2. Row constraint (as in base §3.1): rows of A lie in aF_q[Q₈] and rows of B in
  bF_q[Q₈] for some a, b ∈ F_q[Q₈]; equivalently the row spaces are modules over
  F_q[Q₈]·e_A and F_q[Q₈]·e_B where e_A, e_B are idempotents expressible as sums of
  the five primitive central idempotents {e_χ₁,…,e_χ₄, e_ρ}. (Exact transcription of
  the base paper's assumption — Phase 2 task.)
- H3. LP(A,B) as in Definition 2.10 over G = Q₈.

**Statement (shape):** K = dim LP(A,B) = N − rank(H_X) − rank(H_Z) is given in closed
form by a sum over the five Wedderburn components of explicit expressions in the ranks
of the component images A^{(i)}, B^{(i)} (Mat₂-component: 2m×2m images), in the style
of base eq. (3.2).

**Proof obligations:**
- O1. Expand H_X, H_Z entrywise under the Wedderburn decomposition of F_q[Q₈]
  (each group-algebra entry → 5 component blocks).
- O2. Prove rank additivity: rank(H) = Σ_{i=1}^{5} rank(H^{(i)}) after the component
  projection (block structure of the parity-check matrices; needs H2 so that each
  component sees a genuine LP-type matrix).
- O3. Identify each component block with LP(A^{(i)}, B^{(i)}) over the component algebra
  (F_q for the four linear components; Mat₂(F_q) for e_ρ — the 2m×2m case).
- O4. Assemble the closed-form K formula; check it reduces to N (full rank) and to the
  base-paper formula under the D₈ identification of §2 (consistency, not equality of codes).
- O5. Computational verification: formula == N − rank_q(H_X) − rank_q(H_Z) (proper mod-q
  Gaussian elimination) on ≥ 50 random instances, both the subgroup mode (§8) and the
  full-algebra mode, several q ∈ {5,11,13,17,19}.

### T2a — induced codes for Z ↪ Q₈ (analog of base Theorems 3.4/3.5, subgroup Z)

**Hypotheses:**
- H1. q odd; G = Q₈; Z = {±1} ≤ Z(Q₈), index 4; Ω_Z: F_q[Z] ↪ F_q[Q₈] the inclusion.
- H2. I ⊆ F_q[Z] a principal left ideal generated by ĝ with ĝ | (x²−1) over F_q
  (F_q[Z] ≅ F_q[x]/(x²−1) ≅ F_q ⊕ F_q; the two choices: trivial-component or
  sign-component ideals).
- H3. Induced code C := F_q[Q₈]·Ω_Z(I) (classical code in F_q[Q₈], length 8 per row-block).

**Statement (shape):** if I is a [2, k, d] code (length |Z| = 2), then C is an
[8, 4k, d] code (dimension × [Q₈:Z] = 4, distance preserved — general induced-ideal
fact, cited: base refs [19]/[21]); moreover C decomposes across the five components of
F_q[Q₈] in an explicitly determined way from the restriction of the five irreps to Z
(all four linear characters are trivial on Z; ρ(−1) = −I).

**Proof obligations:**
- O1. Transcribe the general induced-code dimension/distance fact (base §3.2, refs
  [19,21]) and verify its hypotheses hold for (Z ↪ Q₈) — no dihedral input needed here.
- O2. Component analysis: for each of the five irreps χ₁,…,χ₄, ρ of Q₈, compute
  ρ(Ω_Z(I))·(component) = full component or 0, as a function of which Z-component ĝ
  generates; obtain the direct-sum decomposition of C.
- O3. Prove the stated dimension 4k matches T1's formula applied to the corresponding
  LP matrices (cross-consistency check).
- O4. Computational verification: construct C explicitly for ≥ 10 ideals I (both
  choices of ĝ), verify dim C = 4k and min-distance preservation by enumeration
  (length 8, small k ⇒ feasible), verify component blocks match O2.

### T2b — induced codes for C₄ ↪ Q₈ (subgroup ⟨i⟩, index 2)

**Hypotheses:**
- H1. q odd; C₄ = ⟨i⟩ ≤ Q₈, index 2; Ω_{C₄}: F_q[C₄] ↪ F_q[Q₈].
- H2. Î ⊆ F_q[C₄] a principal ideal generated by ĝ | (x⁴−1); F_q[C₄] ≅
  F_q[x]/(x⁴−1) = F_q[x]/((x−1)(x+1)(x²+1)).
- H3. Induced code C := F_q[Q₈]·Ω_{C₄}(Î).

**Statement (shape):** if Î is a [4, k, d] code then C is an [8, 2k, d] code
(index-2 induction), with an explicit component decomposition obtained by restricting
Q₈'s five irreps to C₄, **with a case split**: (a) q ≡ 1 (mod 4) (−1 a square, x²+1
splits over F_q) versus (b) q ≡ 3 (mod 4) (x²+1 irreducible — e.g. q = 11: ρ|_{C₄}
stays 2-dim irreducible). The four linear characters of Q₈ restrict to the two
order-≤2 characters of C₄ (values ±1).

**Proof obligations:**
- O1. Dimension/distance via the general induced-ideal fact (hypotheses checked).
- O2. Restriction table: Q₈ irreps ↓ C₄ in both cases (a),(b); identify which
  F_q[C₄]-components each restricted rep contains (note: x²+1-part of F_q[C₄] appears
  only through ρ in case (b)).
- O3. Divisibility conditions: state the Q₈-analog of the base paper's f_j(x) | ĝ(x^{n/ℓ})
  conditions **in component language** (the dihedral polynomial machinery itself does
  NOT transfer — this is new work, not a transplant).
- O4. Cross-check dimension 2k against T1.
- O5. Computational verification: ≥ 10 ideals, dim = 2k, distance preserved
  (enumeration, length 8), component blocks match O2 — over q = 11 (case b) and q = 13
  (case a).

### T3a — Z-block lemma (addendum to the transferred distance proof)

**Hypotheses:** H1. G finite group, F any field; H2. Z ≤ Z(G) (central subgroup);
H3. a ∈ F[G] arbitrary, b ∈ F[G] arbitrary; matrices L_G(a), R_G(b) (left/right regular
representation) with rows and columns partitioned into |Z|-sized blocks according to the
cosets of Z.

**Statement (corrected):** fix a transversal T of Z in G and a generator z of Z
(|Z| = 2 case below; general central Z included). Every block of L_G(a) (resp. R_G(b))
equals L_Z(c) for a **coefficient-ring element c ∈ F[Z]** — a general element, NOT a
single element of Z. Explicitly, for a = Σ_g a_g g and row block uZ, column block vZ:

- left:  c_{u,v} = Σ_{ε∈Z} a_{uv⁻¹ε}·ε  = a_{uv⁻¹} + a_{uv⁻¹z}·z   (|Z| = 2),
- right:  c′_{u,v} = Σ_{ε∈Z} a_{v⁻¹uε}·ε = a_{v⁻¹u} + a_{v⁻¹uz}·z   (|Z| = 2),

i.e. each 2×2 block is [[α, β],[β, α]] = L_Z(α + βz) with independent scalars
α, β ∈ F (two independent coefficients of a); c collapses to a single basis element only
when a itself is a single group element. With Φ(a) := (c_{u,v})_{u,v} and
Ψ(a) := (c′_{u,v})_{u,v} in Mat_{[G:Z]}(F[Z]):

- **left-side homomorphism:** Φ(ab) = Φ(a)·Φ(b), Φ(1) = I — an F-algebra homomorphism;
- **right-side anti-homomorphism:** Ψ(ab) = Ψ(b)·Ψ(a) (equivalently
  R_G(ab) = R_G(b)·R_G(a)) — a homomorphism from the opposite algebra F[G]^op;
- **transpose-invariance:** every Z-block [[α,β],[β,α]] is symmetric, so taking
  transposes (as the paper's ♮A = [L(a)^⊤] convention does) preserves the F[Z]-block
  structure; the lemma is unaffected by either L/R transpose convention.

**Proof obligations:**
- O1. Entry computation: (L(a))_{uε_h, vε_g} = a_{uv⁻¹ε_hε_g} — depends on
  (ε_h, ε_g) only through ε_hε_g ∈ Z (centrality lets ε pass through u and v⁻¹);
  hence the block is constant on the 2×2 diagonal/antidiagonal and equals L_Z(c) with
  c = Σ_ε a_{uv⁻¹ε}ε ∈ F[Z] (two coefficients for |Z| = 2). Right side: the same with
  the reversed order v⁻¹u.
- O2. Identities: Φ(ab) = Φ(a)Φ(b) follows from L(ab) = L(a)L(b) plus the
  bijective reindexing (w,ε) ↦ t = uw⁻¹ε of T × Z → G (entry-wise check recorded in
  RESULTS_LOG); Ψ(ab) = Ψ(b)Ψ(a) follows from R(ab) = R(b)R(a); record both, plus
  symmetry of blocks ⇒ transpose-invariance.
- O3. Specialize: G = Q₈, a ∈ F_q[⟨i⟩], b ∈ F_q[⟨j⟩] — note that normality of ⟨i⟩, ⟨j⟩
  suffices for the A-side (base footnote 9) but the B-side as written in the original
  needs centrality — which Z provides; document this as the fix to the original's
  imprecision.
- O4. Computational check: for ≥ 20 random a, b and both subgroup modes, verify by
  direct matrix comparison (mod q) that every Z-block of L_G(a), R_G(b) is in F_q[Z].

### T3b — single-ordering reduction lemma (second addendum)

**Hypotheses:** H1. Q₈ configuration of §3; H2. A ∈ Mat_m(F_q[⟨i⟩]), B ∈ Mat_m(F_q[⟨j⟩])
embedded in F_q[Q₈], Def. 2.10 matrices H_X, H_Z written in ONE fixed global ordering of
Q₈ (the default/group-element ordering used to define Def. 2.10); H3. c ∈ C(H_X) with
weight w = w_H(c).

**Statement:** the support-reduction argument of Theorem 3.8's proof can be carried out
directly on these true matrices: group the columns/rows of H_X, H_Z by Z-cosets; by
T3a every resulting block lies in F_q[Z]; the reduced matrices have ≤ |G_AB|·w = 2w
columns; the subsequent steps (column independence via d₀, Lemma 3.7, extension by
zeros, symmetric Z-side) apply verbatim. (Equivalently: the proof's tensor-form display
is recovered from the true matrices by reordering, and the reordering is legitimate for
the reduced system because all blocks are F_q[Z]-valued.)

**Proof obligations:**
- O1. Write H_X, H_Z of Def. 2.10 explicitly for the configuration (m×m A over ⟨i⟩,
  B over ⟨j⟩, |Q₈| = 8): sizes 8m² × 16m² (from §5); exhibit the Z-coset block form
  using T3a (entries a_{ij} ∈ F_q[⟨i⟩] ⊂ F_q[Q₈], etc.).
- O2. Define the reduced matrices on the index set I_µ (columns incident to nonzero
  entries of c) and verify: (a) each nonzero scalar entry of c touches ≤ 2 block-columns
  (|Z| = 2); (b) restriction of any Z-codeword to I_µ is a codeword of the reduced
  system; (c) reduced columns are columns of the expanded classical parity-check of
  C(A) (resp. C(B)) — hence independent when ≤ d₀−1.
- O3. Re-run the conclusion chain exactly as the original (Lemma 3.7 over F_q[Z],
  both sides) to reach C(H_X)^⊥ = C(H_Z) for w < ⌊d₀/2⌋.
- O4. Computational check: on ≥ 10 instances with small m, verify O1's block identities
  and the reduced-system column counts by direct computation mod q.

### T4 — Q₈ distance corollary (the working distance theorem)

**Hypotheses:**
- H1. q odd; configuration G_A = ⟨i⟩, G_B = ⟨j⟩, G_AB = Z (admissible pairs are unique
  up to Aut(Q₈) and swapping G_A ↔ G_B — §3); connectedness ✓ (⟨i⟩⟨j⟩ = Q₈).
- H2. A ∈ Mat_{m_A×n_A}(F_q[⟨i⟩]), B ∈ Mat_{m_B×n_B}(F_q[⟨j⟩]) embedded into F_q[Q₈]
  (row/module hypotheses as required by base Thm 3.8 — transcribed in Phase 4).
- H3. d₀ = min{d(C(A)), d(C(B)), d(C(Aᵀ)), d(C(Bᵀ))}, each C(•) a classical code of
  length n·4 (expanded over the 4-element subgroup), d₀ **even** (design rule §1.2).

**Statement:** LP(A,B) is a [[N, K, D]]_q CSS code with N = 16m² (§5), K from T1, and
**D ≥ ⌊d₀/|G_AB|⌋ = d₀/2**.

**Proof obligations:**
- O1. Verify every base Thm 3.8 hypothesis for this configuration (§3 — done, restate
  formally with indices and normality).
- O2. Incorporate T3a and T3b as stated lemmas (proofs complete, no gaps left to the
  manuscript stage).
- O3. Write the transferred proof with the floor hypothesis exactly as the original
  (no modifications to the argument beyond T3a/T3b).
- O4. Compute d₀ for the worked example (certified — see P0.4).
- O5. Computational confirmation (not part of the theorem): exact minimum distance by
  codeword/support enumeration for N = 16 and N = 64 instances at q = 11, checking
  D_exact ≥ d₀/2 always (and recording D_exact for the parameter table).

---

## 5. Issue 4 — code length: step-by-step derivation from Definition 2.10

Definition 2.10 (verbatim structure): A ∈ Mat_{m_A×n_A}(F_q[G]), B ∈ Mat_{m_B×n_B}(F_q[G]);

1. Entrywise regular representations: each a_ij ∈ F_q[G] ↦ L(a_ij)^⊤ ∈ Mat_{|G|}(F_q);
   each b_ij ↦ R(b_ij) ∈ Mat_{|G|}(F_q).
2. Block matrices: ♮A := [L(a_ij)^⊤] ∈ Mat_{m_A|G| × n_A|G|}(F_q);
   B♮ := [R(b_ij)] ∈ Mat_{m_B|G| × n_B|G|}(F_q).
3. Parity checks:
   H_X = [♮A ⊗ I_{m_B} , −I_{m_A} ⊗ B♮].
   - ♮A ⊗ I_{m_B}: rows m_A|G|·m_B = m_A m_B|G|; cols n_A|G|·m_B = n_A m_B|G|.
   - I_{m_A} ⊗ B♮: rows m_A·m_B|G| = m_A m_B|G| (match ✓); cols m_A·n_B|G| = m_A n_B|G|.
   ⇒ H_X ∈ Mat_{m_A m_B|G| × (n_A m_B + m_A n_B)|G|}.
   H_Z = [I_{n_A} ⊗ (B♮)^⊤ , (♮A)^⊤ ⊗ I_{n_B}] ⇒ H_Z ∈ Mat_{n_A n_B|G| × (n_A m_B + m_A n_B)|G|}
   (columns agree with H_X — required for CSS ✓; Prop. 2.9 gives H_X H_Z^⊤ = 0).
4. Code length = number of columns:
   **N = (n_A m_B + m_A n_B)·|G|**.
5. Square matrices m_A = m_B = n_A = n_B = m: N = (m·m + m·m)·|G| = 2m²|G|.
6. Q₈: |G| = 8 ⇒ **N = 16m²** ⇒ m = 1..5: **16, 64, 144, 256, 400** ✓.
7. Cross-check vs original paper: their Example 3.10 uses A, B ∈ Mat_m(F₁₁[D₁₈₀]),
   |G| = 180 ⇒ N = 2m²·180 = 360m² → 360, 1440, 3240, 5760, 9000 — exactly their
   Table 1 values ✓ (same formula, different |G|).
8. Notes: (a) subgroup mode (A over F_q[⟨i⟩] embedded in F_q[Q₈]) has the same N —
   length depends on the LP algebra Q₈, not the subgroups; (b) rows of H_X = 8m²,
   H_Z = 8m² (square case); (c) Prop. 2.12 (MDPC) applies since m_A ~ n_B etc. are
   equal-order ⇒ check weights O(√N).

---

## 6. Issue 5 — literature and novelty (verified metadata + dataset audit)

### 6.1 Related work (metadata checked via arXiv/HAL this session)
| Work | Authors | ID / venue | Contribution | Difference |
|---|---|---|---|---|
| Dihedral Quantum Codes (base) | Willenborg, Borello, Horlemann, Islam | arXiv:2310.15092v3; J. Algebra Appl. DOI 10.1142/S0219498825410282 | LP CSS over F_q[D_{2n}]: dimension formula, induced codes, distance bound, [[360,192,8]]₁₁ | We transplant to Q₈ (all theorems rederived) |
| Quantum two-block group algebra codes | Lin, Pryadko | arXiv:2306.16400; Phys. Rev. A 109, 022407 (2024) | 2BGA = smallest (1×1) LP codes over arbitrary finite groups; equivalence criteria; enumeration W ≤ 8, n ≤ 100/200; data repo | 1×1 binary only; no component dimension formula, no induced codes, no Q₈ theory. **Contains binary Q₈ instances (§6.2)** |
| Abelian and non-abelian quantum two-block codes | Wang, Lin, Pryadko | arXiv:2305.06890 (2023) | 2BGA dimension formulas, nonabelian criterion, distance bound; A₄ [[24,5,3]]₂ | Same: general 1×1 binary, no Q₈ theory |
| Block components of generalized quaternion group codes | Willenborg | arXiv:2501.01502 (2025) | **Classical** codes in F_q[Q_{4n}]: block decomposition via idempotents | Classical, not LP/quantum; direct predecessor of our §2 — cite prominently |
| Dualities of dihedral and generalised quaternion codes | Sales-Cabrera, Soler-Escrivà, Sotomayor | arXiv:2512.07354 (2025) | Wedderburn of F_q[Q_n]; Euclidean/Hermitian duals; quantum codes via Hermitian self-orthogonality; F_{q²} isomorphism | Different quantum construction; not LP; no distance bound of Thm 3.8 type |
| New codes from algebras of direct products of groups | Grassl, Sales-Cabrera, Soler-Escrivà, Sotomayor | arXiv:2412.09695 (2024) | Wedderburn for direct products of cyclic/dihedral/Q_{4n}; linear+quantum codes | Group-code constructions, not LP over Q₈ |
| Quantum Codes from Group Codes | Bag, Panario | arXiv:2412.13616 (2024) | Linear/quantum codes from group rings; remark on Q_{4n} | Not LP; not Q₈-specific |
| Primitive decompositions of idempotents | Dai, Li | arXiv:2205.00435 (2022) | Explicit ℂ[D₈]≅ℂ[Q₈] with idempotent sets | Complex case; cited for our lemma |
| High-rate qLDPC processors (mitten codes) | Bhardwaj et al. | arXiv:2607.28795 (2026) | Binary LP over non-abelian F₂[G]; hardware/decoder focus | Engineering focus; abstract does not name Q₈ (full text = Phase-0 item P0.2) |
| Lifting Lifted Product Codes | Hirasaki, Lee | arXiv:2607.28621 (2026) | LP via group extensions/graph lifts | Different direction |
| Panteleev–Kalachev (base refs [14,15]) | Panteleev, Kalachev | IEEE TIT 68(1) (2021) 213–229; STOC 2022 375–388 | Lifted products; asymptotically good qLDPC | Framework we build on |

**Verified vs assumption:** VERIFIED this session (six query strings recorded in
RESULTS_LOG; plus dataset inspection): no paper with LP CSS codes over F_q[Q₈] carrying
a component-wise dimension formula, induced-code theory, and subgroup distance bound was
found. ASSUMPTION (not proven): absence ≠ nonexistence; a systematic sweep (P0.1) will
finalize the wording of the novelty statement.

### 6.2 Dataset verification — exact files, GAP ids, convention (item 5)

**Source:** github.com/QEC-pages/2BGA-codes (companion to arXiv:2306.16400), re-cloned
this session; archives `nonabelian.zip`, `abelian.zip`.

**Convention (README.md of the repo, quoted):** each row is
`[group order ℓ, group number m, dimension k, distance d, [indices of non-identity terms of a], [indices of non-identity terms of b]]`
where **m is the group number in the GAP Small Groups Library**, element indices follow
**GAP's default element ordering**, a = 1 + Σ g_i, b = 1 + Σ g_j, code length **n = 2ℓ**
(README, kd.sh: "n=2ℓ is twice the group size"), field **GF(2)** (2BGA.gap: `F := GF(2)`).
Column 2 = GAP id is independently confirmed by `2BGA.gap` (`ss := IdSmallGroup(grp)[2]`).

**GAP ids used (verified against multiple independent sources — Groupprops, GAP forum
archive, GAP-transcript of Jack Schmidt, Wikipedia's GAP column):**
- Order 8: (8,1) = C₈, (8,2) = C₄×C₂, **(8,3) = D₈, (8,4) = Q₈**, (8,5) = C₂³.
- Order 10: (10,1) = D₁₀, (10,2) = C₁₀; order 12: (12,1) = Dic₁₂, (12,2) = C₁₂,
  (12,3) = A₄, (12,4) = D₁₂, (12,5) = C₆×C₂.
- **Q₈ = SmallGroup(8,4)** — NOT (8,5) (that id is C₂³; (8,5) is GAP-3-catalogue/
  Hall-Senior numbering for Q₈ — an earlier note of ours conflated the two and is
  hereby corrected).

**Archive partition check (done this session):** per order, the two archives partition
the group ids exactly by abelianness — order 8: abelian.zip {1,2,5} = {C₈, C₄×C₂, C₂³},
nonabelian.zip {3,4} = {D₈, Q₈}; order 10: {2} = {C₁₀} vs {1} = {D₁₀}; order 12:
{2,5} = {C₁₂, C₆×C₂} vs {1,3,4} = {Dic₁₂, A₄, D₁₂}; order 16: 5 abelian ids vs 9
nonabelian ids (total 14 ✓). The convention is consistent — no ambiguity remains.

**Q₈ rows = all rows with first two columns `8 4`, all in `nonabelian.zip`** (14 files
contain order-8 rows; the id-4 rows, verbatim, with resulting [[n,k,d]]₂ = [[16,k,d]]₂):

| file (in nonabelian.zip) | row: ℓ id k d [a-indices] [b-indices] | code |
|---|---|---|
| diswtnonabelian_wt4wtL2_order8_k2.txt | `8 4 2 4 [1,2] [1,3]` | [[16,2,4]]₂ |
| diswtnonabelian_wt6wtL2_order8_k2.txt | `8 4 2 4 [2] [2,3,4]` | [[16,2,4]]₂ |
| diswtnonabelian_wt6wtL2_order8_k4.txt | `8 4 4 3 [2] [2,3,5]` | [[16,4,3]]₂ |
| diswtnonabelian_wt6wtL2_order8_k4.txt | `8 4 4 4 [2] [2,3,7]` | [[16,4,4]]₂ |
| diswtnonabelian_wt6wtL2_order8_k6.txt | `8 4 6 2 [4] [2,3,8]` | [[16,6,2]]₂ |
| diswtnonabelian_wt8wtL2_order8_k2.txt | `8 4 2 4 [2] [2,3,4,5,7]` | [[16,2,4]]₂ |
| diswtnonabelian_wt8wtL2_order8_k4.txt | `8 4 4 4 [2] [2,3,4,5,6]` | [[16,4,4]]₂ |
| diswtnonabelian_wt8wtL2_order8_k8.txt | `8 4 8 2 [4] [2,3,4,6,7]` | [[16,8,2]]₂ |
| diswtnonabelian_wt8wtL4_order8_k10.txt | `8 4 10 2 [2,4,6] [3,4,7]` | [[16,10,2]]₂ |
| diswtnonabelian_wt8wtL4_order8_k2.txt | `8 4 2 4 [2,3,4] [2,3,6]` | [[16,2,4]]₂ |
| diswtnonabelian_wt8wtL4_order8_k4.txt | `8 4 4 2 [2,3,4] [2,3,4]` | [[16,4,2]]₂ |
| diswtnonabelian_wt8wtL4_order8_k4.txt | `8 4 4 3 [2,3,4] [2,3,5]` | [[16,4,3]]₂ |
| diswtnonabelian_wt8wtL4_order8_k6.txt | `8 4 6 4 [2,3,5] [2,3,8]` | [[16,6,4]]₂ |
| diswtnonabelian_wt8wtL4_order8_k8.txt | `8 4 8 2 [2,3,5] [2,3,5]` | [[16,8,2]]₂ |

**Conclusion (robust):** binary 1×1 Q₈ LP codes — including **[[16,6,4]]₂** and
**[[16,4,4]]₂** — are already in the published enumeration. Our paper must cite this
and claim novelty for theory + q-ary + MDPC, not for the existence of Q₈ LP codes.
(P0.3 will independently recompute k for these rows with our own mod-2 rank code as a
double check of both the dataset and our implementation.)

---

## 7. Issue 6 — separation of contributions

**(a) Previously known (external literature — cited, not claimed):**
- Lifted-product construction and its chain-complex origin (Panteleev–Kalachev);
  2BGA codes and binary enumerations (Lin–Pryadko; Wang–Lin–Pryadko).
- Wedderburn structure F_q[Q₈] ≅ F_q⁴ ⊕ Mat₂(F_q); ℂ[D₈]≅ℂ[Q₈] (Dai–Li);
  F_{q²}[Qₙ]≅F_{q²}[D_{₂n}] (Sales-Cabrera et al.); block components of classical
  F_q[Q_{4n}] codes (Willenborg 2025).
- General induced-ideal fact [ℓ,k,d] → [|G|,|Γ|k,d] (base refs [19,21]);
  character theory; Wedderburn–Artin; Wedderburn's little theorem; CSS framework;
  MDPC definition.
- Existence of binary Q₈ 1×1 LP codes (Lin–Pryadko dataset, §6.2).

**(b) Transferred from the base paper (with Q₈ verification of hypotheses):**
- §2 wholesale: Defs 2.1–2.3, Prop 2.4 (principality), Defs 2.5/2.8/2.10, Lem. 2.7,
  Props 2.9/2.12, Rem. 2.11 — group-independent; N-formula rederived (§5).
- Lemma 3.1, Prop 3.2 (field-level); Lemma 3.7 (abelian-H lemma, applied with H = Z).
- Theorem 3.8 statement and proof (floor), with hypotheses verified for the Q₈
  configuration and with addenda T3a, T3b — the argument itself is transferred.

**(c) Newly proved (the paper's new results):**
1. T1 — closed-form dimension formula for LP(A,B) over F_q[Q₈] (5-component structure).
2. T2a — induced-code theorem Z ↪ Q₈: [2,k,d] → [8,4k,d] + explicit component decomposition.
3. T2b — induced-code theorem C₄ ↪ Q₈: [4,k,d] → [8,2k,d] + component decomposition with
   the q mod 4 case split.
4. T3a — Z-block lemma; T3b — single-ordering reduction lemma (supporting lemmas).
5. T4 — distance corollary D ≥ ⌊d₀/2⌋ for the (⟨i⟩,⟨j⟩,Z) configuration.
6. Worked example with fully verified parameters (below).
(Background §2 lemma is cited/reproved for self-containedness — explicitly not claimed
as new mathematics.)

**(d) Computationally verified examples:**
- Idempotent structure (orthogonality, dims 1,1,1,1,4) for q = 5,11,13,17,19 — script.
- T1 formula vs mod-q ranks, ≥ 50 random instances, both modes, several q.
- T2a/T2b dimensions and component blocks on ≥ 10 ideals each (q = 11 and q = 13).
- T3a/T3b matrix identities on ≥ 20 / ≥ 10 instances.
- Worked example: q = 11, m = 1..5, N = 16, 64, 144, 256, 400; K from T1; d₀ certified
  (P0.4); D_exact by enumeration for N = 16, 64; bound D ≥ d₀/2 confirmed.
- Benchmark line against [[16,6,4]]₂ / [[16,4,4]]₂ (§6.2) for context only.

---

## 8. Theorem-transfer table (corrected)

| Original | Disposition | Detail |
|---|---|---|
| §2.1–2.4 (all) | Unchanged; N-formula rederived §5 | group-independent |
| Structure lemma F_q[Q₈] | **Add** as cited lemma (§2) | explicit idempotents, class correspondence, char ≠ 2 |
| Lemma 3.1, Prop 3.2 | Unchanged | field-level |
| **Thm 3.3** | **Replace**: T1 dimension formula (NEW) | row constraint H2; five components; Mat₂ ⇒ 2m×2m images |
| §3.2, **Thms 3.4–3.5** | **Replace**: T2a + T2b (NEW) | Z: index 4; C₄: index 2 with q mod 4 split; dihedral divisibility machinery NOT transferred — component-language conditions instead |
| Lemma 3.7 | Unchanged | H = Z |
| **Thm 3.8** | **Transfer statement+proof with T3a, T3b** | floor: **D ≥ ⌊d₀/2⌋**; no ceiling anywhere |
| Rem. 3.9 | **Rewrite** | trivial intersection impossible; config unique up to Aut(Q₈) + G_A ↔ G_B swap |
| Ex. 3.10, Tables | **Replace**: worked example (q=11, even d₀) | N = 16m²; exact D at N = 16, 64 |
| Intro/Conclusion | **Reframe** | cite 2BGA/mitten/Willenborg/Sales-Cabrera; novelty = theory package; Q₄n = future work; no "first nonabelian MDPC" claim |

---

## 9. Workflow and Phase-0 checklist

Environment: Python + numpy only (no MAGMA/Sage/GAP available). All rank computations
use **proper mod-q Gaussian elimination**. MAGMA scripts may be written in parallel for
reader reproducibility but are not executed here. Record everything in RESULTS_LOG.md
and verification/.

### Phase-0 checklist (exact tasks, outputs, verification criteria) — run BEFORE any proof work

| # | Task | Exact output | Verification criterion |
|---|---|---|---|
| P0.1 | Systematic literature sweep: queries = "quaternion group quantum code", "Q8 lifted product code", "generalized quaternion CSS code", "group algebra quantum code dimension distance", "quaternion MDPC"; databases = Google Scholar, arXiv (quant-ph, cs.IT, math.RA), zbMATH; forward+backward citation chase on arXiv:2310.15092, 2306.16400, 2501.01502, 2512.07354, 2305.06890 | RESULTS_LOG section "Phase-0 literature": query strings, dates, hit lists; each candidate paper marked included (with metadata) or excluded (with reason) | ≥ 3 databases searched + citation chase complete; novelty paragraph drafted whose strength matches findings; no unverified absence claims |
| P0.2 | Full-text check of arXiv:2607.28795 (mitten codes) and arXiv:2607.28621: which finite groups are used; does Q₈ appear; is any dimension theory present | RESULTS_LOG entry "Phase-0 mitten/lifting check" with quoted group names | Explicit yes/no on Q₈ and on overlap with T1–T4 |
| P0.3 | Dataset re-verification: re-clone 2BGA-codes; extract all rows `8 4 …` from nonabelian.zip; implement mod-2 rank of H_X, H_Z for 1×1 (m=1) LP from the a,b index lists; recompute k = N − rk H_X − rk H_Z for ≥ 10 Q₈ rows | verification/check_2bga.py + RESULTS_LOG table row → [[16,k,d]] reproduced | k reproduced for ≥ 10 rows (incl. the [[16,6,4]] and [[16,4,4]] instances); n = 16 confirmed; any mismatch investigated before Phase 1 |
| P0.4 | Classical-code candidates for the worked example: q = 11; length 4m (m = 1..5); find codes with **even** d₀, k in a useful range; certify d₀ by full codeword enumeration whenever k ≤ 7 (11⁷ ≈ 1.9·10⁷ feasible), else by exhaustive minimum-weight search over support patterns with linear-algebra completion | verification/classical_codes_q11.py + RESULTS_LOG list: (m, generator matrix, k, d₀, certification method) | d₀ even and certified for each m used in the paper's table; generator matrices stored verbatim |
| P0.5 | Scope sign-off: confirm the binding scope (§0) and the floor-only bound decision | user confirmation recorded in RESULTS_LOG | explicit user approval logged |
| P0.6 | Verification infrastructure: mod-q Gaussian elimination with unit tests (hand-computed matrices, q ∈ {5,11,13}); mod-2 variant; idempotent checker | verification/modq_rank.py + test output in RESULTS_LOG | all tests green before Phase 1 |

### Phases 1–7 (after Phase 0)

| Phase | Content | Gate |
|---|---|---|
| 1 | Structure lemma §2: statement, proof, explicit idempotents | idempotents/orthogonality/dims verified by script, ≥ 3 fields |
| 2 | T1 dimension formula: derive + prove | formula == mod-q ranks, ≥ 50 instances, both modes |
| 3 | T2a + T2b induced codes: statements + proofs (component restrictions, q mod 4 split) | predicted dims/components == computation, ≥ 10 ideals each, q = 11 and 13 |
| 4 | T3a, T3b proofs; T4 corollary (hypotheses, floor proof); d₀ from P0.4; exact D at N = 16, 64 | bound ≤ D_exact on all instances; no gaps in T3a/T3b |
| 5 | Worked example + appendix tables (single source of truth: one script regenerates every number) | end-to-end reproducible run |
| 6 | LaTeX manuscript, section by section, each finalized before the next | every theorem proof-checked + computationally re-verified; positioning per P0.1 |
| 7 | Full re-run of all verification; notation diff vs original | RESULTS_LOG all green; open issues closed or listed |

**Record-keeping:** this plan (versioned), RESULTS_LOG.md (checks, outputs, open
issues), verification/ (scripts). Section-by-section finalization as instructed.

---

## 10. Open issues

1. T1 exact weights/multiplicities (Phase 2).
2. T2b component tables for both q mod 4 cases (Phase 3).
3. Worked-example classical codes (Phase 0, P0.4).
4. Optional Q₈-vs-D₈ parameter comparison table (decide after Phase 2; D₈ rows with id 3
   are already extracted for this purpose).
5. Title and final theorem numbering (Phase 6).
6. Ceiling-type bound: **excluded**; may be revisited only as separate future work after
   a complete rigorous proof and explicit approval.

---

*Status: planning gate complete (v2.1). Awaiting explicit approval before any manuscript
work. Original PDF unmodified.*
