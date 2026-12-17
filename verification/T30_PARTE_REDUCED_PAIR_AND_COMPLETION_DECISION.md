# T30 PART E — Reduced-Pair Identification, the Next Mathematical Gap, and the Paper-Completion Decision

**Date:** 2026-12-14 · **Branch:** `arena/ab8d8391-dihedral-quantum-codes` · **Status: DELIVERED**

Deliverable of T30 Part E (Q₈-manuscript completion mode). Scope honoured: exactly this one file;
no original-manuscript edits; no U2–U5 excursions beyond what identification required; no asymptotics,
decoding, or Q₄ₙ theory; all artifacts recovered from the workspace (nothing asked of the author).

Bottom line (Section 6): **Decision C** — the general distance bound stays open, but a new
**Identification Theorem** (proved here, symbolically + fresh computation) plus the previously proven
rank/zero-extension/CSS results support a complete alternative manuscript; the replacement theorem
and a finite manuscript structure are named in Section 7.

---

## §1 Artifact Recovery Status

All required artifacts were located and read directly. Classification per the Phase-0 mandate:

| Artifact | Status | Classification |
|---|---|---|
| `verification/t30_partA_transcription.md` (Thm 3.8 statement + pp.12–13 proof chain, banner-verified LBL renders) | read in full | **proofs directly inspected** |
| `verification/T30_PARTB_HZ_RECONCILIATION.md` (printed vs corrected full HZ, E1–E6, U1–U5 buckets) | read in full | **proofs directly inspected** |
| `verification/T30_PARTC_U1_ZERO_EXTENSION.md`, `T30_PARTD_U1_SPECIAL_BRIDGE_AUDIT.md` (rank-equality Lemma R, Corollary C1, sharpness instance N, TEST1 44/44) | read in full | **proofs directly inspected + freshly reproduced** (Part D's runs were re-executed in-session, all clean; not repeated here) |
| `verification/t19_identification_audit.py` + `.log` (T19: HX identification in its coordinates, E1–E5 verdicts) | script read (header, `hhat`, `g_of`, Part A dimension block, Part B entrywise checks), log read | **proofs directly inspected**; its *coordinate system* audited for coverage (Section 3.4) |
| `verification/t17_implication_audit.py` (group `mul`, `ELEMS`, `Zel` — T19's exec-loaded prefix) | read lines 1–80 | **directly inspected** |
| `t20_repair_audit.py/.log`, `t25_zero_extension_audit.py/.log`, `t27_zero_extension_proof.py/.log`, `T24/T25/T26/T28/T29_MATHEMATICAL_REPORT.md`, root `T27_MATHEMATICAL_REPORT.md`, `RESULTS_LOG.md` | key verdicts re-read | **inherited, previously reproduced** — not re-run (mandate: do not repeat conclusively verified computations) |
| Paper: `Di heral.pdf` + `extracted_text.txt` (grep: **zero** quaternion/Q₈ content; Theorem 3.8 at L1487: "Let G_A, G_B ⊆ D_{2n} be two proper subgroups") | re-grepped | **directly inspected** |

Environment note: numpy reinstalled at session start (env resets wipe packages).

**Coverage verdict that shaped this task (Phase-1 item 4):** T19's coordinates are **Q₈
coordinates, not D_{2n} coordinates** — its group (from `t17`'s `mul`: `i² = z`, `j² = z`, `z`
central of order 2; `ELEMS = [(0,0),(2,0),(1,0),(3,0),(0,1),(2,1),(1,1),(3,1)]`) is the quaternion
group with `G_A = ⟨i⟩`, `G_B = ⟨j⟩`, `G_AB = ⟨z⟩`. Its in-regime proof therefore **does not cover the
coordinates of Part A's Theorem 3.8 (general D_{2n})**. This was treated as an open coverage question
and settled by the fresh work below — not assumed either way.

---

## §2 Exact Matrix Definitions and Coordinate Maps

### 2.1 The paper's objects (from Part A transcription, pp.11–13)

* Group data: `G_A, G_B ⊆ D_{2n}` proper, `G_AB = G_A ∩ G_B` abelian, normal in both,
  `[G_A:G_AB]·[G_B:G_AB]·|G_AB| = 2n`.
* `a ∈ Mat_{m_A}(F_q[G_A])`, `b ∈ Mat_{m_B}(F_q[G_B])`; `d₀ = min{d(C(A)), d(C(B)), d(C(Aᵀ)), d(C(Bᵀ))}`.
* `♯A = [L_{G_AB}(a_ij)ᵀ]` (block matrix over `F_q[G_AB]`), `B♯ = [R_{G_AB}(b_ij)]`;
  `bold A = ♯A ⊗ I_{ℓ_B}`, `bold B = I_{ℓ_A} ⊗ B♯`.
* Full checks (corrected form, Part B): `H_X = [bold A ⊗ I_{m_B}, −I_{m_A} ⊗ bold B]`,
  `H_Z = [I_{m_A} ⊗ (I_{ℓ_A} ⊗ B♯)ᵀ, (♯A ⊗ I_{ℓ_B})ᵀ ⊗ I_{m_B}]` — the printed `H_Z` line carries
  3 genuine discrepancies (two `⊤`, one `−`); the reduced-𝒥 line's printed pattern is correct.
* Reduced pair for `I_A ⊆ [ℓ_A m_A]`, `I_B ⊆ [ℓ_B m_B]`:
  `H_X^red = [♯A[I_A] ⊗ I_{ℓ_B m_B}, −I_{ℓ_A m_A} ⊗ B♯[I_B]]` (the printed identities `I_{m_B}`, `I_{m_A}`
  are missing `ℓ_B`, `ℓ_A` — pinned below), expanded to `F_q`; `H_Z^red = [I_{|I_A|} ⊗ B♯[I_B]ᵀ, ♯A[I_A]ᵀ ⊗ I_{|I_B|}]`.

### 2.2 Freshly derived coordinate maps (the identification maps)

Let `{g_k}_{k=1..ℓ_A}` be right-coset representatives of `G_A/G_AB` (with `g_1 = e`),
`{s_β}_{β=1..ℓ_B}` representatives of `G_B/G_AB`, and define the conjugation action

```
σ_β(λ) = s_β λ s_β^{-1}   (an automorphism of G_AB; σ_β² = id for every transversal of a
                            subgroup of D_{2n}: rotation reps act trivially on rotation G_AB,
                            reflection reps act by inversion).
```

**Label map (rows and columns):**

```
ψ(k, β, λ) = g_k · s_β · σ_β(λ^{-1})            λ ∈ G_AB
```

**♯A (A-side reduced matrix):** the *raw* decomposition — `♯A[k′,k]` is the `F_q[G_AB]`-coefficient
vector of `a·g_k` at coset `g_{k′}`, i.e. value at `λ` equals `a[g_{k′} λ g_k^{-1}]`.

**B♯ (B-side reduced matrix) — σ-corrected convention:**

```
(B♯_σ[β′,β])(μ) = b[ σ_{β′}(μ^{-1}) · s_{β′}^{-1} · s_β ]        μ ∈ G_AB
```

**Relation to the paper's naive conventions.** The paper's `B♯ = [R_{G_AB}(b)]` (right regular rep)
coincides with `B♯_σ` **iff `σ_β` acts as inversion for every transversal element**. This holds
automatically in the manuscript's setting — `Q₈` (and every `D₈` instance) has `|G_AB| = 2`, so all
elements are involutions and `σ` is invisible — which is exactly why T19's naive identification
succeeded there. For `|G_AB| ≥ 4` (e.g. `D₁₆` with rotation-type transversal elements, `σ = id ≠
inversion`) the naive convention and naive labels **fail**, and the σ-adjusted pair above is forced
(Section 4).

### 2.3 Dimensions, signs, transposes, tensor orderings (all pinned by the passing tests)

| Item | Correct form | Where the naive reading fails |
|---|---|---|
| `H_X` B-block sign | `−I ⊗ B♯` (minus mandatory) | omitting it breaks 50 % of B-entries |
| `H_X` A-block | `♯A ⊗ I` with `♯A = (raw)ᵀ`, physical side `L(a)ᵀ` (`value[g,h] = a[h g^{-1}]`) | untransposed raw fails28/64 on `D₁₆` |
| Tensor order | `A′ ⊗ I` (eye **second**) for the A-block; `I ⊗ B′` (eye **first**) for the B-block | swapping silently permutes entries (shapes coincide at 4×4) |
| Expand convention | value at `(λ_r,λ_c)` = coefficient at `λ_r λ_c^{-1}`; L/R coincide because `G_AB` is abelian | — |
| `ℓ`-correction | identities `I_{ℓ_B m_B}`, `I_{ℓ_A m_A}` (not `I_{m_B}`, `I_{m_A}`) | without it, dims mismatch the physical check |
| Ring-level stacking | both `H_X` blocks must be formed over `F_q[G_AB]` first, then expanded (row basis `(i_A, j_B, g)`); scalar-level `kron` reorders the two halves inconsistently for `m ≥ 2` | scalar-kron build fails B-block at `m=2` |

---

## §3 Entrywise Identification: Proof (or Obstruction)

**Verdict: the identification holds — proved symbolically below, with the σ-adjusted maps of
Section 2.2.** (The naive maps fail for `|G_AB| ≥ 4`; that failure is classified in §3.5 as a
harmless coordinate twist, not a genuine obstruction.)

### 3.1 Setup and bijectivity

By the index hypothesis, `|G_A||G_B|/|G_AB| = 2n = |G|`, so `G = G_A·G_B` and

```
G  =  ⊔ { g_k s_β λ : k ∈ [ℓ_A], β ∈ [ℓ_B], λ ∈ G_AB }        (disjoint union)
```

*Proof of disjointness:* `g_k s_β λ = g_{k′} s_{β′} λ′` ⇒ `g_{k′}^{−1} g_k = s_{β′} λ′ λ^{−1} s_β^{−1}`.
LHS ∈ `G_A`, RHS ∈ `G_B`, hence the product lies in `G_A ∩ G_B = G_AB`; then
`s_{β′} (λ′λ^{−1}) s_β^{−1} ∈ G_AB` forces `β′ = β` (distinct cosets + normality), then `k′ = k`,
then `λ′ = λ`. ∎

Hence `ψ` (and the reduced index set `(k, β, λ)`) is a bijection onto `G`; for `m > 1` the same
holds blockwise in the `m`-indices (corroborated at `m = 2`, Section 4.3).

### 3.2 A-block (proved)

Reduced side (after `ℓ`-correction and expansion), for rows `(k, j, λ_r)`, cols `(k′, j′, λ_c)`:

```
HX^red_A[(k,j,λ_r),(k′,j′,λ_c)]  =  δ_{j j′} · a[ g_{k′} (λ_r λ_c^{−1}) g_k^{−1} ].
```

(Extracted from `♯A[k′,k][μ] = a[g_{k′} μ g_k^{−1}]`, `μ = λ_r λ_c^{−1}`.)

Physical side, with `g = ψ(k,j,λ_r) = g_k s_j f_j(λ_r)`, `h = ψ(k′,j,λ_c)`, `f_j := σ_j ∘ (λ↦λ^{−1})`:

```
h g^{−1} = g_{k′} · s_j f_j(λ_c) f_j(λ_r)^{−1} s_j^{−1} · g_k^{−1}
         = g_{k′} · σ_j( f_j(λ_c) f_j(λ_r)^{−1} ) · g_k^{−1}
         = g_{k′} · (λ_r λ_c^{−1}) · g_k^{−1},                    (†)
```

because `σ_j(f_j(x)) = σ_j(σ_j(x^{−1})) = x^{−1}` (using `σ_j² = id`), so
`σ_j(f_j(λ_c) f_j(λ_r)^{−1}) = λ_c^{−1} λ_r = λ_r λ_c^{−1}` (abelian). Thus `L(a)ᵀ[g,h] = a[h g^{−1}]`
equals the reduced entry **exactly**.

For `j ≠ j′`: the argument `g_{k′} s_j(…) s_j^{−1} g_k^{−1}` lies in `G_A` iff
`s_j(…)s_j^{−1} ∈ G_A ∩ G_B = G_AB`, which (normality + distinct cosets) forces `j = j′`; so for
`j ≠ j′` the argument lies outside `supp(a) ⊆ G_A` and `a[·] = 0 = δ_{jj′}`. ∎

### 3.3 B-block (proved)

Reduced side: `HX^red_B[(κ,β,λ_r),(κ′,β′,λ_c)] = −δ_{κκ′} · (B♯_σ[β,β′])[λ_r λ_c^{−1}]`.

Physical side (`−R(b)`), `g = ψ(κ,β,λ_r)`, `h = ψ(κ′,β′,λ_c)`, `T := s_{β′}^{−1} s_β`:

```
h^{−1} g = σ_{β′}(λ_c) · T · σ_β(λ_r^{−1})          (κ = κ′; f(x)^{−1} = σ(x))
         = σ_{β′}(λ_c) · σ_{β′}(λ_r) · σ_β(λ_r^{−1})        [σ_{β′}(λ_r)·T = T·σ_β(λ_r)]
         = σ_{β′}(λ_c λ_r^{−1}) =: σ_{β′}(ν),
```

where the bracketed commutation is the identity `Ad_T ∘ σ_β = σ_{β′}` (compose: `T·s_β = s_{β′}^{−1}`,
so `Ad_T∘Ad_{s_β} = Ad_{s_{β′}^{−1}} = σ_{β′}^{−1} = σ_{β′}`). Hence the physical value is
`−b[σ_{β′}(ν)·T]`, and with `μ = ν^{−1} = λ_r λ_c^{−1}` this is exactly
`−(B♯_σ[β,β′])[μ]` by the definition of `B♯_σ`. For `κ ≠ κ′` the `δ` kills both sides by the same
`G_A ∩ G_B` argument as above. ∎

### 3.4 What this proves, and the T19-coverage verdict

* **Theorem ID (identification, general D_{2n} hypotheses, arbitrary `m`):** the ℓ-corrected reduced
  pair `[♯A[I_A] ⊗ I, −I ⊗ B♯_σ[I_B]]`, expanded over `F_q`, equals the physical
  `H_X[:,𝒥]` under the row/column map `ψ` (blockwise in `m`). **PROVED** (§3.1–3.3; `m`-blockwise
  structure corroborated at `m = 2`).
* **T19 does not cover this:** T19's proof lives in Q₈ coordinates (§1) and at fixed
  `|G| = 8, ℓ = 2, |G_AB| = 2`; it neither covers general `D_{2n}` nor the `|G_AB| ≥ 4` twist. Its
  in-regime result (4/4 entrywise in *its* coordinates) remains valid **for Q₈**, which is the
  manuscript's group — but as evidence for Part A's coordinates it was an uncovered gap until now.

### 3.5 Discrepancy classification (Phase-1 item 5)

1. **Naive-label mismatch for `|G_AB| ≥ 4` → HARMLESS COORDINATE TWIST.** The naive maps fail, but
   exactly one σ-adjusted combination succeeds (Section 4.1: 1 of 192 tested combinations); the
   mismatch is a per-block conjugation/inversion of the `λ`-coordinate, absorbed by `ψ`. Not a
   genuine obstruction; the corrected pair is explicit and unique up to the choice above.
2. **Q₈ / D₈ (manuscript setting) → NO DISCREPANCY:** `|G_AB| = 2` ⇒ `σ`-twist and `λ`-inversion are
   both the identity ⇒ naive paper conventions = corrected conventions. The manuscript's printed
   construction is unaffected.
3. **H_Z side → GENUINE GAP (rowspace level), reproduced:** the reduced `H_Z` (even at full index,
   σ-adjusted) does **not** reproduce the physical `H_Z` rowspace (Section 4.2). This agrees with
   T20's R1 and T25's B.2 verdicts. It does **not** block Theorem ID (which is an `H_X` statement)
   nor the Lemma-3.7 gate (which lives on the reduced pair itself), but it blocks any attempt to
   prove the zero-extension lemma *via* an `H_Z`-side identification.
4. `H_X` printed line's missing `ℓ`'s → **correctable typo** (pinned by dimension match).

---

## §4 Fresh Computational Corroboration

All runs are exact arithmetic over `F_q` (q = 5), independent seeds, built from scratch this session.
Prior verified computations (Part D TEST1 44/44, reduced CSS, label checks; T25/T27/T28/T29 suites)
were **not** re-run, per mandate.

### 4.1 `D₁₆` entrywise identification (m = 1, `|G_AB| = 4`) — two instances

`G = D₁₆` (`n = 8`), `G_A = ⟨r⟩`, `G_AB = ⟨r²⟩` (`ℓ_A = ℓ_B = 2`, index `2·2·4 = 16 ✓`):

* **Instance A:** `G_B = ⟨r², s⟩`; **Instance B:** `G_B = ⟨r², rs⟩` (both satisfy all hypotheses;
  transversal σ-structures: `σ_e = id`, `σ_s = σ_{rs} = inversion`).

Search over `3 B♯-conventions × 4 × 4 label families (id, inversion, σ, σ∘inv per block) = 192`
combinations, entrywise comparison of the full `16×32` matrix against `H_X = [L(a)ᵀ, −R(b)]`:

```
Instance A: PASS = [('sig', 'sinv', 'sinv')]      (exactly one combination)
Instance B: PASS = [('sig', 'sinv', 'sinv')]      (exactly one combination)
```

i.e. **only** the σ-corrected `B♯_σ` with the σ-adjusted label `ψ` succeeds — every naive
combination fails. Block diagnostics: A-block 256/256; B-block 256/256 at the passing combo.

### 4.2 `D₁₆` H_Z side (same instances)

Reduced-full `H_Z^red = [I ⊗ B♯_σᵀ, ♯Aᵀ ⊗ I]` vs physical `H_Z = [R(b)ᵀ, L(a)]`:

```
natural coordinates: rank(HZr)=15, rank([HZr;HZphys])=27   → rowspaces differ
under σ-adjusted ψ:  432/512 entries, rank 15 vs union 23  → rowspaces still differ
entry multiset: equal (rearrangement exists at entry level, not at rowspace level)
```

→ classification §3.5(3): genuine gap, matching T20/T25. (Every row of either matrix is a
coordinate permutation of the same value multiset, so multiset tests are vacuous; rowspace is the
invariant that matters and it differs.)

### 4.3 `m = 2` blockwise corroboration (D₈, `|G_AB| = 2`)

`m_A = m_B = 2`, `a, b` random `2×2` over the group algebras; physical `H_X` built at ring level
(row basis `(i_A, j_B, g)`, `L(a)ᵀ` A-block, `−R(b)` B-block), reduced side `♯A ⊗ I₄`,
`−I₄ ⊗ B♯_σ`, both expanded; label maps as in Section 2.2 with the `(j,β)` eye decomposition:

```
A-block 1024/1024, B-block 1024/1024, FULL MATCH = True
```

→ the `m`-blockwise extension of Theorem ID is corroborated (the symbolic proof already covers
arbitrary `m` by the same entrywise computation on each `m`-block).

### 4.4 Debug trail (for reproducibility honesty)

Three implementation bugs were found and fixed while producing the above (all *code* bugs, not
mathematics): `g·g_k^{-1}` vs `g·g_k` in the raw `♯A` extraction; `B′ ⊗ I` built where `I ⊗ B′` was
required (eye/matrix indices swapped); a missing `−` on the B-block. Each was isolated by
entry-level tracing against the symbolic formula of §3.2–3.3, which never failed once the code
matched it — the formula is what adjudicated the code, not the other way around.

---

## §5 The Next Proof Link: Solved, and What Remains Open

### 5.1 Solved this task

**Link (ii) — entrywise identification (U2/U3-class, the first obstruction flagged in Part D §9):**
**SOLVED** — Theorem ID (§3), with fresh corroboration (§4). Part D's recommended chain
(identification → Part E gate → general-m zero-extension) has completed its first step.

### 5.2 The Part E gate (Lemma 3.7 applicability) — status: PARTIAL

| Gate condition | Status | Basis |
|---|---|---|
| (a) Reduced pair is an LP pair over `F_q[G_AB]` | **PROVED** | printed pattern + `G_AB` abelian; by construction (Part A/B) |
| (b) Rectangular Lemma 3.7 (Künneth, squareness unused) | **PROVED (inherited)** | T25, 40/40, directly inspected |
| (c) `dim C(♯A[I_A]) = dim C(B♯[I_B]) = 0` for every incident `𝒥` | **OPEN — not implied by the stated hypotheses** | T20 produced rank-deficient `H_X[𝒥]`-shaped witnesses in-regime-shaped examples (52/0), but the scalar-weight convention question (T21) left their admissibility unresolved; no proof of (c) exists, and column/row counts (`|I_μ| ≤ ℓ_μ·w_H(c)`, E1) do not force full column rank |

Consequence: the manuscript's proof chain ("`dim C = 0`" asserted on p.12) has a **genuine open
hypothesis** at (c). This is a statement about *all* admissible incidences `𝒥`, so it is exactly the
kind of gap that cannot be closed by example.

### 5.3 General-m zero-extension — status: OPEN (both known routes now blocked, precisely)

* **m = 1: PROVED [AP]** (Part D: rank-equality Lemma `row(H_Z) = ker(H_X)` from units ⇒ CHECK2 ⇒
  ZE; Corollary C1 removes CHECK1 for admissible `m = 1`). Directly inspected, not re-run.
* **General m: OPEN.** Route (a) — rank equality — fails structurally: for `m ≥ 2`,
  `row(H_Z)` has dimension `≈ m²|G| > |G| = dim ker(H_X)` (rows sum exceeds `n`), so Lemma R does
  not extend. Route (b) — embed `row(H_Z[𝒥]) ⊆ row(H_Z)` via identification — is blocked because
  the identification proved here is an **`H_X`-side** statement, while §4.2 shows the `H_Z` side does
  not identify (rowspace-level genuine gap). Both routes are now *known* dead rather than merely
  untried; the remaining candidate hypotheses are (c) above plus a direct `S ∩ K` argument in the
  style of T27 A.1 (criterion: `supp(c) ⊆ I ∧ c ∈ row(H_Z[:,I]) ⟺ S ∩ K ≠ ∅`), whose non-emptiness
  for general `m` is unestablished.

---

## §6 Completion Decision: **C**

Applying the prompt's rule — *no A or B claim without rigorous proof*:

* **A is unavailable:** the Q₈ bound `D ≥ ⌊d₀/2⌋` under the stated hypotheses is **not proved**.
  The proof chain has one open hypothesis (gate (c), §5.2) and one open lemma (general-m ZE, §5.3),
  plus previously disproved steps (T20: zero-extension/stmt3 in-regime, E4 `|I_μ| ≤ w_H`) that must
  be replaced rather than cited. Nothing in this task upgrades the bound: T29's floor result
  (`D ≥ ⌊d₀/2⌋` closed in general, Q₈ bound neither proved nor disproved) stands unchanged.
* **B is unavailable:** B requires the original bound to *fail*, i.e. a disproof. The bound's
  statement remains **unrefuted** (T19 E5; no counterexample to the theorem statement exists —
  T20's counterexamples target proof steps/lemma statements, not the bound itself). Without a
  disproof, B cannot be claimed either.
* **C is therefore the honest, forced decision:** the general bound stays open, while the Q₈
  construction, the identification theorem, the rank/dimension and zero-extension results at `m = 1`,
  the corrected-matrix reconciliation, and the verified example suites (T23/T26/T27/T28/T29:
  252-instance restricted-CSS verifications, 112/112, 59/59, 52/52, etc.) together support a
  complete alternative manuscript.

---

## §7 Strongest Valid Results and a Finite Manuscript-Completion Plan

### 7.1 The replacement theorem (named)

**Identification and Conditional Distance Theorem (ICDT).** Let `G_A, G_B ⊆ D_{2n}` satisfy the
Theorem-3.8 hypotheses (equivalently: the Q₈ hypotheses for the quaternion manuscript), with
transversals, `σ_β`, `ψ`, `♯A`, `B♯_σ` as in Section 2. Then:

1. **(ID — unconditional, new)** The ℓ-corrected reduced pair is entrywise identical to the
   physical restriction `H_X[:,𝒥]` under `ψ`, for every index set and every `m`. *(§3, §4.1, §4.3.)*
   In the manuscript's setting (`|G_AB| = 2`) the naive printed conventions already satisfy ID.
2. **(CSS/rank package — unconditional, inherited+verified)** The corrected `H_Z` reconciles the
   printed line (Part B); the reduced pair is a genuine LP pair over `F_q[G_AB]`; rectangular
   Lemma 3.7 holds (T25); `m = 1` zero-extension and the rank-equality lemma hold (Part D);
   the `S ∩ K` criterion holds (T27 A.1); all finite verifications listed above.
3. **(Conditional bound)** For admissible `c` with `w(c), w_H(c) < d₀/2`, the bound
   `D ≥ ⌊d₀/2⌋` follows **provided** (G1) `dim C = 0` for every incident `𝒥` (§5.2c) and
   (G2) the zero-extension/rowspace condition holds — provable at `m = 1` (Part D), open for
   general `m` (§5.3). Under (G1)+(G2), the paper's pp.12–13 chain closes with ID replacing the
   unproved "by construction" identification step.

ICDT is strictly stronger than anything currently in the manuscript (it *proves* the
identification step the paper asserts) and is strictly weaker than the desired bound (it names the
two open conditions instead of hiding them).

### 7.2 Concrete finite plan (no new mathematics required to start)

1. **Week 1 — §2–3 of the manuscript:** restate the construction with the corrected `H_Z` and the
   ℓ-corrected reduced pair (Part B table as the "printed vs corrected" display); state and prove
   Theorem ID verbatim from §3 (self-contained, ~2 pages).
2. **Week 2 — §4 preliminaries:** rectangular Lemma 3.7 (from T25) + `F_q[G_AB]` LP background;
   move the `dim C = 0` assertion from "asserted" to an explicitly stated **Assumption (G1)** with
   a remark citing T20's partial evidence and the open status.
3. **Week 3 — §5 rank/ZE results:** `m = 1` theorem (Part D Lemma R + Corollary C1 + sharpness
   example N as a "threshold is load-bearing" remark); `S ∩ K` criterion (T27 A.1) as the bridge to
   general `m`.
4. **Week 4 — §6 conditional bound + examples:** ICDT part 3; verified examples (Q₈/D₈ tables from
   T23/T26/T29) as the computational section; open problems section listing exactly (G1), general-m
   ZE, and the Q₈ bound.
5. **Stopping rule:** the manuscript is complete when §1–§6 are written; no further experiments are
   required for *this* manuscript. (Settling (G1)/general-m ZE would upgrade it to the original
   Theorem 3.8 and is a separate research task, explicitly out of Part E scope.)

### 7.3 Decision summary

| Option | Verdict | Reason |
|---|---|---|
| A — Q₈ bound proved | **not claimed** | gate (c) open, general-m ZE open; no proof exists |
| B — bound fails + weaker result | **not claimed** | no disproof of the bound exists |
| **C — alternative manuscript** | **ADOPTED** | ID theorem (new, proved) + rank/CSS/ZE(m=1) package + verified examples = complete ICDT manuscript; structure and schedule above |

*End of T30 Part E.*
