# T30 Part D — U1 Special Zero-Extension Bridge Audit

**Deliverable:** `verification/T30_PARTD_U1_SPECIAL_BRIDGE_AUDIT.md` (exactly one new file;
no existing file or script modified; no Part E/F started; U2–U5 identified only where
logically necessary, not audited; no claim about the complete distance bound).

**Status headline:**
- Part C's general zero-extension implication: **DISPROVED — ANALYTICALLY PROVED and
  EXACT COMPUTATION REPRODUCED** (G1, G2).
- Part C's theorem-specific (c-shaped) bridge: **all reported numbers EXACT COMPUTATION
  REPRODUCED** (44/44 TEST1, full TEST2 chain on the unit instance, reduced CSS 8/8,
  label diagnostics).
- **New analytic result (this part):** at m = m_A = m_B = 1, the CHECK2 link
  (c ∈ row(H_Z)) for every admissible c is **PROVED** by a rank-equality lemma
  (row(H_Z) = ker(H_X) for units), independently of CHECK1.
- **New sharpness result (this part):** on the non-unit instance CHECK2 genuinely fails
  for a non-admissible c (c = e₀ + 2e₄) — the threshold hypothesis is load-bearing.
- **First remaining obstruction:** the general entrywise identification of the reduced
  pair with the physical restriction (U2/U3-class — identified here, not audited),
  followed by the Lemma 3.7 physical gate (Part E), then the general-m CHECK2 lemma.
- Theorem 3.8 distance bound: **remains OPEN** (neither proved nor disproved).

---

## 1. Artifact recovery manifest

### 1.1 Found and directly inspected in this part

| Artifact | Path | Inspection |
|---|---|---|
| Part C report | `verification/T30_PARTC_U1_ZERO_EXTENSION.md` (23 499 B) | exists; written earlier this session; content re-checked against fresh runs |
| Part A transcription | `verification/t30_partA_transcription.md` (17 158 B) | re-read (statement p.12, reduced matrices p.12, proof remainder p.13) |
| Part B report | `verification/T30_PARTB_HZ_RECONCILIATION.md` (27 174 B) | exists; buckets P5/C2/U1–U5 referenced |
| T27 A.1/A.2 zero-extension criteria | `T27_MATHEMATICAL_REPORT.md` | A.1 (S ∩ K criterion, both directions) and A.2 ([1 1] sharpness) read this session |
| T24/T25/T26 reports | `verification/T24…/T25…/T26_MATHEMATICAL_REPORT.md` | present; T25 A.1/affine lines read in Part C |
| T28/T29 reports | `T28_MATHEMATICAL_REPORT.md`, `T29_MATHEMATICAL_REPORT.md` | present (T29 = T23 zero-extension verification, cited as supporting evidence only) |
| T19 identification script + log | `verification/t19_identification_audit.py/.log` | **log grep-inspected**: "corrected HX[:,I] == physical" OK on 4/4 index cases; "HX[𝓘] lacks I_{ℓ_B}/I_{ℓ_A} — typographical"; "PDF full HZ line … typographical"; "GENUINE GAP (not a typo)" for reduced-vs-restriction; "13 OK, 0 FAIL"; six T18 examples out-of-regime |
| T20 repair script + log | `verification/t20_repair_audit.py/.log` | **log grep-inspected**: "implication conclusion c[I] in rowspace HZ[:,I] DISPROVED on random in-regime tests"; "paper's zero-extension step DISPROVED on random in-regime tests (trial 23 …)"; "E1 physical restriction … PROVED analytically"; "52 OK, 0 FAIL" |
| T25 script + log | `verification/t25_zero_extension_audit.py/.log` | **log grep-inspected**: A.3 general counterexample; "printed physical-to-reduced identification: DISPROVED"; 69 fresh instances, 0 failures ("finite evidence ONLY") |
| T27 script + log | `verification/t27_zero_extension_proof.py/.log` | log head inspected (replay of t17/t20/t22/t23/t24 prefixes) |
| Results log | `RESULTS_LOG.md` | S16 (T19), S17 (T20), S22 (T25), S23 (T26) entries grep-inspected verbatim |
| Research plan | `RESEARCH_PLAN.md` | grep-inspected (no T30 part definitions stored there) |
| Paper | `Di heral.pdf` + banner renders `verification/LBL_p12a_thm38.png`, `LBL_p12b_reduced.png`, `LBL_p13_proofend.png` | present (banner-verified evidence of Part A) |
| Group-algebra / ♯ / φ definitions | inside Part A/B/C artifacts and scripts above | used throughout |

### 1.2 Missing (searched by name, content grep, `find`)

1. **Part C's script and raw output** — Part C ran as inline `python3 <<EOF` heredocs
   under a no-extra-files constraint; nothing was ever persisted. *No file named
   `*partc*`/`*u1*` exists anywhere in the workspace* (verified with `find`).
   **Consequence:** every Part C number was **re-derived from scratch** in this part
   (Phase 2 below); nothing is taken on the report's word.
2. `verification/t27_restricted_rowspace_audit.py` (name guessed from memory) —
   **actual file is `verification/t27_zero_extension_proof.py`** (found).
3. The original prompt's `T30_PARTA_SOURCE_TRANSCRIPTION.md` — does not exist;
   the real Part A artifact is `verification/t30_partA_transcription.md` (known from
   Part A itself).
4. No `T30` part definitions in `RESEARCH_PLAN.md` or `RESULTS_LOG.md` — the Part D
   specification exists only in the user prompt of this task.

### 1.3 Directly inspectable vs inherited-only

- **Directly inspectable:** everything in §1.1, plus all Phase 1/2 computations of this
  part (freshly run; no files written).
- **Inherited from prior Arena summaries, only verdict-lines inspected (proof bodies
  not re-derived here):** T19's analytic δ-structure proof; T20's full derivation;
  T25/T26 structural arguments; T21–T24 details (not needed for U1); T29's T23-family
  verification (supporting evidence only, never a universal proof).

---

## 2. Part C independent reproduction record

All arithmetic exact in F_3 (Python integers, Gaussian elimination with modular
inverses; no floats). Method: fresh inline `python3` heredoc runs, exit 0, runtime
~0.2 s each, **no files created**. Category key:
**[AP]** = ANALYTICALLY PROVED, **[CR]** = EXACT COMPUTATION REPRODUCED,
**[RN]** = REPORTED BUT NOT REPRODUCED, **[OP]** = OPEN.

### 2.1 Group data (D₈) — [CR] + [AP]

Elements: G = {(i,t) : i ∈ Z₄, t ∈ Z₂} with (i,s)(j,t) = (i + (s==0 ? j : −j), s+t)
(i.e. g = r^i s^t). Multiplication table (index grid, row·col):

```
        e    s    r   rs   r²   r²s  r³   r³s
  e     0    1    2    3    4    5    6    7
  s     1    0    7    6    5    4    3    2
  r     2    3    4    5    6    7    0    1
  rs    3    2    1    0    7    6    5    4
  r²    4    5    6    7    0    1    2    3
  r²s   5    4    3    2    1    0    7    6
  r³    6    7    0    1    2    3    4    5
  r³s   7    6    5    4    3    2    1    0
```

Verified: closure; associativity (all 8³ triples); inverses; subgroups
G_A = ⟨r⟩ = {e,r,r²,r³}, G_B = ⟨r²,s⟩ = {e,r²,s,r²s}, G_AB = ⟨r²⟩ = {e,r²};
G_AB abelian, normal in G_A and in G_B (all conjugates checked);
index hypothesis ℓ_A·ℓ_B·|G_AB| = 2·2·2 = 8 = |G| ✓ (Thm 3.8 hypothesis);
coset splits G_A = G_AB ⊔ r·G_AB, G_B = G_AB ⊔ s·G_AB, and G_B =
⊔_{β∈{e,s}} s_β·G_AB ✓.

### 2.2 Coordinate-label maps — [CR]

- E2 (A-side, Part C φ block 1): g = g_k · g^{(j)} · λ, g_k = {e,r}, g^{(j)} = {e,s},
  λ ∈ G_AB — **bijection on all 8 elements ✓** (sample: e↦(0,0,0), s↦(0,1,0),
  r²↦(0,0,1), r³s↦(1,1,1)).
- PSI (B-side): **corrected order g = r_t · λ · s_β — bijection ✓**; the naive order
  g = λ · s_β · r_t is also bijective *as a map* but assigns the wrong entries
  (§2.6).

### 2.3 G1 / G2 general counterexamples — [CR] + [AP]

Independently reconstructed (not copied from the Part C report):

- **G1:** M = [1 1] ∈ F₃^{1×2}, J = {0}, M^r = M[:,{0}] = [1], v = (1).
  P1: row(M^r) = F₃ ∋ v ✓; P3: supp(v) = {0} ⊆ J ✓;
  row(M) = {(0,0),(1,1),(2,2)} — embed(v) = (1,0) ∉ row(M) → **P2 FAILS** ✓;
  S = {y : y·1 = 1} = {1} ≠ ∅; K = ker(M[:,{1}]ᵀ) = ker([1]) = {0}
  (dim K = r − rank = 1 − 1 = 0) → S ∩ K = ∅ ✓ (T27 A.1 consistent).
  **[AP]** — the general implication P1 ∧ P3 ⇒ P2 is false as a matter of linear
  algebra (dimension count: if M[:,Jᶜ] has full column rank then K = {0}, so P4
  forces v = 0; every nonzero v ∈ row(M^r) with supp ⊆ J is then a counterexample).
- **G2:** M = [1 1], but M^r = [1 0] (not M[:,J] for any J: M[:,{0,1}] = [1 1],
  M[:,{0}] has shape (1,1)); J = {0,1}, v = (1,0).
  P1 ✓ (row(M^r) = ⟨(1,0)⟩), P3 ✓, embed(v) = (1,0) ∉ row(M) → **P2 FAILS** ✓;
  S = {y : (y,y) = (1,0)} = ∅ → S ∩ K = ∅ ✓.

### 2.4 The theorem-shaped D₈ instance — [CR]

Exactly as specified in the prompt and reproduced:

| Quantity | Instance U (units) | Instance N (non-units) |
|---|---|---|
| a ∈ F₃[G_A] | r³ (first unit in basis order) | 1 + r² |
| b ∈ F₃[G_B] | s·r² (first unit) | 1 + s |
| H_X = [L(a)ᵀ \| −R(b)] | (8,16), rank 8 | (8,16), rank 6 |
| H_Z = [R(b)ᵀ \| L(a)] | (8,16), rank 8 | (8,16), rank 6 |
| CSS H_X H_Zᵀ | nnz = 0 ✓ | nnz = 0 ✓ |
| dim ker H_X | 8 | 10 |
| d₀ / threshold ⌊d₀/2⌋ | ∞ / ∞ (all c admissible) | 2 / 1 (no nonzero c admissible) |
| min w_H of nonzero c ∈ ker H_X | 2, positions {0,15} | 2, positions {0,4} |

L(a)[g,h] = a[g h⁻¹], R(a)[g,h] = a[h⁻¹ g] (Def 2.10 conventions, entrywise
arithmetic in F₃). Reproduced identically to Part C. **[CR]**

### 2.5 TEST1 / TEST2 / reduced CSS — [CR]

Protocol (identical to Part C): for (I_A, I_B) ∈ {[0],[0,1]}²; test vectors = all rows
of H_Z[𝒥] plus row₀+row₁ when ≥ 2 rows; embed via φ; membership by exact solve.

| Instance | (I_A,I_B) | H_Z[𝒥] (rank) | H_X[𝒥] (rank) | \|𝒥\| | reduced CSS nnz | tested | fails |
|---|---|---|---|---|---|---|---|
| U | ([0],[0])     | (2,8) r2  | (8,8) r6   | 8  | 0 | 3 | 0 |
| U | ([0],[0,1])   | (4,12) r4 | (8,12) r8  | 12 | 0 | 5 | 0 |
| U | ([0,1],[0])   | (4,12) r4 | (8,12) r8  | 12 | 0 | 5 | 0 |
| U | ([0,1],[0,1]) | (8,16) r8 | (8,16) r8  | 16 | 0 | 9 | 0 |
| N | ([0],[0])     | (2,8) r2  | (8,8) r5   | 8  | 0 | 3 | 0 |
| N | ([0],[0,1])   | (4,12) r3 | (8,12) r5  | 12 | 0 | 5 | 0 |
| N | ([0,1],[0])   | (4,12) r4 | (8,12) r6  | 12 | 0 | 5 | 0 |
| N | ([0,1],[0,1]) | (8,16) r6 | (8,16) r6  | 16 | 0 | 9 | 0 |

- **TEST1 total: 44 tested, 0 failures** ✓ (22 + 22) — matches Part C.
- **Reduced CSS: 8/8 configurations nnz = 0** ✓ (one intermediate print line in this
  run showed a cosmetic "4/8" label from a hard-coded denominator; the per-line values
  are all 0, i.e. 4/4 per instance). **[CR]**
- **TEST2, Instance U** (c = e₀ + 2·e₁₅, w = 2, I_A = [0], I_B = [1], |𝒥| = 8):
  supp ⊆ 𝒥 ✓; reduced CSS 0 ✓; (i) physical by-construction H_X[:,𝒥]·c[𝒥] = 0 ✓;
  (ii) reduced by-construction H_X[𝒥]·c[𝒥] (φ-order) = 0 ✓; **CHECK1 True ✓;
  CHECK2 True ✓; admissible True ✓** — full chain reproduced. **[CR]**
- **TEST2, Instance N:** I_B = ∅ (c supported at {0,4}, both A-side) → degenerate
  one-block case → SKIPPED, recorded gap (as in Part C). **[CR]**

### 2.6 The two corrected orders — [CR] + refinement of Part C §5.1

**(a) B♯ coset order: λ = s_{β'}⁻¹·p vs λ = p·s_{β'}⁻¹.**

- Algebra: p·s⁻¹ = s⁻¹·p for the relevant p **iff p commutes with s**; in D₈,
  (i,t) commutes with s iff i is even.
- For this instance's G_B = {e, r², s, r²s}: every product s_β·elt has even i-part
  (checked exhaustively over all 4 basis elements), hence **both orders coincide for
  every valid b on this G_B — verified: both give identical B♯ for all 4 basis
  elements** ✓.
- **Refinement (recorded honestly):** Part C §5.1 states the p·s⁻¹ order "is wrong
  because s and r do not commute" — correct *in general* (for a G_B containing
  odd-i elements, e.g. ⟨rs⟩, the orders differ; a demonstration element rs = (1,1)
  gives λ = r³ vs λ = r), but **numerically a no-op on every valid b for this G_B**.
  The correction that actually changed Part C's numbers was the **φ-label order (b)**
  below. Part C's final numbers are unaffected (its final run already used both
  corrected forms).

**(b) φ B-side label: g = r_t·λ·s_β vs g = λ·s_β·r_t.** Against the physical
  −R(b) block (Instance U, all 64 entries, row and column labels applied):

| label order | mismatches |
|---|---|
| g = r_t · λ · s_β (Part C final) | **0/64** ✓ |
| g = λ · s_β · r_t (Part C initial) | 8/64 ✗ |

(Part C's development log recorded 32/64 for its earlier variant which also carried
the pre-fix B♯; with the corrected B♯ the naive order still fails, now 8/64.)
Either way ≠ 0 ⇒ the order is load-bearing. **[CR]**

### 2.7 A/B label identification (full blocks) — [CR]

- A-block: row+col labels g = g_k·g^{(j)}·λ reproduce the physical L(a)ᵀ block
  **exactly: 0/64 mismatches** ✓.
- B-block: row+col labels g = r_t·λ·s_β reproduce the physical −R(b) block
  **exactly: 0/64 mismatches** ✓.
- Together with §2.5, the instance-level entrywise identification of the ℓ-corrected
  reduced H_X[𝒥] with the physical H_X[:,𝒥] (full-index blocks, partials by column
  subsetting) is complete for this instance. **[CR]**
- sharpA coefficient check: expand(♯A_raw) in coset coordinates (k,λ) ↦ g_k·λ equals
  L_{G_A}(a) entrywise ✓ (a = r³ test). **[CR]**

### 2.8 Reproduction summary

| Part C claim | Category |
|---|---|
| G1, G2 disprove the general implication | **[AP] + [CR]** |
| Group/coset/label data | **[CR]** |
| 44/44 TEST1, reduced CSS 8/8 | **[CR]** |
| TEST2 unit-instance full chain | **[CR]** |
| TEST2 non-unit degenerate skip | **[CR]** |
| Label diagnostics (0/64 A, 0/64 B, naive order fails) | **[CR]** |
| Original Part C script/output text | **[RN]** — never persisted; superseded by the fresh runs above |
| B♯ λ-order "bug impact" on Part C's instances | **[CR] with refinement** (no-op on this G_B; see §2.6a) |

---

## 3. The theorem-specific bridge: exact statement and notation

Objects (printed = as typeset in Theorem 3.8, p.12–13; physical = Def 2.10 pair;
no silent substitution of one for another):

- **Physical pair:** H_X, H_Z ∈ F_q^{8×16} (instance dims; rows = |G| syndrome
  rows, cols = 2|G|), CSS: H_X H_Zᵀ = 0.
- **Printed reduced pair** (over F_q[G_AB], expanded by regular representation):
  H_Z[𝒥] = [ I_{|I_A|} ⊗ B♯ᵀ[I_B] , ♯Aᵀ[I_A] ⊗ I_{|I_B|} ]  (⊤ present, no minus);
  H_X[𝒥] = [ ♯A[I_A] ⊗ I_{ℓ_B m_B} , −I_{m_A ℓ_A} ⊗ B♯[I_B] ]  (**ℓ-corrected** —
  the printed form omits ℓ_B/ℓ_A, classified as a typo by T19's log and by Part B
  (P5/C2); here ℓ_A = ℓ_B = 2 so the printed form is at least row-compatible).
  Both are 8 rows × |𝒥| columns on the instance.
- **Index sets:** I_A ⊆ [m_Aℓ_A], I_B ⊆ [m_Bℓ_B] (plain italic, incident labels of c);
  𝒥 = 𝒥_A × [ℓ_B m_B] ∪ 𝒥_B × [ℓ_A m_A] (script ℐ labels); |𝒥| computed per config.
- **Label map φ** (column coordinates of the reduced pair → physical positions):
  - block 1: (a_i, c_j, λ) ↦ E2[ g_{I_A[a_i]} · g^{(c_j)} · λ ] ∈ [8];
  - block 2: (κ, b_i, λ) ↦ 8 + PSI[ r_κ · λ · s_{I_B[b_i]} ] ∈ [8,16).
  Both blocks verified entry-level against the physical matrices (§2.7).
- **Sorted-J coordinates:** the same vector read in increasing physical order —
  the coordinates in which S (below) is stated.
- **Zero-extension map:** embed_φ : F_q^{|𝒥|} → F_q^{16}, placing v at φ(positions)
  and 0 elsewhere. For c-shaped vectors, embed_φ(c[𝒥]) = c exactly (supp ⊆ 𝒥).
- **Criterion (T27 A.1, exact):** embed_φ(v) ∈ row(H_Z) ⟺ S ∩ K ≠ ∅ with
  S = { y : H_Z[:,𝒥]ᵀ y = v } (sorted-J coordinates of v), K = ker(H_Z[:,𝒥ᶜ]ᵀ) ⊆ F_q^8.

---

## 4. The five links, with dimensions, maps, and status

### Link 1 — Physical by-construction
- **Statement:** c ∈ ker(H_X) and supp(c) ⊆ 𝒥 ⇒ H_X[:,𝒥] · c[𝒥] = 0
  (c[𝒥] read in sorted-J coordinates).
- **Source/target:** H_X physical (8×16) restricted to columns 𝒥 → (8×|𝒥|);
  vector c[𝒥] ∈ F_q^{|𝒥|}.
- **Proof (algebraic):** (H_X c)_g = Σ_k H_X[g,k] c_k = Σ_{k∈𝒥} H_X[g,k] c_k
  because c_k = 0 off 𝒥; this is exactly the g-th coordinate of H_X[:,𝒥]·c[𝒥].
  ∎ — **[AP]**, given the identification of the label set 𝒥 with physical column
  positions (the φ of §3, entry-verified §2.7).
- **Restricted vs full:** this is a statement about the *physical restriction*
  H_X[:,𝒥], not about the printed reduced matrix — kept distinct throughout.

### Link 2 — Reduced by-construction
- **Statement:** H_X[𝒥] · c[𝒥](φ-order) = 0, i.e. c[𝒥] ∈ C(H_X[𝒥]) "by
  construction" (the paper's p.13 claim).
- **Source/target:** printed/ℓ-corrected reduced H_X[𝒥] (8×|𝒥|) vs the physical
  restriction of Link 1 (8×|𝒥|); coordinate map = φ (§3).
- **Status:** Link 1 does **not** imply Link 2 without an entrywise identification
  H_X[𝒥] ≅ H_X[:,𝒥] under φ. On the instance: **proved entrywise** (§2.7: full
  blocks 0/64 + 0/64; partial configs by column subsetting) and the c-shaped check
  holds (§2.5) — **[CR]**. In general (all in-regime instances, D_{2n} statement):
  **[OP]** — T19's log records an in-regime entrywise proof with explicit
  permutations and an analytic δ-structure verdict, but its coordinate system
  (i^pa z^ĥ with j-conjugation) belongs to the quaternion-section machinery and its
  coverage of Part A's D_{2n} statement was **not established by inspection here**;
  Part B's E1–E6 give the structural (pattern-level) identities only.
  This link is where U2/U3 (identification/label order) enters — **identified, not
  audited** (task restriction).

### Link 3 — CHECK1: c[𝒥] ∈ row(H_Z[𝒥])
- **Statement:** reduced rowspace membership (P1), c[𝒥] ∈ F_q^{|𝒥|} in φ-order.
- **Source/target:** reduced H_Z[𝒥] (rows |I_A||I_B|·|G_AB| = 8 on the instance,
  cols |𝒥|).
- **Proof route the paper uses:** Link 2 ⇒ c[𝒥] ∈ C(H_X[𝒥]);
  reduced CSS H_X[𝒥] H_Z[𝒥]ᵀ = 0 (**verified 8/8**, §2.5);
  Lemma 3.7 ⇒ dim LP = 0 ⇒ C(H_X[𝒥]) = C(H_Z[𝒥])⊥ = row(H_Z[𝒥]).
- **Status:** instance **[CR] True** (§2.5). The Lemma 3.7 step's *physical
  applicability* (hypotheses dim C(♯A[I_A]) = dim C(B♯[I_B]) = 0 on the actual
  ♯-objects, ambient-ring conditions) is **unresolved and conflicting across
  artifacts** — T19's log says "valid & applicable", T25 says "physical
  applicability NOT established (needs identification)", T26 blocked it on a CSS
  failure for a *different* (orbit-folded) reduced pair. Resolving this is exactly
  **Part E** — **[OP]** (not started).

### Link 4 — CHECK2: c ∈ row(H_Z)
- **Statement:** full membership (P2): the zero-extension of c[𝒥] is c itself
  (supp ⊆ 𝒥) and must lie in the physical rowspace.
- **Source/target:** c ∈ F_q^{16}; row(H_Z) ⊆ F_q^{16}, rank 8 (U) / 6 (N).
- **Exact needed hypothesis (T27 A.1):** S ∩ K ≠ ∅ for this c — the paper never
  verifies it; its p.13 sentence ("c can be obtained from c[𝒥] by extending it
  with zeroes") asserts only that embed(c[𝒥]) = c, which is a vector identity,
  **not** a rowspace membership (the conflation T25 A.4 located verbatim).
- **Status by regime:**
  - **General implication (any M, J, M^r, v): FALSE — [AP] + [CR]** (G1/G2, §2.3;
    consistent with T25 A.3 and T20's log lines).
  - **m = 1, admissible c: PROVED — [AP]** (new lemma, §5 below).
  - **Instance N, non-admissible c: FAILS — [CR]** (new, §6): c = e₀ + 2e₄ ∈ ker H_X
    has CHECK2 = False — so c ∈ ker H_X alone never suffices; the threshold is
    load-bearing.
  - **General m ≥ 2 (or Q₈), admissible c: [OP]** — no proof, no special-hypothesis
    counterexample found here. (T20's log records in-regime zero-extension
    counterexamples, but its stated premise is the weaker c[𝒥] ∈ ker(H_X[:,𝒥]) and
    its weight convention was block-weight, corrected by T21 — those logs do **not**
    constitute a counterexample to the special lemma with c ∈ ker(H_X) full +
    scalar-weight threshold; the special statement stays open, consistent with the
    project's standing "theorem-specific remains OPEN" status.)

### Link 5 — The zero-extension map and its required hypotheses
- Map: embed_φ (§3); for c-shaped vectors embed_φ(c[𝒥]) = c.
- Required hypothesis for Link 4, exactly: **S ∩ K ≠ ∅** (equivalently: the
  coefficient vector y of c in the full system exists). Support containment (P3)
  and restricted membership (P1) do **not** imply it (G1). The special construction
  supplies P3 for free and (via Links 1–3) P1; it supplies P4 only in the regimes
  classified above.

---

## 5. New analytic result: CHECK2 at m = 1 (rank-equality lemma)

**Lemma R.** Let m_A = m_B = 1, G any finite group with H_X = [L(a)ᵀ | −R(b)],
H_Z = [R(b)ᵀ | L(a)] ∈ F_q^{2|G|} (Def 2.10 form), a, b ≠ 0. If a and b are units
of F_q[G_A], F_q[G_B] respectively, then row(H_Z) = ker(H_X).

*Proof.* CSS gives row(H_Z) ⊆ ker(H_X) always. a unit in F_q[G_A] ⇒ au = 1 for some
u ∈ F_q[G_A] ⊆ F_q[G] ⇒ a is a unit of F_q[G] ⇒ L(a), R(a) invertible on F_q[G]
(regular representation is a ring homomorphism); likewise b. Hence the first |G|
columns L(a)ᵀ of H_X are linearly independent ⇒ rank(H_X) = |G| (all rows), and
the first |G| columns R(b)ᵀ of H_Z are independent ⇒ rank(H_Z) = |G|. Therefore
dim row(H_Z) = |G| = 2|G| − |G| = dim ker(H_X), and the containment is an
equality. ∎

**Corollary C1 (admissible ⇒ CHECK2 at m = 1).** Under Thm 3.8 at m = 1, every
nonzero admissible c (w_H(c) < ⌊d₀/2⌋) satisfies c ∈ row(H_Z).
*Proof.* For a ≠ 0 (and b ≠ 0), ker L_{G_A}(a) ≠ 0 forces a nonzero kernel vector
of weight ≤ |G_A| = 4, so d(C(A)) ≤ 4; likewise d(C(B)) ≤ 4; transposes equal A, B
at m = 1. Also H_X has no zero columns for a, b ≠ 0 (a zero column would force
a row of L(a), or a column of R(b), to vanish identically, i.e. a = 0 or b = 0),
so w_H(c) ≥ 2 for c ∈ ker(H_X), c ≠ 0. Admissibility ⇒ ⌊d₀/2⌋ ≥ 3 ⇒ d₀ ≥ 6 ⇒
contradiction with the non-unit bound d₀ ≤ 4 ⇒ a, b are units ⇒ Lemma R ⇒
row(H_Z) = ker(H_X) ∋ c. ∎

**Status: [AP].** Confirmed on the instance: U has r_X + r_Z = 8 + 8 = 16 = n and
all 8/8 ker(H_X) basis vectors lie in row(H_Z) (explicit solve) — **row(H_Z) = ker(H_X)**
✓. Consequence for U1: **at m = 1 the CHECK2 link for admissible c holds without
using CHECK1 at all** — the reduced machinery (Links 2–3, Lemma 3.7 gate) is
redundant for CHECK2 in this regime. The m = 1 instance evidence in Part C's TEST2
therefore confirms, but does not *stress*, the zero-extension step.

---

## 6. New sharpness result: CHECK2 genuinely fails off-threshold (Instance N)

Instance N (a = 1 + r², b = 1 + s): threshold ⌊d₀/2⌋ = 1, so no nonzero c is
admissible. The minimum-weight kernel vector c = e₀ + 2·e₄ (∈ ker H_X, w_H = 2)
satisfies **CHECK2 = False** (exact solve), and only 2/10 of a ker(H_X) basis lies
in row(H_Z): r_X + r_Z = 12 < 16 = n, so row(H_Z) ⊊ ker(H_X).

**Meaning:** c ∈ ker(H_X) alone never yields CHECK2; on this instance it fails
outright. The theorem's threshold hypothesis is exactly what excludes these vectors
(at m = 1: non-units ⇒ d₀ ≤ 4 ⇒ no admissible c at all, §5). **[CR]** for the
computations; the interpretive statement is [AP] given §5.

---

## 7. Misprints versus genuine gaps (this part's scope)

**Typographical (repair does not change the mathematics; classifications inherited
from inspected logs + Part A/B):**
1. Full H_Z line of Thm 3.8: two missing ⊤ and one spurious − (Part A, banner-verified;
   T19's log: "typographical").
2. H_X[𝒥] missing I_{ℓ_B}/I_{ℓ_A} (T19's log: "typographical omission — with them
   added = physical restriction entrywise"; Part B P5/C2). Used ℓ-corrected here, and
   labelled as such — no silent substitution.
3. n_A, n_B never defined (Part A) — omission; this part needed neither (instance
   dims computed directly).

**Genuine gaps (not typos):**
1. **Zero-extension step as a general implication** — FALSE (G1/G2, [AP]; T25 A.3;
   T20 log lines). The p.13 vector identity ≠ rowspace membership.
2. **Printed reduced H_Z[𝒥] ≠ restriction of the physical H_Z** (T19's log: "GENUINE
   GAP (not a typo)"; Part B; T20 R1; T25 B.2) — so P1 cannot be transferred to the
   physical matrix without an identification that the paper never states.
3. **One-sided incident sets ill-defined** (I_B = ∅ ⇒ 0-row H_Z[𝒥]; reproduced as the
   Instance N TEST2 skip; recorded in T19/T20 logs as well).
4. **Lemma 3.7 physical gate unresolved** (Link 3; conflicting artifact verdicts) —
   Part E's subject.
5. **CHECK2 special lemma open at general m** (Link 4).

**Not a gap, a convention (new precision this part):** the B♯ coset order
p·s⁻¹ vs s⁻¹·p is algebraically distinguishable in general but **identical for every
valid b on this G_B** (even i-part ⇒ commutes with s; §2.6) — Part C's λ-order fix
was a no-op on its own instances; the operative label correction was φ's
r_t·λ·s_β (0/64 vs 8/64).

---

## 8. Current U1 verdict

1. **General statement** (v ∈ row(restricted) ∧ supp ⊆ 𝒥 ⇒ embed(v) ∈ row(full)):
   **DISPROVED — [AP] + [CR]** (G1, G2). No proof may use it unqualified.
2. **Theorem-specific statement, m = 1 (all admissible c):**
   **VALID — CHECK2 PROVED [AP] via Lemma R/Corollary C1**, with Links 1–3 reproduced
   [CR] (and T19-inherited in-regime support for Link 2). CHECK1's Lemma 3.7 gate is
   *not needed for CHECK2 in this regime* but remains open in general.
3. **Theorem-specific statement, general m / Q₈:** **OPEN — [OP]** (Links 2 and 4
   unproved in general; Link 3 blocked on Part E).
4. **Finite checks are not promoted to theorems anywhere:** the 44/44 TEST1 and the
   TEST2 chain are instance evidence only.

---

## 9. First remaining proof obstruction

Dependency chain of the theorem-specific bridge (each link depends on the previous):

    (i)  physical by-construction ....... PROVED [AP]
    (ii) reduced by-construction ....... instance PROVED [CR]; general D_{2n} entrywise
                                         identification NOT established [OP]  ← FIRST
    (iii) CHECK1 (Lemma 3.7 gate) ....... [OP] — Part E (second)
    (iv) CHECK2 special lemma ........... m=1 PROVED [AP]; general m [OP] (third)

**First genuinely unresolved obstacle: link (ii)** — the general entrywise
identification of the printed/ℓ-corrected reduced pair with the physical restriction
under the label map φ (the U2/U3 class). It is logically necessary for U1 (without it,
"c[𝒥] ∈ C(H_X[𝒥]) by construction" does not follow from H_X c = 0), and it is *not*
covered by anything inspected here for the D_{2n} statement: Part B proved only
pattern-level (structural) identities; T19's log records an in-regime entrywise proof
whose coordinate regime (quaternion-section i,z,j mechanics) was not shown to cover
Part A's D_{2n} theorem; this part proved it only for the two instances.
Per task restrictions it is **identified here, not audited**.

**Exact lemma needed to close U1's remaining gap (link iv), for classification:**

> **Lemma ZE-U1.** c ∈ ker(H_X), supp(c) ⊆ 𝒥, w_H(c) < ⌊d₀/2⌋, and
> c[𝒥] ∈ row(H_Z[𝒥]) ⇒ c ∈ row(H_Z).

Classification:
- **Without the special hypotheses: FALSE — [AP]** (G1).
- **At m = 1: PROVED — [AP]** (Lemma R; CHECK1 hypothesis actually redundant).
- **At general m, from the paper's assumptions alone: [OP]** — not currently provable
  from what is established; two candidate routes, both open:
  (a) *additional assumption* row(H_Z) = ker(H_X) (CSS rank equality — holds on U,
  fails on N where it is not needed; unknown in general m; if it held whenever
  admissible c exist, ZE-U1 would follow from c ∈ ker(H_X) alone);
  (b) the inclusion embed(row(H_Z[𝒥])) ⊆ row(H_Z) for the theorem's reduced pair
  (finite evidence 44/44 here; a proof would run through the link-(ii) identification
  — U2/U3).
- **False under the special hypotheses: no counterexample found** here; T20's logged
  in-regime counterexamples use a weaker premise and a corrected-away weight
  convention (see §4, Link 4) and do not settle this classification.

---

## 10. What this establishes — and does NOT establish — about Theorem 3.8

**Establishes:**
1. Part C's evidence is fully reproduced from fresh exact computation (nothing
   inherited on trust): 44/44 TEST1, TEST2 unit chain, reduced CSS 8/8, label
   diagnostics, G1/G2.
2. The general zero-extension implication is false, analytically (dimension count +
   G1) — the p.13 step cannot be a general principle.
3. **At m = 1 the theorem's zero-extension conclusion for admissible c is proved**
   (rank-equality lemma), and the threshold is provably load-bearing (Instance N:
   off-threshold c fails CHECK2 outright).
4. The two coset/label orders are settled for this group data: φ must use
   r_t·λ·s_β (0/64 vs 8/64); the B♯ order choice is immaterial on this G_B (proved).
5. A precise misprint-vs-gap inventory for the U1 chain (§7).

**Does NOT establish:**
1. **Nothing about the distance bound** D ≥ ⌊d₀/2⌋ — neither proved nor disproved
   (standing rule; Theorem 3.8 remains OPEN).
2. No general theorem for m ≥ 2 or Q₈: links (ii), (iii), (iv) in general remain open.
3. No audit of U2/U3/U4/U5 (identified only), no Part E/F work, no Lemma 3.7 gate
   verdict.
4. No claim that T19's or T20's proofs were re-derived — only their log verdict lines
   were inspected (§1.3).

---

## 11. Recommended next task (by dependency chain)

**Next: the entrywise identification of the reduced pair for the D_{2n}
Theorem 3.8 (U2/U3-class) — i.e. the originally-scoped "Part D: entrywise
identification" — as a standalone task.**

Justification: it is the *first* unproven link (§9); everything downstream
(CHECK1's Lemma 3.7 gate = Part E; the general-m CHECK2 lemma) sits behind it.
Concrete sub-goals for that task:
1. Verify whether T19's in-regime entrywise proof (explicit permutations, analytic
   δ-structure) applies verbatim to Part A's D_{2n} coordinates — if yes, link (ii)
   closes by inspection+transfer and **Part E becomes the first obstruction**;
2. otherwise reproving H_X[𝒥] ≅ H_X[:,𝒥] entrywise under φ for all in-regime
   D_{2n} instances (the method: expand-identities E1–E6 of Part B + the block
   label maps verified here);
3. only then: Part E (Lemma 3.7 physical gate), then the general-m Lemma ZE-U1
   (route (a)/(b) of §9).

Order: **U2/U3 identification → Part E → general-m ZE lemma → (only then) a bound
verdict attempt.** No part of this recommendation claims any step of the bound.

*End of T30 Part D.*
