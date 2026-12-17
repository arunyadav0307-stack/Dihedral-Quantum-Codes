# T31 — Final Mathematical Review, Targeted Corrections, and Submission Readiness

Date: 2026-12-14 · Branch `arena/ab8d8391-dihedral-quantum-codes` · Repo `arunyadav0307-stack/Dihedral-Quantum-Codes`

## 1. Repo / commit status

- Phase 0 recovery: local HEAD was base `a7fb68e` with all files untracked; 7 key files
  hash-verified identical to remote blobs (`git hash-object` == `git rev-parse origin/...:`)
  before `git reset --hard origin/arena/ab8d8391-dihedral-quantum-codes` → HEAD `bc853d2`,
  tree clean, 97 tracked files.
- T31 chain: `bc853d2` → **`c06db94`** (Phase 2 corrections, this review's edits) →
  **`869c636`** (CI: build log `5d8cd56` + PDF, `[latex-build]` bot commits).
- Local HEAD = remote HEAD = `869c636`, working tree clean; remote confirmed by
  `git fetch` + `git pull` (fast-forward, no conflicts).

## 2. Proof-verification results (independent, end-to-end read of all 982 lines)

**Theorem 5.4 (identification) — VERIFIED.**
- ψ bijective: surjectivity from `G_A G_B = G` (index equation), injectivity from
  `H = G_A ∩ G_B` and normality of H in `G_B` (coset-representative argument) — correct.
- A-block: for `β_c ≠ β_r`, `g_c g_r^{-1} = t_{k_c} x t_{k_r}^{-1} ∉ G_A` unless
  `x ∈ G_A ∩ G_B = H` (contradiction), so `a`-supported entries vanish → `δ_{β_rβ_c}`; for
  `β_c = β_r`, `H_3` gives `g_c g_r^{-1} = t_{k_c}(λ_cλ_r^{-1})t_{k_r}^{-1}` and
  `expand(♯A)[…] = a[t_{k_c}(λ_cλ_r^{-1})t_{k_r}^{-1}]` — entrywise equal to physical
  `L(a)ᵀ[gr,gc] = a[g_c g_r^{-1}]`. Correct.
- B-block: `k_c ≠ k_r` → `y = t_{k_c}^{-1}t_{k_r} ∈ G_A∖H` cannot be moved into `G_B`
  (coset argument) → `b`-entries vanish → `δ_{k_rk_c}`; `k_c = k_r` →
  `g_c^{-1}g_r = T(λ_cλ_r^{-1})^{-1}` with `T = s_{β_c}^{-1}s_{β_r}`, matching
  `eq:bsharp` (column-β convention). Correct; all signs/transposes/orderings checked.
- Hypothesis scope: the proof uses only (I1) `H ⊴ G_A,G_B` abelian, (I2) index product,
  (I3) `H ⊆ Z(G_B)`. `(H1)–(H3)` imply these; `ex:q8instance` explicitly declares the
  group-agnostic reading (“(H1) holds with D_{2n} replaced by Q₈; every algebraic step of
  Section 5 is group-agnostic”), so all claimed instances (Q₈, D₈, D₁₆) are formally in
  scope — no restatement needed.

**Lemma 6.5 (column independence / zero-dimension gate) — VERIFIED.**
- Each incident label owns `|H|` distinct physical columns, so `|I_μ|·|H| = |𝒥_μ| ≤ w_H(c)`;
  admissibility gives `|I_μ|·|H| ≤ w_H(c) < ⌊d₀/|H|⌋·|H| ≤ d₀`; dependent columns would
  yield `0 ≠ x ∈ ker(expand ♯A)` (resp. `ker(expand B♯)`) with `w_H(x) < d₀`, contradicting
  `w_H(x) ≥ d(C(A)) ≥ d₀` under Definition 6.x (block-kernel reading, `rem:conv` — the
  footnote-8 reading, the only one under which the gate works). H_Z-half symmetric via
  `C(Aᵀ), C(Bᵀ)`. Correct.

**Theorem 6.6 (m=1 bound, indices ≤ 2) — VERIFIED, full chain.**
- No-zero-columns (`a,b ≠ 0`) ⇒ every nonzero `c ∈ ker H_X` has `w_H(c) ≥ 2` ⇒
  `⌊d₀/|H|⌋ ≥ 3` ⇒ `d₀ ≥ 3|H|`.
- Non-unit `a` ⇒ `0 ≠ x ∈ ker L(a)` supported on `|G_A| ≤ 2|H|` positions ⇒
  `d₀ ≤ 2|H| < 3|H| ≤ d₀` contradiction ⇒ `a` (and `b`) units — the subalgebra step
  (unit of `F_q[G_A]` ⇒ unit of `F_q[G]`, identity `e` preserved) is valid.
- Lemma 6.4 (rank equality): CSS containment + `rank H_X = rank H_Z = |G|` ⇒
  `row(H_Z) = ker H_X` (and symmetric) ⇒ witness `c ∈ row(H_Z)`, contradiction; the
  other CSS distance is handled by the stated `H_X ↔ H_Z` symmetry; vacuous case and
  `min ∅ = ∞` convention handled. Hypothesis (ell2) is load-bearing and flagged
  (`rem:ell2`); the proof correctly bypasses Section 5 and Lemma 3.7.
- No step assumes `m = 1 ⇒` anything about general m; general m is left to Thm 6.8.

**Theorem 6.8 (conditional ICDT) — VERIFIED.**
- (G2) is now precisely stated with `admissible` defined (see §3.3): the conditional
  proof (witness ⇒ admissible ⇒ (G2) ⇒ contradiction, both CSS sides) is valid and
  non-vacuous; steps (i)–(iv) of the “how far the original proof gets” chain are each
  proved, with (iv) honestly identified as exactly (G2). `rem:status` correctly records
  that the rowspace form of the original final step is *disproved* (union ranks 9>8 at
  D₈, 15 vs 27 at D₁₆) while (G2) itself is neither proved nor disproved in general and
  is proved at m=1 under (ell2) (implied by Lemma 6.4 through the Thm 6.6 chain).

**Also checked en route:** `thm:rankdim` (dimension count), `prop:css` (after fix §3.2),
`def:d0`/`rem:conv` kernel consistency with `eq:hxhz` blocks, `lem:nozero`, `lem:rankeq`,
`thm:wedderburn` (center = class sums, no 2-dim simple with center `F_q`, finite division
algebra = field [Row88]), Q₈ 2-D representation (`k = ij`, relations, character norm 1),
`rem:repairs` (a): derived `σ_{β'}(λ)T = Tσ_β(λ) ⟺ s_β^{-2}s_{β'}² ∈ C_{G_B}(H)` — matches;
`rem:twist`, `rem:hzgap`, tables, abstract/intro/conclusion honesty.

## 3. Genuine errors found and exact corrections applied (Phase 2)

**3.1 `eq:rawA` formula was wrong.**
Old: `(mat_H(a))_{k'k} = a^{(k')}_{t_{k'}^{-1}t_k}` — evaluates an `F[H]` component at the
generally non-H element `t_{k'}^{-1}t_k` (counterexample: `a = c·s` in a dihedral
instance gives 0 where the matrix entry is `c·s`). New:
`(mat_H(a))_{k'k} = proj_H(t_{k'}^{-1} a t_k)`, keeping the (already correct) prose
“coordinates of a·t_k in coset t_{k'}H”, plus the tie “whose μ-coefficient is
`a[t_{k'}μ t_k^{-1}]`, the entry used in `eq:sharpA`” — this makes the claimed
“`♯A` = block transpose of the left-multiplication matrix” chain exact.

**3.2 `prop:css` proof had a wrong block product.**
Old: “hence `H_XH_Z^⊤ = PQ^⊤ − QP^⊤` … `PQ^⊤ = QP^⊤`”. New: explicit multiplication
`(P|−Q)(Q;P) = PQ − QP`, with the correct justification: `P` (A-expansion) and `Q`
(B♯-expansion) act on complementary tensor factors (`(m_A,ℓ_A)` vs `(m_B,ℓ_B)` slots), so
they commute over any base ring ⇒ `PQ = QP`. The m=1 sentence
(`L(ǎ)ᵀ = L(check a)` commutes with `R(b)`) was kept and reworded correctly.

**3.3 Undefined terms in load-bearing statements.**
- “admissible” was used (Lemma 6.5 proof, Thm 6.8/(G2), status table) but never defined.
  Added before Lemma 6.5: a nonzero `c ∈ ker H_X` (or `ker H_Z`) is *admissible* if
  `w_H(c) < ⌊d₀/|G_AB|⌋` (strictly below the bound's threshold).
- (G2) was simplified accordingly (its redundant weight clause removed) and the internal
  codename “(CHECK2)” was dropped from the abstract and Thm 6.8.
- `𝒥_μ` (Lemma 6.5 proof), `𝒥` (Thm 6.8 step (i)) and `𝓘` (Def. lifted product, quoting
  the original's line) are now defined/glossed at first use.

**3.4 `def:lp` hypothesis misuse and wrong cross-reference.**
“Given (H2)” (the index-product hypothesis) does not govern forming the bold matrices →
“Given A and B”; “regular representation (defined in Section 6)” →
“(equation `eq:regular`; expansion by `eq:expand`)”.

**3.5 Quality fixes (no mathematical change).**
“Suits” → “Suites”; natural citations added so **all 21 bibliography items are cited**
(CSS: CalSho96+Ste96; group algebras: Lam91; classical codes: HufKimSol21; related
constructions: BarMat22+Zim94; decoding: LemZem23+GonCamRen24; distance: GraRot15;
cryptography: Fuj12); cross-references added (`tab:evidence`, `tab:status`, a status-table
row for `thm:wedderburn`, `rem:conv`, `def:psi`, `lem:psibij`).

**Checked and deliberately NOT changed:** `thm:identification`'s “(H1)–(H3)” scope
(covered by `ex:q8instance`'s explicit group-agnostic declaration — the proof uses only
(I1)–(I3)); `def:kronecker`'s terse formula (correct under its “equivalently” clause);
Lemma 6.5's over-strong “(H1)–(H3)” (true, just stronger than needed).

## 4. Final proved vs conditional claims

| Claim | Status |
|---|---|
| Structure `F_q[Q₈] ≅ F_q⁴ ⊕ M₂(F_q)` (q odd) | **Proved** |
| CSS rank/dimension theorem | **Proved** |
| Identification of the reduced pair (Thm 5.4) | **Proved** (entrywise; all claimed instances in scope) |
| Zero-dimension gate (Lemma 6.5, Def. d₀) | **Proved** |
| `D ≥ ⌊d₀/|G_AB|⌋` at m=1, indices ≤ 2 (Thm 6.6) | **Proved** |
| (G2) at m=1 under (ell2) | **Proved** (via Lemma 6.4 chain) |
| General bound, arbitrary m / m=1 large indices (Thm 6.8) | **Conditional on (G2)** — neither proved nor disproved |
| (G2) in general | **Open** |
| Rowspace zero-extension (original final step) | **Disproved** (explicit counterexamples) |
| H_Z-side rowspace identification | **Disproved in tested instances; open only restricted** |

No new results, decoding claims, asymptotics, or Q₄ₙ content were added in T31.

## 5. LaTeX build status

- Push `c06db94` → CI run **49999866218: success** (workflow `latex.yml`, apt texlive,
  pdflatex ×2, `grep "^!"` gate).
- Committed `manuscript/main.log` (bot `5d8cd56`): **0** lines starting with `!`,
  **0** undefined references, **0** undefined citations.
- `Output written on main.pdf (13 pages, 348713 bytes)` — PDF committed at `869c636`.
- Local LaTeX unavailable in sandbox (apt/hosts blocked); CI artifact is authoritative and
  was verified from the committed log and PDF.

## 6. Final manuscript path

- `manuscript/main.tex` (982 lines) and `manuscript/main.pdf` (13 pages), repo root,
  commit `869c636` — both pushed and pull-confirmed.

## 7. Decision: **A** — submission-ready

All genuine errors found during the independent proof verification were repaired with
smallest-correct edits; the four focus results (Thm 5.4, Lem 6.5, Thm 6.6, Thm 6.8) check
out; proved vs conditional claims are accurately separated everywhere (abstract, tables,
conclusion); the build is clean (0 errors, 0 undefined refs, 13 pp); no placeholders or
internal codenames remain. No critical blocker exists (so not C), and nothing substantive
remains open for a further correction round (so not B).

## 8. Git hash and verified push status

- Corrections commit: **`c06db94`** — `git push origin arena/ab8d8391-dihedral-quantum-codes`
  succeeded (`bc853d2..c06db94`), verified by `git fetch` (remote ref updated).
- CI commits: `5d8cd56` (log) + `869c636` (PDF), pulled fast-forward; local HEAD =
  `869c636` = `origin/arena/ab8d8391-dihedral-quantum-codes`; `git status` clean.
- Prior green runs on this branch: 49974926896, 49975814182, **49999866218** (T31).
