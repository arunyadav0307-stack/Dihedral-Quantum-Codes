# T24 — Independent Audit of Task 23 and General Algebraic Analysis

Artifacts: `verification/t24_independent_audit.py` (1446 lines),
`verification/t24_independent_audit.log` (310 lines, **31 OK / 0 FAIL**, exit 0).
No manuscript text. No theorem claimed from finite evidence.

## 0. Method and independence ledger

**Independent (own implementations, `my_*`):** Q8 table from the defining
relations `i²=j²=(ij)²=-1`; exact rref/rank/nullspace/particular-solver over
F_5; Def 2.10 builder from the paper formula
`H_X=[♮A⊗I_{m_B}, −I_{m_A}⊗B♮]`, `H_Z=[I_{n_A}⊗(B♮)ᵀ,(♮A)ᵀ⊗I_{n_B}]`
with `♮A=[L(a_ij)ᵀ]`, `B♮=[R(b_ij)]`, `L(a)[g,h]=a[gh⁻¹]`, `R(a)[g,h]=a[h⁻¹g]`;
factor distance `dmin` by full kernel enumeration / Singleton-branch search;
`build_I`; physical columns; scalar weight; the Part C condition functions;
the Part E Kunneth computation.

**Cross-checks (agreement, log 0b.1–0b.3, B.1–B.2, A.3a):** own Q8 table ==
project `ELEMS/mul`; own Def 2.10 == T17 `def210` entrywise (3 random);
own builder satisfies `H_X H_Zᵀ=0` (5 random); own `build_I` == T17's; own
physical columns == T20's; own factor distances == T22's `factor_ds`.

**Replayed (clearly marked `[REPLAY]`):** A,B,c reconstruction uses T23's
constructors (same seeds) and T23's `min_scalar_weight`; comparisons against
the T23 log. Anything not so marked was recomputed.

## 1. Part A — the 13 examples

All 14 T23 crafts recovered (10 X-crafts, 4 Y-crafts); Y-(3,2)#3 has d₀=4
and is correctly ineligible (cap 1, no w=1 vector). For each instance:
entries of A are supported on G_A and of B on G_B (A ∈ M(F_q[G_A]),
B ∈ M(F_q[G_B]), square shapes); the four factor distances
`(d(A), d(B), d(Aᵀ), d(Bᵀ))` computed independently equal T22's values and
the T23 log entries exactly (14/14); `d₀ = min` of the four; each stored c
satisfies `H_X c = 0` with scalar weight equal to the reported w, and the
replay weight equals the independent-search weight. Eligible set: exactly
13 (10 × d₀=8, 3 × d₀=6), all `w_H(c)=2`, all strictly
`w_H(c) < ⌊d₀/2⌋` (2<4 resp. 2<3). X-(1,3)#0 support `[0,24]` matches the
T23 log.

## 2. Part B — membership, physical matrices only

Coordinate ordering and the ABH coset map printed in the log (column index
A-part `(j,r,g)→(j·m_B+r)·8+idx(g)`, B-part offset `8·n_A·m_B`; HX rows
`(i,s,g)`, HZ rows `(j,t,g)`; `g = i^{pa}·j^{qa}·h`, `h∈Z={1,z}`). For each
of the 13 (exact dims, ranks, residuals, certificates in the log), using
`H_X[:,I]`, `H_Z[:,I]` **as built** (never a reduced substitute):

1. `c[I] ∈ ker H_X[:,I]` — residual vector exactly 0 (13/13).
2. `c[I] ∈ rowspace H_Z[:,I]` — `r(H_Z[:,I]) = r([H_Z[:,I]; c[I]])`
   (13/13; ranks e.g. 13/13 at |I|=16, 22/22 at |I|=24).
3. `c ∈ rowspace H_Z` — `r(H_Z) = r([H_Z; c])` **and** an explicit
   certificate `y` with `H_Zᵀ y = c` (residual 0, |supp y|=1) (13/13).
4. `supp(c) ⊆ I` (13/13), so the zero-extension of `c[I]` equals `c`.

## 3. Part C — necessary & sufficient condition for `H_X c = 0`, w_H(c)=2

Setup (own entries, cross-checked in 0b.2): with `c = α e_p + β e_r`,
`α,β ≠ 0`, `H_X c = 0` ⇔ `col_r = λ·col_p` with `λ = −α/β ∈ F_q^*`.
Write a column by its label `(j,r,g_p)` (A-part) or `(u,t,g_p)` (B-part).
Column entries at row `(i,s,g)`:

- A-part: `[s=r]·a_ij[g_p·g⁻¹]`  (from `L(a)ᵀ[g,g_p] = a[g_p·g⁻¹]`);
- B-part: `−[i=u]·b_st[g_p⁻¹·g]` (from `−R(b)[g,g_p] = −b[g_p⁻¹·g]`).

**Case A–A** (both labels A-part, both columns nonzero): necessary and
sufficient:

- (i) `r = r'` (else the `δ`-supports are disjoint on one side);
- (ii) for every row `i`: `a_ij[x] = λ⁻¹·a_ij'[(g_p'·g_p⁻¹)·x]` for all
  `x ∈ G` — same λ and the same translation `g_p'·g_p⁻¹` for all rows i.

*Derivation:* entrywise `a_ij'[g_p'·g⁻¹] = λ·a_ij[g_p·g⁻¹]`; substitute
`x = g_p·g⁻¹` (so `g_p'·g⁻¹ = (g_p'·g_p⁻¹)·x`).

**Case B–B:** necessary and sufficient:

- (i) `u = u'`;
- (ii) for every `s`: `b_st[x] = λ⁻¹·b_st'[(g_p⁻¹·g_p')·x]` for all x.

*Derivation:* `b_st'[g⁻¹·g_p'] = λ·b_st[g⁻¹·g_p]`; substitute
`x = g⁻¹·g_p`, giving `b_st'[x·(g_p⁻¹·g_p')] = λ·b_st[x]`.
Note the A–A translation is `g_p'·g_p⁻¹` and the B–B translation is
`g_p⁻¹·g_p'` — **inverses of each other** (an earlier single-formula
recollection was wrong; both are now as coded and tested).

**Case cross** (p A-part `(j,r,g_p)`, q B-part `(u',t',g_p')`): necessary
and sufficient:

- (i) `A[i,j] = 0` for all `i ≠ u'` and `B[s,t'] = 0` for all `s ≠ r`
  (the two column supports must coincide as sets of rows: the A-column
  lives in rows `{u'}×·` and the B-column in `·×{r}`, forcing the free
  slot indices to match: A-slot `r` = B-column's nonzero row, B-slot
  `u'` = A-column's nonzero row);
- (ii) for all `g ∈ G`: `−b_{r,t'}[g_p'⁻¹·g] = λ·a_{u',j}[g_p·g⁻¹]`
  (equivalently `a_{u',j}[x] = −λ⁻¹·b_{r,t'}[g_p'⁻¹·x⁻¹·g_p]`).

*Derivation:* equate `−b[g_p'⁻¹·g] = λ·a[g_p·g⁻¹]` at the common row
`(u', r, g)`; the δ-patterns force the zeroing in (i).

Degenerate case (a zero H_X column) gives w=1 vectors; with both columns
zero the relation holds vacuously. No audited instance has a zero column.

**Verification (log Part C):** C.1 — all 13 instances are cross-block,
`λ = −α/β = 4`, conditions hold. C.2 — exhaustive test on 2 fresh random
instances: every one of 6576 column pairs satisfies
(`∃λ: proportional`) ⇔ (derived conditions with that λ) (agreement on both
sides). C.3 — constructed positive A–A and B–B pairs (3 trials each) satisfy
their conditions for the true λ and **reject** a wrong λ. Together these
test both directions of the iff in all three cases.

## 4. Part D — does the premise imply the memberships?

**Proved outright (algebraic, independent of finite evidence):**

- D.1a: `supp(c) ⊆ I` by construction of `I_A, I_B` from c's own support
  (T21 E4), so zero-extension of `c[I]` equals `c`; hence stmt2 ⇒ stmt3
  (extend a rowspace certificate by zeros).
- D.1b: stmt3 holds on all 27 audited eligible vectors (14 T22 d₀=∞
  class-2 + 13 T23 finite-d₀); stmt2 on all 13 finite-d₀ (Part B) and the
  T22 premises.
- D.2: T18's six proof-step counterexamples have `d₀=4` and **scalar**
  weight 4 ≥ ⌊d₀/2⌋ = 2 — they are *outside* the scalar regime, hence not
  counterexamples to the scalar-weight statement (independently reproduced:
  premise true, stmt2/stmt3 false, `w_scalar=4`, `w_block=1`).

**Computational findings (not proofs):**

- D.3: same-block w=2 construction experiment (40 trials, trivial B):
  no instance with d₀ ≥ 6 was obtained; all pairs found satisfy the Part C
  conditions. Among eligible examples, cross-block structure is universal
  so far — *observation, not a necessity proof*.
- D.4: no eligible w ≥ 3 exists in the searched landscapes (T22 exhaustive
  to w=3 at d₀=8; T23 MITM through w=5 at d₀=12; own searches return
  min w=2). Whether an eligible w ≥ 3 instance exists: UNRESOLVED.

**Precise missing condition (D.5):** the paper's chain needs
reduced Lemma 3.7 ⇒ *physical* membership. The missing lemma is an
identification of the physical partial matrices with the reduced pair
(permutation/tensor form over the abelian `F_q[G_AB]`). T18 showed sizes
differ by `|G_AB|`, so no plain permutation exists; no such lemma is proved
in the project (T21 obligation: reduced-H_Z formula). Without it (or a
direct physical argument) the implication is UNRESOLVED: 27/27 positive
instances, 0 scalar-regime counterexamples.

## 5. Part E — rectangular Lemma 3.7

**Statement (own formulation).** `H` finite abelian, `gcd(q,|H|)=1`,
`R = F_q[H]` commutative semisimple. `A ∈ Mat_{m×n}(R)`,
`B ∈ Mat_{m'×n'}(R)` with full column rank of the F_q-expansions
(equivalently: injective as R-module maps; `dim C = 0`). Then
`k = dim ker H_X − rank H_Z = 0` for the Def 2.10 complex over abelian H
(there L = R and the naturals agree; shapes rectangular, no squareness
used).

**Proof.** The LP complex is the tensor product of the two two-term
complexes `C_A: 0→R^n →A R^m`, `C_B: 0→R^{n'} →B R^{m'}` over the
commutative semisimple ring R. Over a semisimple ring `Tor_1 = 0`, so the
Künneth sequence gives
`H_1(C_A⊗C_B) = H_1(C_A)⊗H_0(C_B) ⊕ H_0(C_A)⊗H_1(C_B)`.
Full column rank gives `H_1(C_A) = ker A = 0` and `H_1(C_B) = ker B = 0`,
hence `H_1 = 0`, i.e. `k = dim H_1 = 0`. ∎

**Computational verification:** E.1 — k=0 on 48/48 full-column-rank trials
across square, one-square and neither-square shapes (m≠n on both factors);
E.2 — negative control: when full column rank fails, k>0 occurs (14/100),
so the hypothesis is load-bearing.

**Applicability to Task 23's physical matrices (E.3): NOT established.**
On X-(3,3)#2: `|I| = 24` physical columns vs 12 script-reduced columns;
physical HX rows 72 vs reduced rows 36 — sizes differ by `|G_AB| = 2`
(reproduces T18 E4(a) on a T23 instance), so no plain permutation
identifies them. Moreover the physical partial matrices live over
`F_q[Q8]` (non-abelian), while the lemma's coefficient algebra is the
commutative `F_q[G_AB]`. The lemma therefore applies to the **reduced**
pair only; substituting reduced for physical is exactly the unproved
identification step (T21 obligation) and was **not** done.

## 6. Part F — final verdicts

1. **T23 examples independently verified: YES** — 13/13 reconstructed;
   coefficient restrictions, four factor distances (own exact dmin ==
   T22 == T23 log), `d₀ = min` of four, scalar weights, strict
   `w < ⌊d₀/2⌋`; all three membership statements re-derived with own
   ranks on the physical matrices.
2. **Cross-block proportional-column condition: PROVED** — necessary &
   sufficient conditions derived for all three cases (Part C), verified on
   the 13 (positive), exhaustively on fresh instances (negative), and on
   constructed A–A/B–B positives with wrong-λ rejection.
3. **Restricted-membership implication: UNRESOLVED** — 27/27 positive
   audited instances, zero scalar-regime counterexamples (T18's six are
   scalar-out-of-regime), no proof: the physical–reduced identification
   lemma is missing (D.5).
4. **Zero-extension / `c ∈ rowspace H_Z`: UNRESOLVED in general;
   PROVED stmt2 ⇒ stmt3** (supp(c) ⊆ I); holds on all 27 audited.
5. **Rectangular Lemma 3.7: PROVED as a statement** (Künneth over the
   semisimple `F_q[H]`, rectangular shapes unrestricted; computational
   verification incl. neither-square shapes; hypothesis load-bearing).
   **Applicability to Task 23's physical partial matrices: NOT
   ESTABLISHED** (abelian/non-abelian + `|G_AB|` size mismatch); applies
   to the reduced pair only — no silent substitution made.
6. **Q8 distance bound `D ≥ ⌊d₀/2⌋`: NEITHER proved NOR disproved**
   (UNRESOLVED) — no claim from finite computational evidence.
