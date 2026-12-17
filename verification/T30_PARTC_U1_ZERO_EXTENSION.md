# T30 Part C — U1: The Zero-Extension Membership Implication

**Deliverable:** `verification/T30_PARTC_U1_ZERO_EXTENSION.md` (exactly one file; no other files created or edited).

**Status: U1 general implication DISPROVED (hand-checkable counterexamples over F_3).
Theorem-core (c-shaped) instance: OPEN — every tested instance passed the full chain,
but finite testing cannot prove the general special-case claim (standing rule).
Theorem 3.8 remains OPEN. No bound verdict (D >= floor(d0/2) is neither proved nor
disproved by this part). Parts D/E not started; U2–U5 not investigated.**

Sources re-read before analysis (no summaries relied upon):
- `verification/t30_partA_transcription.md` — Theorem 3.8 statement + proof definitions
  (p.12), reduced matrices (p.12), proof remainder incl. zero-extension (p.13).
- `verification/T30_PARTB_HZ_RECONCILIATION.md` — buckets P1–P5 / C1–C4 / U1–U5;
  printed reduced H_X[𝒥] omits the ℓ-factors (P5/C2, ℓ_A = ℓ_B row-compatible);
  printed reduced H_Z[𝒥] is *not* the restriction of the full H_Z (U2 territory).
- `T27_MATHEMATICAL_REPORT.md` A.1 (S ∩ K criterion, both directions exact),
  A.2 (sharpness example H_Z = [1 1]).
- `verification/T25_MATHEMATICAL_REPORT.md` (affine/ℓ-corrected restriction derivations),
  T26 (restricted rowspace), T29 (T23-family zero-extension verified — supporting
  evidence only).

---

## 1. Question and notation

**Question (U1).** Let `restricted` be the printed reduced parity-check matrix
H_Z[𝒥] of Theorem 3.8's proof, `full` the physical H_Z, and `embed_𝒥` the
zero-extension map that places a vector of coordinates on 𝒥 into the ambient
positions and leaves all other coordinates 0. Does

> (P1) v ∈ row(restricted)  ∧  (P3) supp(v) ⊆ 𝒥   ⟹   (P2) embed_𝒥(v) ∈ row(full) ?

We do **not** assume this is true. We use the exact criterion of T27 A.1:

> (P4) embed_𝒥(v) ∈ row(full)  ⟺  S ∩ K ≠ ∅,
> S := { y : full[:,𝒥]ᵀ y = v },  K := ker(full[:,𝒥ᶜ]ᵀ).

**Notation used below.**

- Field: F_q (all computations in this part: q = 3, exact integer arithmetic mod 3).
- Physical pair (Def 2.10 instantiation, CSS-verified in every run):
  H_X = [ L(a)ᵀ | −R(b) ],  H_Z = [ R(b)ᵀ | L(a) ],
  with L(a)[g,h] = a[g h⁻¹], R(a)[g,h] = a[h⁻¹ g], group elements g,h ∈ G.
- Printed reduced pair (Theorem 3.8, p.12, over F_q[G_AB], entries expanded by
  regular representation):
  H_Z[𝒥] = [ I_{|I_A|} ⊗ B♯ᵀ[I_B] , ♯Aᵀ[I_A] ⊗ I_{|I_B|} ],
  H_X[𝒥] = [ ♯A[I_A] ⊗ I_{ℓ_B m_B} , −I_{m_A ℓ_A} ⊗ B♯[I_B] ]  (ℓ-corrected;
  the printed form omits ℓ_B/ℓ_A — P5/C2, row-compatible here because ℓ_A = ℓ_B = 2).
- ♯A = [L_{G_AB}(a)ᵀ] with coset decomposition of left multiplication;
  B♯ = [R_{G_AB}(b)] with coset decomposition of right multiplication
  (both validated in §5).
- Coordinate sets: I_A ⊆ [m_A ℓ_A], I_B ⊆ [m_B ℓ_B] (plain italic, column labels);
  𝒥 = 𝒥_A × [ℓ_B m_B] ∪ 𝒥_B × [ℓ_A m_A] (script ℐ labels, p.12);
  |𝒥_μ| = |G_AB|·|I_μ| (p.12).
- The four properties are kept distinct throughout:
  **P1** restricted membership, **P2** full membership after zero-extension,
  **P3** support containment, **P4** compatible-extension existence (S ∩ K ≠ ∅).
  By T27 A.1, P2 ⟺ P4 exactly; P1 ∧ P3 does **not** imply P4 in general (§3).

**Why the four must be distinguished.** The proof of Theorem 3.8 uses them in
sequence: c[𝒥] ∈ C(H_X[𝒥]) "by construction" (a statement about the *reduced*
object), hence c[𝒥] ∈ C(H_Z[𝒥])⊥ (Lemma 3.7 gate), hence — *by extending with
zeroes* — membership in the *full* rowspace (p.13). The last arrow is exactly
P1 ∧ P3 ⟹ P2, and it is the only arrow that moves between the reduced and the
full matrix. Successful restricted solve ≠ full membership (T27 standing rule).

---

## 2. Precise formulation (dimensions and transpose conventions)

### 2.1 General form

Let M ∈ F_q^{r×n} (the "full" matrix), let J ⊆ [n] with |J| = j, and let
M^r ∈ F_q^{r'×j} (the "restricted" object — in the theorem, the printed reduced
matrix, whose columns are *labeled* by 𝒥 but which, per Part B/U2, is not in
general the column restriction M[:,J]). Let φ: [j] → J be the label map
("embedding map"), and define

    embed_φ : F_q^j → F_q^n,   embed_φ(v)[φ(i)] = v[i],  embed_φ(v)[k] = 0 for k ∉ J.

Implication **I**:  v ∈ row(M^r) ∧ supp(v) ⊆ J  ⟹  embed_φ(v) ∈ row(M).

Criterion (T27 A.1, restated with M in place of H_Z, exact both directions):

    embed_φ(v) ∈ row(M)  ⟺  S ∩ K ≠ ∅,
    S = { y ∈ F_q^r : M[:,J]ᵀ y = v }   (v read in *sorted-J* coordinates),
    K = ker( M[:,Jᶜ]ᵀ ) ⊆ F_q^r.

Proof of the equivalence (from T27 A.1): (⇐) if y ∈ S ∩ K then
Mᵀ y = M[:,J] y[J] + M[:,Jᶜ] y[Jᶜ] = v + 0 = v, so embed(v) = Mᵀ y ∈ row(M).
(⇒) if embed(v) = Mᵀ y₀ then the J-coordinates give M[:,J]ᵀ y₀ = v (y₀ ∈ S)
and the Jᶜ-coordinates give M[:,Jᶜ]ᵀ y₀ = 0 (y₀ ∈ K). ∎

Note the role of the label map: S is built from the **physical** columns M[:,J],
not from M^r. When M^r ≠ M[:,J] (Part B: printed reduced ≠ restriction), P1
places no constraint on S at all — implication I then has no reason to hold.

### 2.2 Theorem instance (as computed in this part)

- Group data: D_8 (|G| = 8), G_A = ⟨r⟩ = {(0,0),(1,0),(2,0),(3,0)},
  G_B = {(0,0),(2,0),(0,1),(2,1)}, G_AB = ⟨r²⟩ = {(0,0),(2,0)}.
  Hypothesis check: ℓ_A·ℓ_B·|G_AB| = 2·2·2 = 8 = |G| ✓ (proper subgroups,
  G_AB abelian, normal in both — standard for D_8).
- Reps: g_k = {e, r} (G_A/G_AB), g^{(j)} = {e, s} (double-coset reps),
  r_t = {e, r} (G_A/G_AB for the B-side), s_β = {e, s} (G_B/G_AB).
- Label bijections (verified on all 8 elements in every run):
  - A-side:  g = g_k · g^{(j)} · λ,  λ ∈ G_AB   → E2[g] = (k, j, λ)  ∈ {0,1}²×{0,1}
  - B-side:  g = r_t · λ · s_β,      λ ∈ G_AB   → PSI[g] = (t, β, λ)
    (this B-side order was *found by exact entry matching* against −R(b);
    the naive order λ·s_β·r_t fails 32/64 entries — see §5.5; label order is
    exactly what U3 is about).
- Dimensions (m_A = m_B = 1 instance): H_X, H_Z ∈ F_q^{8×16}
  (rows = |G| syndrome rows of Def 2.10's instantiation; cols = 2|G|).
  n_A/n_B of the theorem statement remain undefined (Part A finding) — this
  part sidesteps them by using the physical matrices and the printed reduced
  pattern with explicitly computed dimensions.
- Reduced objects, per (I_A, I_B): H_Z[𝒥] has |I_A||I_B|·|G_AB| rows and
  |G_AB|·(|I_A| ℓ_B m_B + |I_B| ℓ_A m_A) = |𝒥| columns; H_X[𝒥] (ℓ-corrected)
  has m_Aℓ_A·ℓ_Bm_B·|G_AB| = 8 rows and |𝒥| columns.
- Embedding map φ: block 1 (a_i, c_j, λ) ↦ E2[ g_{I_A[a_i]} · g^{(c_j)} · λ ];
  block 2 (κ, b_i, λ) ↦ 8 + PSI[ r_κ · λ · s_{I_B[b_i]} ]. Both blocks verified
  entry-level against the full matrices (§5.5).

---

## 3. Proof or counterexample for the general implication

**Verdict: implication I is FALSE in general. Two counterexamples, hand-checkable
over F_3, no label map involved beyond the identity of positions.**

### G1 — literal column restriction (M^r = M[:,J])

Take q = 3, M = [1 1] ∈ F_3^{1×2}, J = {0}, M^r = M[:,{0}] = [1] ∈ F_3^{1×1},
v = (1) ∈ F_3^1.

1. P1: row(M^r) = { y·(1) : y ∈ F_3 } = F_3, so v = (1) ∈ row(M^r). ✓
2. P3: supp(v) = {0} ⊆ J. ✓
3. embed(v) = (1, 0) ∈ F_3².
4. row(M) = { y·(1,1) : y ∈ F_3 } = {(0,0), (1,1), (2,2)}. (1,0) ∉ row(M)
   since the two coordinates of any row vector are equal, and 1 ≠ 0 in F_3.
   **P2 fails.** ✗
5. Criterion cross-check (T27 A.1): S = { y : M[:,{0}]ᵀ y = v } = {1} ≠ ∅;
   K = ker( M[:,{1}]ᵀ ) = ker([1]) = {0} (dimension 0, since M[:,{1}] has
   full column rank 1). S ∩ K = {1} ∩ {0} = ∅ — consistent with step 4. ✓

This is exactly the pattern of T27 A.2's sharpness example (there: H_Z = [1 1],
I = {0}, c = (1,0)); it is reproduced here as an independent, fully arithmetic
check of the same phenomenon for the P1 ∧ P3 ⟹ P2 direction.

### G2 — restricted object that is not a restriction of M

Take q = 3, M = [1 1] ∈ F_3^{1×2}, but M^r = [1 0] ∈ F_3^{1×2} (not M[:,J] for
any J: M[:,{0,1}] = [1 1] ≠ [1 0], and M[:,{0}] has the wrong shape).
Let J = {0,1}, v = (1,0).

1. P1: row(M^r) = { y·(1,0) }, so v ∈ row(M^r). ✓
2. P3: supp(v) = {0} ⊆ J. ✓
3. embed(v) = (1,0) (J = everything). row(M) = {(0,0),(1,1),(2,2)};
   (1,0) ∉ row(M). **P2 fails.** ✗
4. Criterion: S = { y : (y, y)ᵀ = (1,0) } = ∅, so S ∩ K = ∅. ✓ consistent.

G2 matters because it is the *shape* of the theorem's situation: the printed
reduced matrix is not the column restriction of the full matrix (Part B, U2).
Whenever M^r and M[:,J] differ, P1 says nothing about the physical columns that
S and K are built from.

### Why failure is generic (dimension count, hand argument)

For M ∈ F_q^{r×n} and J ⊆ [n] with M[:,Jᶜ] of full column rank |Jᶜ| ≤ r
(generic when |Jᶜ| ≤ r), K = ker(M[:,Jᶜ]ᵀ) = {0}. Then S ∩ K ≠ ∅ forces
0 ∈ S, i.e. v = 0. Hence **every nonzero v ∈ row(M^r) with supp(v) ⊆ J is a
counterexample** whenever K = {0}. G1 realizes this exactly: |Jᶜ| = 1 = r and
M[:,Jᶜ] = [1] has rank 1, so K = {0}. No hypothesis of Theorem 3.8 changes this
elementary linear algebra; therefore no proof step may use implication I in its
general form.

---

## 4. Analysis of the theorem's special construction

The proof's actual use of zero-extension is narrower than implication I: the
vector is **c-shaped** — c ∈ ker(H_X), supp(c) ⊆ 𝒥 (so P3 holds by support
tracking), threshold-admissible (w_H(c) < ⌊d₀/2⌋), and the chain runs

    (i)  physical by-construction:  H_X[:,𝒥] · c[𝒥] = 0     (from H_X c = 0, supp ⊆ 𝒥)
    (ii) reduced pair over F_q[G_AB]: C(H_X[𝒥]) = C(H_Z[𝒥])⊥  (CSS + Lemma 3.7 gate)
    (iii) hence c[𝒥] ∈ row(H_Z[𝒥])  (= P1)
    (iv) zero-extension ⇒ c ∈ row(H_Z)  (= P2, the p.13 claim).

### 4.1 What extra conditions does the construction supply?

- **(P3) support containment** — supplied: I_A, I_B are *defined* as the column
  labels incident to nonzero entries of c (p.12), so supp(c) ⊆ 𝒥 by construction.
- **(i) physical by-construction** — supplied and verified: H_X[:,𝒥] c[𝒥] = 0
  holds for the physical matrix for any c ∈ ker H_X with supp ⊆ 𝒥 (checked
  True in §5, Instance U).
- **(ii) reduced-pair properties** — partially supplied and verified *internally*:
  the reduced pair is CSS in all 8 tested configurations (H_X[𝒥]·H_Z[𝒥]ᵀ = 0,
  nnz = 0), and the chain (i)→(iii) transferred correctly under the verified
  label map (reduced by-construction True, CHECK1 True — §5). What is *not*
  established here: Lemma 3.7's physical invocation (dim C(♯A[I_A]) = dim
  C(B♯[I_B]) = 0 as hypotheses of the physical theorem) — that gate is Part E
  and was not investigated.
- **(P1)∧(P3) ⟹ (P4)/(P2) for c-shaped v** — *not supplied as a general
  principle* (§3 disprove it in general); it can only hold as a consequence of
  (i)–(iv) above. On the tested instances the full chain held (§5), including
  CHECK2 (the p.13 claim itself).

### 4.2 Structural facts at m = 1 (hand-derivable, used to scope the tests)

Let m_A = m_B = 1 (so A = a ∈ F_q[G_A], B = b ∈ F_q[G_B], and Aᵀ = A, Bᵀ = B).

- **No zero columns of H_X** for a, b ≠ 0: a zero column would force a row of
  L(a) (resp. a column of R(b)) to vanish identically, i.e. a = 0 (resp. b = 0).
  Hence every nonzero c ∈ ker(H_X) has w_H(c) ≥ 2.
- **Non-units ⇒ no admissible nonzero c.** If a (or b) is a non-unit, left (resp.
  right) multiplication by it on the 4-dimensional space F_q[G_A] (resp. F_q[G_B])
  is singular, so d(C(A)) ≤ 4 (a nonzero kernel vector has weight ≤ 4), likewise
  for the transposes (equal to A, B at m = 1). Thus d₀ ≤ 4 and
  ⌊d₀/2⌋ ≤ 2; admissibility w_H(c) < ⌊d₀/2⌋ ≤ 2 with w_H(c) ≥ 2 is impossible.
  **At m = 1, non-unit instances never exercise the zero-extension step.**
  (Confirmed: Instance N, d₀ = 2, threshold 1, min w_H(ker H_X) = 2.)
- **Units ⇒ threshold vacuous.** If a and b are units, all four codes in d₀ have
  trivial kernel, d₀ = ∞ by convention, ⌊d₀/2⌋ = ∞, and *every* c is
  admissible. (Confirmed: Instance U, threshold ∞.)

### 4.3 Degenerate incident sets (boundary gap, reported not guessed)

If supp(c) lies entirely in one block (e.g. I_B = ∅), the printed reduced pair
acquires a zero-size block: B♯[∅] is 2×0, H_Z[𝒥] collapses to zero rows, and
Lemma 3.7's square/rectangular-matrix hypotheses are not applicable as printed.
This occurred in Instance N's TEST2 (c supported at positions {0,4}, both in the
A-part). The sub-question is reported as a gap: the printed construction does
not cover one-block supports. (For Instance N the step is moot anyway: no
nonzero admissible c exists, §4.2.)

### 4.4 Verdict for the special construction

**OPEN.** Every tested instance passed the complete chain (§5), and the labels
used were verified entry-level against the full matrices (§5.5) — but finite
testing over two instances cannot promote "the construction supplies sufficient
extra conditions" to a theorem (standing rule: no general theorem from finite
computations). Conversely, §3 shows the *general* implication cannot be what the
proof relies on; the burden is entirely on the special construction, and it is
not discharged here.

---

## 5. Computational checks (field, matrices, coordinate sets, results)

All arithmetic exact mod 3 (Python ints; Gaussian elimination over F_3 with
modular inverses; no floats). Protocol: independent implementation, run to
completion, exit code 0.

### 5.1 Instances

| | Instance U ("units") | Instance N ("non-units") |
|---|---|---|
| a ∈ F_3[G_A] | r³ (found by exhaustive unit search; first unit in basis order) | 1 + r² |
| b ∈ F_3[G_B] | s·r² (first unit in basis order) | 1 + s |
| circulant d(C(A)) on G_A | ∞ (unit) | 2 |
| circulant d(C(B)) on G_B | ∞ (unit) | 2 |
| d₀ / threshold ⌊d₀/2⌋ | ∞ / ∞ (all c admissible) | 2 / 1 (no nonzero c admissible) |
| H_X, H_Z | (8,16), (8,16); CSS nnz = 0 | (8,16), (8,16); CSS nnz = 0 |
| rank H_X / rank H_Z / dim ker H_X | 8 / 8 / 8 | 6 / 6 / 10 |
| min w_H of nonzero c ∈ ker H_X | 2 (positions {0, 15}) | 2 (positions {0, 4}) |

Group/bijection assertions in every run: |G| = 8, |G_A| = |G_B| = 4,
|G_AB| = 2, ℓ_A ℓ_B |G_AB| = 8; E2 and PSI bijections cover all 8 elements.

Printed ♯ data (over F_3[G_AB], coordinates (λ=e, λ=r²)):
- Instance U: ♯A = [[(0,0),(0,1)],[(1,0),(0,0)]], B♯ = [[(0,0),(0,1)],[(0,1),(0,0)]]
- Instance N: ♯A = [[(1,1),(0,0)],[(0,0),(1,1)]], B♯ = [[(1,0),(1,0)],[(1,0),(1,0)]]

Coefficient validation (hand-checkable identity): expand(♯A_raw) with coset
coordinates (k, λ) ↦ g_k λ equals L_{G_A}(a) entrywise — **True** (Instance U;
this pins the left-coset decomposition a·g_k = Σ g_{kp} λ used for ♯A).
B♯ uses the right-coset decomposition s_β·b = Σ s_{β'} λ with λ = s_{β'}⁻¹·p
(the order s_β⁻¹·p, not p·s_β⁻¹ — the latter is wrong because s and r do not
commute; a bug of this kind was found and fixed during development, §5.5).

### 5.2 TEST1 — arbitrary vectors of row(H_Z[𝒥]) (the implication for theorem-shaped objects)

Protocol, per (I_A, I_B) ∈ {[0],[0,1]}² (8 configurations, 2 instances):
build H_Z[𝒥] (printed pattern, expanded) and H_X[𝒥] (ℓ-corrected); label set
𝒥 via E2/PSI; label map φ (§2.2); test vectors = all rows of H_Z[𝒥] plus the
sum of the first two rows when ≥ 2 rows (3, 5, 5, 9 vectors per configuration);
for each nonzero v: check P1 by construction (v is a row), then check
P2 = embed_φ(v) ∈ row(H_Z) by exact solve over F_3.

Results (final run, corrected labels):

| Instance | (I_A, I_B) | H_Z[𝒥] dims (rank) | H_X[𝒥] dims (rank) | \|𝒥\| | reduced CSS nnz | tested | P2 failures |
|---|---|---|---|---|---|---|---|
| U | ([0],[0])     | (2,8) r2   | (8,8) r6   | 8  | 0 | 3 | 0 |
| U | ([0],[0,1])   | (4,12) r4  | (8,12) r8  | 12 | 0 | 5 | 0 |
| U | ([0,1],[0])   | (4,12) r4  | (8,12) r8  | 12 | 0 | 5 | 0 |
| U | ([0,1],[0,1]) | (8,16) r8  | (8,16) r8  | 16 | 0 | 9 | 0 |
| N | ([0],[0])     | (2,8) r2   | (8,8) r5   | 8  | 0 | 3 | 0 |
| N | ([0],[0,1])   | (4,12) r3  | (8,12) r5  | 12 | 0 | 5 | 0 |
| N | ([0,1],[0])   | (4,12) r4  | (8,12) r6  | 12 | 0 | 5 | 0 |
| N | ([0,1],[0,1]) | (8,16) r6  | (8,16) r6  | 16 | 0 | 9 | 0 |

**Totals: 44 tested vectors, 0 failures of P2.** The reduced pair is internally
CSS in all 8 configurations. So on these instances implication I *holds* for
every tested theorem-shaped vector — in contrast to the general counterexamples
of §3, which are not theorem-shaped (M^r is not the printed reduced matrix of
any (A,B) pair, and G2's M^r is not a restriction at all).

### 5.3 TEST2 — the c-shaped vector (the proof's actual use)

**Instance U** (threshold ∞ ⇒ c admissible):
- c = min-weight nonzero element of ker H_X, w_H(c) = 2, positions {0, 15}.
- Incident labels: position 0 → E2[e] = (0,0,0) ⇒ I_A = [0];
  position 15 → 8 + PSI[r³s] with r³s = r¹·r²·s ⇒ (t,β,λ) = (1,1,1) ⇒ I_B = [1].
- 𝒥: |𝒥| = 8; supp(c) ⊆ 𝒥 — **True** (P3).
- Reduced pair: H_Z[𝒥] (2,8), H_X[𝒥] (8,8), reduced CSS nnz = 0.
- (i) physical by-construction: H_X[:,𝒥]·c[𝒥] = 0 — **True**.
- (ii) reduced by-construction: H_X[𝒥]·c[𝒥] (φ-order) = 0 — **True**.
- CHECK1 (P1): c[𝒥] ∈ row(H_Z[𝒥]) — **True**.
- CHECK2 (P2): c ∈ row(H_Z) — **True**.
- Admissibility: w_H(c) = 2 < ∞ — **True**.

The complete chain (i)→(iv) of §4 held on this instance.

**Instance N:** TEST2 incident sets I_A = [0], I_B = [] — degenerate (§4.3),
SKIPPED with the gap reported. (Moot anyway: threshold 1 ⇒ no nonzero admissible
c, §4.2.)

### 5.4 General counterexamples (output of the same run)

- G1: `v in row(M^r)? True | embed=(1,0) in row(M)? False | S nonempty=True`
  (K = {0} by hand, §3).
- G2: `v in row(M^r)? True | embed in row(M)? False`.

### 5.5 Label verification (and why it matters — U3 in miniature)

- A-side: the map (k, j, λ) ↦ g_k g^{(j)} λ reproduces H_X's A-block exactly
  under row and column application — **0 mismatches out of 64** (Instance U).
- B-side: the naive order g = λ·s_β·r_t fails (32/64 mismatches against −R(b));
  brute force over product-order candidates found exact matches for
  g = r_t·λ·s_β (and the variant r_t·s_β·λ, which coincides here because this
  instance's a is invariant under r ↦ r³) — **0 mismatches**, bijections on
  8 elements. The final TEST1/TEST2 numbers use g = r_t·λ·s_β.
- Entry multiset of the ℓ-corrected H_X[𝒥] (full indices) equals that of the
  physical H_X — consistent with Part B's "ℓ-corrected = restriction up to
  labeling" while the *printed* reduced form deviates (P5/C2).
- Takeaway recorded, not resolved: the outcome of P1 ∧ P3 ⟹ P2 on theorem-shaped
  vectors depends on the label map φ; the general counterexamples of §3 do not.

---

## 6. Status of U1

| Sub-question | Status |
|---|---|
| (1) exact matrices/sets/maps identified | DONE — §1, §2 (physical pair, printed reduced pair, 𝒥, φ, S, K) |
| (2) precise formulation with dims/transposes | DONE — §2 |
| (3) proof or counterexample | **General implication: DISPROVED** (G1, G2, §3; hand-checkable over F_3) |
| (4) does the special construction supply sufficient extra conditions? | **OPEN** — chain verified on all tested instances (44/44 TEST1, full TEST2 on U); not provable from finite tests; one degenerate case gap; Lemma 3.7 physical gate = Part E |
| (5) four properties distinguished | DONE — P1–P4; P2 ⟺ P4 (T27 A.1); P1∧P3 ⇏ P4 in general |
| (6) T23 examples as supporting evidence only | DONE — T29's verification of the T23-family zero-extension is cited as supporting evidence for special constructions, never as a universal proof |
| (7) implication for Theorem 3.8 | §7 |

**Overall U1 status: PARTIAL-NEGATIVE for the general statement (disproved),
OPEN for the theorem-core statement.**

---

## 7. What U1 establishes — and does not establish — about Theorem 3.8

**Establishes:**

1. The p.13 zero-extension step, *read as the general implication*
   P1 ∧ P3 ⟹ P2, is **false** (G1/G2). Any proof relying on that general form
   is invalid as written; the step can only be salvaged through the special
   c-shaped construction and its extra conditions (§4).
2. At m = 1 the step is structurally vacuous for non-units (no admissible
   nonzero c) and reduces to the full chain for units; the full chain was
   verified on the tested unit instance (CHECK1 and CHECK2 both True).
3. The proof's four logical properties must be kept separate: a successful
   restricted solve (P1) is not full membership (P2); support containment (P3)
   is supplied by the construction; compatible-extension existence (P4) is
   equivalent to P2 and is what actually fails in the general counterexamples.

**Does not establish:**

1. **Nothing about the bound.** D ≥ ⌊d₀/2⌋ is neither proved nor disproved by
   U1; no direction is claimed (standing rule).
2. The theorem-core claim (c-shaped zero-extension for all admissible
   parameters) is **not proven** — two instances (q = 3, D_8, m = 1, ℓ = 2),
   one non-degenerate TEST2, finite evidence only.
3. Lemma 3.7's physical gate (dim C = 0 hypotheses on the ♯-objects) is not
   verified here (Part E).
4. The full ♯-vs-L identification of the theorem's H_X/H_Z with the physical
   pair (U2) and the general label ordering (U3) are not settled in general —
   only the labels actually used were verified entry-level for these instances.

**Net: Theorem 3.8 remains OPEN.** U1 removes one possible reading of a proof
step (the general implication, disproved) and verifies the special-construction
chain on the tested instances without promoting it to a theorem.

---

## 8. Remaining issues and gaps (reported, not guessed)

1. **n_A, n_B undefined** in Theorem 3.8 (Part A) — U1 avoided them by using
   the physical matrices and explicit reduced dimensions; the definitional gap
   itself stands (Parts D/E territory).
2. **Printed reduced H_X[𝒥] omits ℓ_B/ℓ_A** (P5/C2) — the ℓ-corrected form was
   used (row-compatible here since ℓ_A = ℓ_B = 2); no source was edited.
3. **Printed reduced ≠ restriction of full** (U2) — the reason P1 does not
   constrain S in general; not resolved here.
4. **Label order sensitivity** (U3) — final numbers use the entry-verified
   φ (§5.5); a different admissible order could change TEST1 outcomes in
   principle; the general counterexamples are unaffected.
5. **Degenerate I_A = ∅ or I_B = ∅** — printed construction has a zero-size
   block, Lemma 3.7 not applicable as printed (§4.3).
6. **Lemma 3.7 physical invocation** — Part E (not started).
7. **Finite scope** — 2 instances, q = 3, D_8, m = 1; no family theorem claimed.
8. Parts D and E not started; U2–U5 not investigated beyond the bucket
   references above; no manuscript/plan/theorem edits; no git operations;
   no additional files.

*End of T30 Part C.*
