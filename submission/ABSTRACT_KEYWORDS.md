# Title, Abstract, Keywords, Contributions, Classification

Source of record: `manuscript/main.tex` → `manuscript/main.pdf` (13 pages; mathematics
unchanged since commit `001d2b5`, title-page author metadata added later). Text below is
taken strictly from the final manuscript.

---

## 1. Final title (verbatim from the manuscript)

> **Lifted-product quantum codes over dihedral group algebras: Identification of the
> reduced pair and the status of the distance bound**
> *(sentence case per the target journal's title rules; matches `main.tex`)*

**Author:** Arun Kumar Yadav
**Affiliation:** School of Basic and Applied Sciences, K.R. Mangalam University,
Gurugram, Haryana, India
**E-mail:** arunyadav0307@gmail.com
**ORCID:** 0000-0000-0000-0000 (DUMMY PLACEHOLDER — REPLACE BEFORE SUBMISSION)

## 2. Abstract (verbatim from the manuscript)

Lifted-product (LP) quantum codes over group algebras were introduced in [Kovalev–Pryadko]
and extended to two-block group-algebra codes in [Lin–Pryadko]. For codes built from two
subgroups G_A, G_B ⊆ D_{2n} of the dihedral group, the main distance claim of the
accompanying manuscript is the bound D ≥ ⌊d₀/|G_AB|⌋, where d₀ is the minimum of the
distances of four classical codes attached to the input matrices. This paper completes
that claim honestly. We prove, from scratch and with all conventions pinned:
(i) an *identification theorem*: the reduced pair of G_AB-matrices used in the proof is
entrywise equal to the physical parity-check blocks of the LP code under an explicit
coordinate bijection (with three corrections to the original write-up); (ii) a
*column-independence lemma* that establishes the zero-dimension gate for the reduced
factors, once the four codes of d₀ are defined as the kernel codes of the parity-check
blocks; (iii) the *distance bound itself at m_A = m_B = 1* under the explicit numerical
hypothesis [G_A : G_AB] ≤ 2 and [G_B : G_AB] ≤ 2, via a rank-equality lemma; and (iv) a
*conditional general theorem*: for arbitrary block sizes the bound follows from a single
explicit hypothesis (G2), a zero-extension statement that remains open. The general
bound is therefore neither proved nor disproved; the printed proof's final
zero-extension step fails as written. All claims are backed by deterministic
computations over Q₈, D₈ and D₁₆ reproducible from committed scripts.

(Approximate length: 233 words.)

## 3. Keywords (7)

1. quantum error-correcting codes
2. lifted-product codes
3. group algebra codes
4. dihedral group
5. CSS codes
6. distance bounds
7. quaternion group

Additional neutral index terms, in case the future journal requests a separate
index-term list (5–10 words): Group codes; Quantum error correction; Dihedral groups;
Lifted-product codes; CSS codes; Group algebras.

## 4. Short novelty / contribution statement

- **Identification theorem (new).** The reduced G_AB-matrix pair used in the distance
  proof is shown entrywise equal to the physical parity-check blocks of the lifted-product
  code under an explicit coordinate bijection ψ, with all inversion/power conventions
  pinned by proof; three defects of the original write-up (a non-automatic commutation
  step, a column-index convention, and an off-diagonal argument) are repaired without
  changing the statement.
- **Column-independence lemma (new).** The zero-dimension gate invoked in the original
  proof is proved once the four codes of d₀ are defined explicitly as the kernel codes of
  the four parity-check blocks.
- **Distance bound at m = 1 (new, first proof).** D ≥ ⌊d₀/|G_AB|⌋ is proved for
  m_A = m_B = 1 under [G_A : G_AB], [G_B : G_AB] ≤ 2, via a rank-equality lemma; the
  proof bypasses the reduced machinery entirely.
- **Conditional general theorem (new formulation).** For arbitrary block sizes the bound
  follows from one explicit hypothesis (G2); the original proof's final zero-extension
  step is shown to assert a rowspace membership that is false in general (explicit
  counterexamples), and (G2) is isolated as precisely the open part.
- **Reproducible verification.** All conventions and claims are checked by deterministic,
  exact computations over Q₈, D₈, D₁₆ from committed scripts (16/16 formula-pin suite,
  2048/2048 ring-level identification entries, 112+59+52 zero-extension suite counts).

## 5. Suggested manuscript classification

**MSC 2020 (suggested; confirm against the chosen journal's submission form):**

- **94B60** — Quantum codes
- **94B05** — Block codes
- **20C30** — Representations of group algebras
- **16S34** — Group rings
- **81P70** — Quantum error correction and quantum cryptography

**Suggested subject areas (journal-form style):** algebraic coding theory; quantum
error-correcting codes; group algebras and group rings; finite fields; CSS constructions
and code distance.
