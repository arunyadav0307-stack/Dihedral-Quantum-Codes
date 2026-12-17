# Cover Letter and Declarations

**Manuscript title:** Lifted-product quantum codes over dihedral group algebras:
Identification of the reduced pair and the status of the distance bound

**Journal:** selected under the author's non-Q1 rule — **Advances in Mathematics of
Communications (AIMS), Scopus/SCImago Q2** (rationale and quartile record in
`AUTHOR_FINAL_DECISION_SHEET.md`, Decision 4). This file remains the journal-neutral
backup; the addressed version is `COVER_LETTER_AIMS.md`.

---

## Cover letter

Dear Editor,

I am pleased to submit my manuscript entitled *"Lifted-product quantum codes over
dihedral group algebras: Identification of the reduced pair and the status of the
distance bound"* for consideration as an original research article in your journal.

The paper studies lifted-product quantum codes built from two subgroups of the dihedral
group and completes — honestly and with all conventions pinned — the distance claim
D ≥ ⌊d₀/|G_AB|⌋ attached to this family. The contributions are:

1. an **identification theorem** proving that the reduced pair of G_AB-matrices used in
   the distance proof equals the physical parity-check blocks of the code entrywise under
   an explicit coordinate bijection, with three corrections to the original write-up;
2. a **column-independence lemma** that establishes the zero-dimension gate once the four
   codes of d₀ are defined explicitly as kernel codes of the parity-check blocks;
3. the **first proof of the distance bound in the case m_A = m_B = 1** with indices
   [G_A : G_AB], [G_B : G_AB] ≤ 2, via a rank-equality lemma; and
4. a **conditional general theorem** showing that, for arbitrary block sizes, the bound
   follows from one explicit hypothesis (G2), which is isolated precisely and which remains
   open; the final zero-extension step of the printed proof is shown, with explicit
   counterexamples, to be false as written.

The distinction between what is proved, what is conditional, and what is open is stated
explicitly in the abstract, a status table, and the conclusion; every computational claim
is backed by deterministic, exactly reproducible scripts.

The manuscript is original, has not been published previously, and is not under
consideration elsewhere. I suggest the classification codes listed in the submission
package (MSC 2020: 94B60, 94B05, 20C30, 16S34, 81P70) and the keywords "quantum
error-correcting codes; lifted-product codes; group algebra codes; dihedral group; CSS
codes; distance bounds; quaternion group".

Thank you for your consideration.

Sincerely,

Arun Kumar Yadav
School of Basic and Applied Sciences, K.R. Mangalam University, Gurugram, Haryana, India
E-mail: arunyadav0307@gmail.com

---

## Declarations

### Author contributions

**Approved statement (used exactly as provided by the author):**

> *CRediT authorship contribution statement:*
> **Arun Kumar Yadav: Conceptualization, Methodology, Formal Analysis, Investigation,
> Validation, Writing – Original Draft, Writing – Review & Editing.**

### Competing interests (conflict of interest)

> The author declares no conflict of interest.

(Provided declaration — finalize as is.)

### Funding

> This research received no external funding.

(Provided declaration — finalize as is.)

### Data and code availability

> All computational results reported in this manuscript are produced by deterministic,
> exact (no randomness in final numbers) Python scripts and audit reports that are
> committed to the project repository alongside the manuscript
> (`verification/` and root-level `T2x`/`T30` reports; entry points include
> `t19_identification_audit.py`, `t30_partf_formula_pin.py`, `t27_zero_extension_proof.py`,
> and the T24–T30 report series). All research code and supplementary materials are
> available in the public repository
> **https://github.com/arunyadav0307-stack/Dihedral-Quantum-Codes** (visibility verified
> via the GitHub API). *Author decision: materials remain on GitHub only; no archival
> DOI is created or claimed.*

### Additional note for the editors (optional, may be moved to the cover letter)

The manuscript analyzes and completes a distance claim made in an accompanying
manuscript, referred to throughout as "the accompanying manuscript". The author has
approved the following citation, which is now implemented in the manuscript's
bibliography (`\bibitem{WillBorHorIsl25}`, cited at first use in the introduction):

> N. Willenborg, M. Borello, A.-L. Horlemann, and H. Islam, *Dihedral quantum codes*,
> Journal of Algebra and Its Applications **24** (2025), no. 13–14, 2541028,
> DOI 10.1142/S0219498825410282; arXiv:2310.15092 [quant-ph].
