#!/usr/bin/env python3
"""Task 21 -- Correct Hamming-weight convention; re-audit of Task 20.

Convention (source of truth = paper):
  Notation 3.6 (extracted_text.txt L1465-1471): "For c in [F_q[G]]^m we
  consider the block vector c := [c_1,...,c_m] in F_q^{|G|m}, where
  c_i in F_q^{|G|} contains the coefficients of c_i in F_q[G]."
  Section 2 (L62) defines Hamming distance d(v,v') for v,v' in F_q^n.
  Hence w_H(c) is the ORDINARY SCALAR HAMMING WEIGHT of the expanded
  F_q-vector -- NOT the number of nonzero group-algebra blocks.
  Task 18/20's wH() (count of nonzero (reg,a1,a2) blocks) is retained
  here as w_block() DIAGNOSTIC ONLY and must never enter Thm 3.8's
  hypothesis w_H(c) < floor(d0/|G_AB|).

Parts:
  A -- inspect T17/T20 wH; implement w_scalar; distinguishing tests.
  B -- re-audit T20's Part C counterexample (q=5, a=4+i, b=4+j).
  C -- re-audit all 21 T20 random trials under the scalar convention.
  D -- recheck |I_mu| <= w_H(c) with scalar weight (+ analytic argument).
  E -- corrected verdict table.
No manuscript, no git commits.
"""
import numpy as np
import itertools
import ast
import sys

# ---------------------------------------------------------------------------
# Execute Task 17's verified prefix (def210, build_I, blocks_of/wH,
# theorem_d0, distance_LP, F_q linear algebra, group data).
# ---------------------------------------------------------------------------
_T17 = 'verification/t17_implication_audit.py'
_lines = open(_T17).read().split('\n')
_sep = next(i for i, l in enumerate(_lines) if l.startswith('# ===') and i > 200)
NS = {}
exec('\n'.join(_lines[:_sep]), NS)
globals().update({k: v for k, v in NS.items() if not k.startswith('__')})

# T20 helpers reused verbatim (phys_cols_from_sets, find_kernel_vec,
# test_implication) -- extracted by AST so their logic is the audited one.
_t20src = open('verification/t20_repair_audit.py').read()
_tree = ast.parse(_t20src)
for _node in _tree.body:
    if isinstance(_node, ast.FunctionDef) and _node.name in (
            'phys_cols_from_sets', 'find_kernel_vec', 'test_implication'):
        exec(compile(ast.Module([_node], []), 't20', 'exec'), globals())

Z_CARD = len(Zset)          # |G_AB| = 2
L_A = L_B = 2

N_OK = 0
N_FAIL = 0
FAILED = []


def check(name, cond, detail=""):
    global N_OK, N_FAIL
    if cond:
        N_OK += 1
        print(f"  [OK ] {name}" + (f"  ({detail})" if detail else ""))
    else:
        N_FAIL += 1
        FAILED.append(name)
        print(f"  [FAIL] {name}" + (f"  ({detail})" if detail else ""))


def w_scalar(c, q):
    """ORDINARY scalar Hamming weight of the expanded F_q-vector (Notation
    3.6: c in F_q^{|G|m}).  This is w_H(c) for Thm 3.8's hypothesis."""
    return int(np.count_nonzero(np.asarray(c) % q))


def w_block(c, lab, q):
    """DIAGNOSTIC ONLY: T17/T20's wH = number of nonzero (reg,a1,a2)
    group-algebra blocks.  Never use in the theorem hypothesis."""
    return wH(c, lab, q)


def d0_components(Ablocks, Bblocks, q):
    """d(C(A)), d(C(B)), d(C(A^T)), d(C(B^T)), d0 (theorem_d0 internals,
    exposed componentwise; None = trivial code -> distance infinity)."""
    def expand(blocks, transpose=False):
        m = blocks.shape[0]
        M = np.zeros((8 * m, 8 * m), dtype=np.int64)
        for i in range(m):
            for j in range(m):
                blk = blocks[j, i] if transpose else blocks[i, j]
                M[8 * i:8 * i + 8, 8 * j:8 * j + 8] = Lreg(blk, q)
        return M

    def dmin(M):
        n = M.shape[1]
        for w in range(1, n + 1):
            for S in itertools.combinations(range(n), w):
                if rank_f(M[:, list(S)], q) < w:
                    return w
        return None

    dA = dmin(expand(Ablocks))
    dAT = dmin(expand(Ablocks, True))
    dB = dmin(expand(Bblocks))
    dBT = dmin(expand(Bblocks, True))
    ds = [d for d in (dA, dB, dAT, dBT) if d is not None]
    return dA, dB, dAT, dBT, (min(ds) if ds else None)


# ---------------------------------------------------------------------------
# PART A -- inspect the existing wH; implement scalar weight
# ---------------------------------------------------------------------------
print("=" * 72)
print("PART A -- weight convention: inspection and implementation")
print("=" * 72)

# 1. exactly how wH is currently calculated (T17 source)
_wH_lines = []
_cap = False
for _l in _lines:
    if _l.startswith('def blocks_of'):
        _cap = True
    if _cap:
        _wH_lines.append(_l)
    if _cap and _l.startswith('def wH'):
        _wH_next = True
    if _cap and 'return len(blocks_of(c, lab, q))' in _l:
        break
print("  T17 implementation under audit:")
for _l in _wH_lines:
    print("    | " + _l)
print("  -> wH(c) = number of nonzero keys (reg, a1, a2) of blocks_of:")
print("     each key collects ALL |G| coefficients of the columns sharing")
print("     (reg, a1, a2); one nonzero scalar entry makes the block count.")
print("  Notation 3.6 (paper L1465-71): c = [c_1,...,c_m] in F_q^{|G|m};")
print("  Section 2 (L62): Hamming distance on F_q^n  =>  w_H = SCALAR.")

# 2. T20 used this block weight in the theorem's regime check
_t20_used_block = ('w = wH(c, labCc, q)' in _t20src and
                   'w < d0_thm // Z_CARD' in _t20src)
check("A: source inspection: T20's regime check used block-weight wH "
      "(convention error identified)", _t20_used_block)

# 3. distinguishing tests -- need a lab; trivial instance
_ones = np.ones((1, 1, 8), dtype=np.int64)
_, _, lab0, _ = def210(_ones, _ones, 5)
Acols0 = [p for p, L in enumerate(lab0) if L[0] == 0]
Bcols0 = [p for p, L in enumerate(lab0) if L[0] == 1]

v = np.zeros(16, dtype=np.int64)
v[3] = 2
check("A: w_scalar is the count of nonzero entries of the expanded vector",
      w_scalar(v, 5) == 1 == int(np.count_nonzero(v % 5)))

vA = np.zeros(16, dtype=np.int64)
vA[Acols0] = 1                      # one full |G|-block, all 8 nonzero
check("A: full block: w_block = 1 but w_scalar = 8 (conventions differ)",
      w_block(vA, lab0, 5) == 1 and w_scalar(vA, 5) == 8,
      f"w_block={w_block(vA, lab0, 5)}, w_scalar={w_scalar(vA, 5)}")

v2 = np.zeros(16, dtype=np.int64)
v2[Acols0[2]] = 3
v2[Bcols0[5]] = 4
check("A: one nonzero per block: w_block = w_scalar = 2 (equal case)",
      w_block(v2, lab0, 5) == 2 and w_scalar(v2, 5) == 2)

_rng = np.random.default_rng(2101)
_ge_ok = True
for _ in range(50):
    q_ = int(_rng.choice([5, 7]))
    vr = _rng.integers(0, q_, size=16).astype(np.int64)
    if w_scalar(vr, q_) < w_block(vr, lab0, q_):
        _ge_ok = False
check("A: w_scalar >= w_block always (each nonzero block has >= 1 "
      "nonzero scalar entry)", _ge_ok)

# ---------------------------------------------------------------------------
# The T20 Part C instance data (built once, used in A/B/C/D)
# ---------------------------------------------------------------------------
q = 5
avec = np.zeros(8, dtype=np.int64)
avec[IDX[(0, 0)]] = 4          # a = 4 + i  in F_q[G_A]
avec[IDX[(1, 0)]] = 1
bvec = np.zeros(8, dtype=np.int64)
bvec[IDX[(0, 0)]] = 4          # b = 4 + j  in F_q[G_B]
bvec[IDX[(0, 1)]] = 1
HXc, HZc, labCc, _ = def210(avec.reshape(1, 1, 8), bvec.reshape(1, 1, 8), q)
u_idx = [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]  # 1,i,i^2,i^3
c = np.zeros(HXc.shape[1], dtype=np.int64)
for gi in u_idx:
    for p, L in enumerate(labCc):
        if L == (0, 0, 0, gi):
            c[p] = 1

check("A: T20's Part C vector distinguishes the conventions: w_block = 1, "
      "w_scalar = 4",
      w_block(c, labCc, q) == 1 and w_scalar(c, q) == 4,
      f"w_block={w_block(c, labCc, q)}, w_scalar={w_scalar(c, q)}")

# ---------------------------------------------------------------------------
# PART B -- re-audit the claimed counterexample
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART B -- re-audit of the T20 counterexample (q=5, a=4+i, b=4+j)")
print("=" * 72)

dA, dB, dAT, dBT, d0_thm = d0_components(avec.reshape(1, 1, 8),
                                         bvec.reshape(1, 1, 8), q)
print(f"  d(C(A)) = {dA}, d(C(B)) = {dB}, d(C(A^T)) = {dAT}, "
      f"d(C(B^T)) = {dBT}  (None = trivial code = distance infinity)")
print(f"  d0 = min of the four = {d0_thm}; floor(d0/|G_AB|) = "
      f"{d0_thm // Z_CARD if d0_thm else None}")
check("B: d0 = 4 (both factor codes and both transposes have distance 4)",
      d0_thm == 4 and dA == 4 and dB == 4 and dAT == 4 and dBT == 4,
      f"({dA},{dB},{dAT},{dBT})")

HXc_c = (HXc @ c) % q
check("B: H_X c = 0 (exact) -- kernel-vector claim intact",
      not HXc_c.any(), f"nonzero rows={int(np.sum(HXc_c != 0))}")

w_s = w_scalar(c, q)
w_b = w_block(c, labCc, q)
print(f"  scalar w_H(c) = {w_s}; block-support weight = {w_b}")
check("B: scalar w_H(c) = 4 (u = 1+i+i^2+i^3 has 4 nonzero coefficients)",
      w_s == 4, f"w_scalar={w_s}")
check("B: block-support weight = 1 (diagnostic; NOT the theorem's w_H)",
      w_b == 1, f"w_block={w_b}")

IA_c, IB_c, I_c = build_I(c, labCc, 1, 1, q)
print(f"  exact selected sets: I_A = {IA_c}, I_B = {IB_c}, "
      f"physical |I| = {len(I_c)}")
check("B: exact I_A = [(0,0),(0,1)], I_B = [] (one-sided, as in T20)",
      IA_c == [(0, 0), (0, 1)] and IB_c == [])

floor_half = d0_thm // Z_CARD
hyp = w_s < floor_half
print(f"  theorem hypothesis: w_H(c) < floor(d0/|G_AB|)  ->  "
      f"{w_s} < {floor_half}  =  {hyp}")
check("B: the claimed counterexample does NOT satisfy the theorem's "
      "weight hypothesis under the scalar convention (4 < 2 is false)",
      (not hyp), f"w_scalar={w_s}, floor(d0/2)={floor_half}")
check("B: under the (incorrect) block convention the premise looked live "
      "1 < 2 -- this is exactly T20's convention error",
      w_b < floor_half, f"w_block={w_b} < {floor_half}")

ineq_holds = (len(IA_c) <= w_s) and (len(IB_c) <= w_s)
check("B: with scalar weight the claimed inequality violation vanishes: "
      "|I_A| = 2 <= 4 = w_H(c)",
      ineq_holds, f"|I_A|={len(IA_c)}, |I_B|={len(IB_c)}, w_scalar={w_s}")

prem_c, concl_c, zext_c = test_implication(HXc, HZc, c, IA_c, IB_c,
                                            labCc, q, "Part C c")
check("B: T20's claimed failure for the Part C c reproduces exactly "
      "(premise true, conclusion false, zero-extension false)",
      prem_c and (not concl_c) and (not zext_c),
      f"prem={prem_c}, concl={concl_c}, zext={zext_c}")
check("B: ...but it is OUT-OF-REGIME under the scalar convention, so it "
      "may NOT be used to challenge a proof step",
      (not hyp) and (not concl_c),
      f"w_scalar={w_s} !< floor(d0/2)={floor_half}")

D_c = distance_LP(HXc, HZc, q, max_w=4)
print(f"  D(LP) on this instance (weight search, max 4) = {D_c}; "
      f"theorem bound floor(d0/2) = {floor_half} -> "
      f"statement unrefuted here" if (D_c is None or D_c >= floor_half)
      else "  STATEMENT CANDIDATE")

# ---------------------------------------------------------------------------
# PART C -- re-audit of all 21 T20 random trials
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART C -- all 21 T20 random trials under the scalar convention")
print("=" * 72)

rng = np.random.default_rng(2030)      # exact T20 seed/loop
trial_records = []
n_both = n_one = 0
prem_all = True
fail_trials = []
d0_none_trials = []
d0none_lp = {}
for trial in range(24):
    a_r = np.zeros(8, dtype=np.int64)
    b_r = np.zeros(8, dtype=np.int64)
    for k in [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]:
        a_r[k] = int(rng.integers(0, q))
    for k in [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]:
        b_r[k] = int(rng.integers(0, q))
    if not any(a_r[k] for k in [IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]) or \
       not any(b_r[k] for k in [IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]):
        continue
    HXr, HZr, labr, _ = def210(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q)
    c_r = find_kernel_vec(HXr, q, max_w=4, need_both_sides=True, lab=labr)
    tag = "both"
    if c_r is None:
        c_r = find_kernel_vec(HXr, q, max_w=4, need_both_sides=False,
                              lab=labr)
        tag = "one-sided"
    if c_r is None:
        continue
    if tag == "both":
        n_both += 1
    else:
        n_one += 1
    w_s_r = w_scalar(c_r, q)
    w_b_r = w_block(c_r, labr, q)
    d0_r = theorem_d0(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q)
    floor_r = (d0_r // Z_CARD) if d0_r is not None else None
    # d0 = infinity (all four factor codes trivial): every finite w satisfies
    # w < floor(d0/2) = infinity, so the proof's premise is vacuously true.
    regime = True if d0_r is None else (w_s_r < floor_r)
    IAr, IBr, _Iphys = build_I(c_r, labr, 1, 1, q)
    prem, concl, zext = test_implication(HXr, HZr, c_r, IAr, IBr, labr, q,
                                         f"trial {trial} ({tag})")
    if not prem:
        prem_all = False
    if not concl:
        fail_trials.append(trial)
    if d0_r is None:
        d0_none_trials.append(trial)
        lp_dim = len(nullspace_f(HXr, q)) - rank_f(HZr, q)
        d0none_lp[trial] = lp_dim
        if lp_dim > 0:
            D_r = distance_LP(HXr, HZr, q, max_w=6)
            stmt = (f"STATEMENT PROBE: LP dim = {lp_dim}, D = {D_r} "
                    f"(theorem would claim D >= infinity)")
        else:
            stmt = (f"LP dim = 0 -> no logicals, D = infinity; theorem "
                    f"statement consistent")
        print(f"    trial {trial}: d0 = None (all four factor codes "
              f"trivial): {stmt}")
    print(f"    trial {trial} ({tag}): w_scalar={w_s_r}, w_block={w_b_r}, "
          f"d0={d0_r}, floor(d0/2)={floor_r}, regime={regime}, "
          f"concl={concl}, zero-ext={zext}")
    trial_records.append(dict(trial=trial, tag=tag, w_s=w_s_r, w_b=w_b_r,
                              d0=d0_r, floor=floor_r, regime=regime,
                              prem=prem, concl=concl, zext=zext,
                              IA=IAr, IB=IBr))

n = len(trial_records)
inregime_fail = [r for r in trial_records
                 if (not r["concl"]) and r["regime"]]
outregime_fail = [r for r in trial_records
                  if (not r["concl"]) and not r["regime"]]
n_regime = sum(1 for r in trial_records if r["regime"])
print(f"  population: {n} trials (both={n_both}, one-sided={n_one}); "
      f"satisfying the weight premise: {n_regime}/{n}")
print(f"  conclusion failures reproduced: {sorted(fail_trials)}")
print(f"  -> IN-regime conclusion failures: {len(inregime_fail)} "
      f"(trials {[r['trial'] for r in inregime_fail]})")
print(f"  -> OUT-of-regime conclusion failures: {len(outregime_fail)} "
      f"(trials {[r['trial'] for r in outregime_fail]})")
print(f"  trials with d0 = None (premise vacuously true): {d0_none_trials}")

check("C: trial population replicated exactly (21 trials: 12 both, "
      "9 one-sided)", n == 21 and n_both == 12 and n_one == 9,
      f"n={n}, both={n_both}, one={n_one}")
check("C: premise c[I] in ker HX[:,I] holds on all 21 trials "
      "(supp subset I)", prem_all)
check("C: T20's eight conclusion failures reproduce exactly",
      sorted(fail_trials) == [7, 8, 10, 11, 14, 15, 19, 23],
      f"{sorted(fail_trials)}")
check("C: ALL eight conclusion failures are OUT-OF-REGIME "
      "(w_scalar >= floor(d0/2)); none may challenge the proof step",
      len(inregime_fail) == 0 and len(outregime_fail) == 8,
      f"in-regime={len(inregime_fail)}, out={len(outregime_fail)}")
check("C: the single weight-premise-satisfying trial (trial 5, "
      "d0 = infinity) has conclusion TRUE and zero-extension TRUE",
      [r['trial'] for r in trial_records if r['regime']] == [5] and
      [r['concl'] for r in trial_records if r['regime']] == [True] and
      [r['zext'] for r in trial_records if r['regime']] == [True],
      f"regime trials={[r['trial'] for r in trial_records if r['regime']]}")
check("C: trial 5 has LP dim 0 (D = infinity) -- theorem statement "
      "consistent on the only in-regime instance",
      d0none_lp.get(5) == 0, f"lp_dim={d0none_lp}")
check("C: every tested nonzero kernel vector has w_scalar >= 2 (weight-1 "
      "kernel vectors impossible: HX has no zero columns), so for "
      "d0 <= 4 the premise w < floor(d0/2) is vacuous",
      min(r['w_s'] for r in trial_records) >= 2,
      f"min w_scalar={min(r['w_s'] for r in trial_records)}")

# ---------------------------------------------------------------------------
# PART D -- column-count inequality with SCALAR weight
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART D -- |I_mu| <= w_H(c) with scalar Hamming weight")
print("=" * 72)

viol = []
# 1. the Part C instance
if len(IA_c) > w_s or len(IB_c) > w_s:
    viol.append(("partC", len(IA_c), len(IB_c), w_s))
# 2. all 21 trials
for r in trial_records:
    if len(r["IA"]) > r["w_s"] or len(r["IB"]) > r["w_s"]:
        viol.append((f"trial{r['trial']}", len(r["IA"]), len(r["IB"]),
                     r["w_s"]))
# 3. fresh random population (exact T20 seed-2021 loop, scalar + block)
rng2 = np.random.default_rng(2021)
tested2 = 0
block_fail = 0
scalar_fail = 0
for _ in range(40):
    q_ = 5
    a_r = np.zeros(8, dtype=np.int64)
    b_r = np.zeros(8, dtype=np.int64)
    for k in [IDX[(0, 0)], IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]:
        a_r[k] = int(rng2.integers(0, q_))
    for k in [IDX[(0, 0)], IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]:
        b_r[k] = int(rng2.integers(0, q_))
    if not any(a_r[k] for k in [IDX[(1, 0)], IDX[(2, 0)], IDX[(3, 0)]]) or \
       not any(b_r[k] for k in [IDX[(2, 0)], IDX[(0, 1)], IDX[(2, 1)]]):
        continue
    HXr, _, labr, _ = def210(a_r.reshape(1, 1, 8), b_r.reshape(1, 1, 8), q_)
    c_r = None
    for wtest in (1, 2, 3):
        found = False
        for S in itertools.combinations(range(HXr.shape[1]), wtest):
            if rank_f(HXr[:, list(S)], q_) < wtest:
                v_ = nullspace_f(HXr[:, list(S)], q_)
                if v_:
                    c_r = np.zeros(HXr.shape[1], dtype=np.int64)
                    c_r[list(S)] = np.array(v_[0], dtype=np.int64) % q_
                    found = True
                    break
        if found:
            break
    if c_r is None:
        continue
    IAr, IBr, _ = build_I(c_r, labr, 1, 1, q_)
    tested2 += 1
    if len(IAr) > w_scalar(c_r, q_) or len(IBr) > w_scalar(c_r, q_):
        scalar_fail += 1
    if len(IAr) > wH(c_r, labr, q_) or len(IBr) > wH(c_r, labr, q_):
        block_fail += 1

print(f"  populations tested: Part C instance + {n} T20 trials + "
      f"{tested2} fresh random kernel vectors")
print(f"  scalar-weight violations of |I_mu| <= w_H(c): "
      f"{len(viol)} (instance/trial) + {scalar_fail}/{tested2} (fresh)")
print(f"  block-weight violations on the SAME fresh population: "
      f"{block_fail}/{tested2}  (T20 measured 3/11 -- reproduced)")
print("  analytic argument: I_mu (paper: 'columns of sharpA/B# incident to")
print("  nonzero elements of c') is the image of supp(c) under the map")
print("  p |-> (slot, coset(p)); distinct I_mu elements have disjoint")
print("  preimages, hence |I_mu| <= |supp(c)| = w_scalar(c).")
check("D: |I_mu| <= w_H(c) (SCALAR) holds on every tested vector "
      "(0 violations)", not viol and scalar_fail == 0,
      f"viol={viol}, fresh={scalar_fail}/{tested2}")
check("D: T20's block-weight violations reproduce on the fresh population "
      "(convention demonstrably matters)", block_fail == 3,
      f"block_fail={block_fail}, tested={tested2}")

# ---------------------------------------------------------------------------
# PART E -- corrected verdict table (classification printed above)
# ---------------------------------------------------------------------------
print("\n" + "=" * 72)
print("PART E -- corrected verdicts")
print("=" * 72)
print(f"""
E1. Physical restriction H_X[:,I], H_Z[:,I] from Def 2.10 (T20 Part A):
    PROVED ANALYTICALLY + finite (m=1,2; 0 entrywise diffs).  Weight-
    convention independent -- UNCHANGED.

E2. Reduced-HZ identification (T20 Part A candidates): the paper's
    printed HZ[I] is NOT the physical restriction (structural, finite:
    0 rows one-sided / rowspace differs) -> the bridge as printed is
    DISPROVED as a matrix identity (not a weight-regime claim);
    an identification exists via the Z-contraction (R3).  UNCHANGED.

E3. Rectangular Lemma 3.7 (T20 Part B): COMPUTATIONALLY SUPPORTED ONLY
    in the well-formed (full-I) regime + analytic sketch; printed
    application CSS-ill-typed for partial/one-sided I.  UNCHANGED
    (no weight convention involved).

E4. Column-count inequality |I_mu| <= w_H(c) with the CORRECT scalar
    convention: PROVED ANALYTICALLY (injection I_mu -> supp(c), above)
    and 0 violations on all {n + tested2 + 1} tested vectors.  T20's
    "DISPROVED by in-regime counterexample" is RETRACTED: it used
    block-weight wH in the theorem hypothesis (source-checked, Part A),
    and the example is OUT of regime under the scalar convention
    (w_scalar = 4 is not < floor(d0/2) = 2) while the inequality itself
    holds (|I_A| = 2 <= 4).

E5. Implication c[I] in ker HX[:,I] => c[I] in rowspace HZ[:,I] and the
    paper's zero-extension step: T20 claimed DISPROVED "in-regime".
    Corrected: of the {n} trials only {n_regime} satisfies the scalar
    weight premise (trial 5, d0 = infinity, premise vacuously true) and
    its conclusion AND zero-extension both HOLD; all
    {len(outregime_fail)} conclusion failures
    {sorted([r['trial'] for r in outregime_fail])} are OUT-OF-REGIME
    (w_scalar >= floor(d0/2)), as is the Part B instance (4 !< 2).
    => UNRESOLVED: no in-regime counterexample exists; T20's in-regime
    disproof is RETRACTED.  (Not proved either: the zero-extension step
    still lacks justification in the paper's text -- E2 gap.)

E6. Q8 distance bound D >= floor(d0/|G_AB|): UNRESOLVED.  No valid
    low-weight (in-regime) counterexample to the statement exists
    (T20's candidates fail the scalar weight premise); the proof chain
    retains the E2 identification gap, the E3 ill-typed application, and
    E5's status above.  No theorem-level bound claimed.
""")

print("=" * 72)
print(f"=== SUMMARY: {N_OK} OK, {N_FAIL} FAIL ===")
if FAILED:
    for f in FAILED:
        print(f"  failed: {f}")
print("T21 DONE")
sys.exit(1 if N_FAIL else 0)
