#!/usr/bin/env python3
"""Complete Q8 lifted-product dimension formula -- proof-support verification.

Supports the analytic derivation with exact mod-q computations of its
computational content (each check labeled by the task item it supports):

  [1] Invertible block decomposition of the ORIGINAL H_X, H_Z:
      S (chars + odd basis) invertible; U = D S^-1 on every row group-slot,
      V = S D^-1 on every column group-slot (D = I4 (+) T) -- the SAME pair
      for both matrices; U H V is block-diagonal across the 5 components.
      Justification (corrected Lemma 3): central-idempotent projectors
      P_e = R(e) = L(e); L(x), R(x), L(x^iota), R(x^iota) commute with every
      P_e, hence preserve every component (check A6).
  [2] Rank additivity: rank H = sum of ranks of the extracted component
      blocks (extraction from the original matrix, not from rebuilt pieces).
  [3] Separate valid row/column transformations: H_X's M2 block matches the
      proposed form after a J-twist on the u-slot; H_Z's after a J-twist on
      the w-slot; cross-application fails (no common twist required).
  [4] K = N - rank H_X - rank H_Z with N = (nA*mB + mA*nB)|G|, checked
      against an explicit nullspace computation on the ORIGINAL matrices.
  [5] CSS orthogonality H_X H_Z^T = 0 checked on the ORIGINAL matrices only;
      negative control: the rank-transforms do NOT preserve the pairing.

Analytic claims (Wedderburn, projector-commutation, Schur twists, CSS
counting) are proved in the derivation; here they are verified exactly on
test instances -- not machine-proved for all inputs.
All arithmetic exact mod q (integer; inverses via pow(a, q-2, q)).
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2_component_hx import (q8_mul, q8_conj, inv, ONE, MINUS1, I, Jg, Kg,
                             MI, MJ, MK, ELEMS, IDX, mat_L, mat_R, rho_mats,
                             chi_tab, inv_mat, build_basis, blocks_of,
                             T_matrix)
from dim_formula_q8 import build_direct, rank_modq as rank_q, check_algebra
from m2_component_hz import iota, analytic_identities

CHIS = [(1, 1), (1, -1), (-1, 1), (-1, -1)]   # order = build_basis columns


def mat_eq(A, B, q):
    return np.array_equal(np.asarray(A) % q, np.asarray(B) % q)


def chi_val(x, e, d, q):
    tab = chi_tab(e, d)
    return sum(int(x[i]) * tab[g] for i, g in enumerate(ELEMS)) % q


def rho_val(x, rhos, q):
    M = np.zeros((2, 2), dtype=np.int64)
    for i, g in enumerate(ELEMS):
        M = (M + int(x[i]) * rhos[g]) % q
    return M


# ----------------------------------------------------------------- [1] ----
def part_A(q, rhos):
    """Operator-level: S invertible; even blocks = chi scalars (all four
    operator types L, R, L^iota, R^iota); odd blocks in T-coords = claims."""
    ok = True
    S = build_basis(q, rhos)
    Sinv = inv_mat(S, q)
    T = T_matrix(q, rhos)
    Tinv = inv_mat(T, q)
    J = rhos[I]
    Jinv = inv_mat(J, q)

    # A1: S invertible (rank 8); char table rank 4; odd basis rank 4
    rS = rank_q(S, q)
    char_tab = np.zeros((8, 4), dtype=np.int64)
    for c, (e, d) in enumerate(CHIS):
        for gi, g in enumerate(ELEMS):
            char_tab[gi, c] = chi_tab(e, d)[g] % q
    odd_tab = S[:, 4:]
    ok &= (rS == 8) and (rank_q(char_tab, q) == 4) and (rank_q(odd_tab, q) == 4)
    print(f"    A1  S rank={rS} (want 8); char table rank={rank_q(char_tab,q)} "
          f"(want 4); odd basis rank={rank_q(odd_tab,q)} (want 4): "
          f"{'OK' if ok else 'FAIL'}")

    # A2: Wedderburn idempotents + rho span (from dim_formula_q8)
    okA2 = check_algebra(q, rhos)
    ok &= okA2
    print(f"    A2  Wedderburn idempotents e_chi, e_rho, rho-span M2: "
          f"{'OK' if okA2 else 'FAIL'}")

    # A3/A4: blocks of L, R, L^iota, R^iota for basis + random x
    rng = np.random.default_rng(1000 + q)
    tests = [np.eye(8, dtype=np.int64)[IDX[g]] for g in (ONE, I, Jg, Kg)] + \
            [rng.integers(0, q, size=8, dtype=np.int64) for _ in range(3)]
    okA3 = okA4 = True
    I2 = np.eye(2, dtype=np.int64)
    for x in tests:
        xt = iota(x) % q
        for (op, xx) in (("L", x), ("R", x), ("L", xt), ("R", xt)):
            M = mat_L(xx, q) if op == "L" else mat_R(xx, q)
            Mb = (Sinv @ M @ S) % q
            # parity blocks (asserted inside blocks_of too)
            if not (np.all(Mb[:4, 4:] == 0) and np.all(Mb[4:, :4] == 0)):
                okA3 = False
            # even block diagonal = chi(x) scalars (chi(x^iota)=chi(x))
            expect = np.diag([chi_val(x, e, d, q) for (e, d) in CHIS]) % q
            if not mat_eq(Mb[:4, :4], expect, q):
                okA3 = False
        # A4: odd blocks in T-coords
        _, Lodd, _, Rodd = blocks_of(x, q, S)
        _, Lodd_i, _, Rodd_i = blocks_of(xt, q, S)
        rx, rxt = rho_val(x, rhos, q), rho_val(xt, rhos, q)
        claims = [
            (T @ Lodd @ Tinv, np.kron(rx, I2)),          # L  -> rho(x) (x) I
            (T @ Rodd @ Tinv, np.kron(I2, rx.T % q)),    # R  -> I (x) rho(x)^T
            (T @ Lodd_i @ Tinv, np.kron(rxt, I2)),       # L^iota
            (T @ Rodd_i @ Tinv, np.kron(I2, rxt.T % q)), # R^iota
        ]
        for got, want in claims:
            if not mat_eq(got, want, q):
                okA4 = False
        # L(x)^T = L(x^iota) as matrices (transpose = iota on group basis)
        if not mat_eq(mat_L(x, q).T % q, mat_L(xt, q), q):
            okA4 = False
    ok &= okA3 and okA4
    print(f"    A3  even blocks = diag(chi(x)) for L,R,L^i,R^i: "
          f"{'OK' if okA3 else 'FAIL'}")
    print(f"    A4  T-transported odd blocks (4 claims) + L^T=L^iota: "
          f"{'OK' if okA4 else 'FAIL'}")
    return ok


def part_A6(q, rhos):
    """Corrected Lemma 3 support: central-idempotent projectors.
    P_e = R(e) = L(e) for central idempotent e; P_e^2 = P_e; each of the four
    entry-operator types commutes with every P_e; component dims 1,1,1,1,4."""
    inv8 = pow(8, q - 2, q)
    inv2 = pow(2, q - 2, q)
    idem = []
    for (e, d) in CHIS:
        tab = chi_tab(e, d)
        idem.append(np.array([inv8 * tab[g] % q for g in ELEMS],
                             dtype=np.int64))
    z = np.zeros(8, dtype=np.int64)
    z[IDX[MINUS1]] = 1
    one = np.zeros(8, dtype=np.int64)
    one[IDX[ONE]] = 1
    idem.append(((one - z) * inv2) % q)
    ok = True
    rng = np.random.default_rng(900 + q)
    xs = [rng.integers(0, q, size=8, dtype=np.int64) for _ in range(4)]
    for ev in idem:
        Pe = mat_R(ev, q)
        ok &= mat_eq(Pe, mat_L(ev, q), q)                # R(e) = L(e)
        ok &= mat_eq(Pe @ Pe % q, Pe, q)                 # projector
        for x in xs:
            xt = iota(x) % q
            for Tm in (mat_L(x, q), mat_R(x, q),
                       mat_L(xt, q), mat_R(xt, q)):
                ok &= mat_eq(Tm @ Pe % q, Pe @ Tm % q, q)   # commutation
    ranks = [rank_q(mat_R(ev, q), q) for ev in idem]
    ok &= ranks == [1, 1, 1, 1, 4]
    print(f"    A6  central projectors: R(e)=L(e), P^2=P, all four types "
          f"commute, component ranks {ranks}: {'OK' if ok else 'FAIL'}")
    return ok


# ------------------------------------------------------- transforms [1] ----
def make_UV(q, rhos):
    S = build_basis(q, rhos)
    T = T_matrix(q, rhos)
    D = np.zeros((8, 8), dtype=np.int64)
    D[:4, :4] = np.eye(4, dtype=np.int64)
    D[4:, 4:] = T
    Dinv = inv_mat(D, q)
    U = (D @ inv_mat(S, q)) % q      # new row coords = U old
    V = (S @ Dinv) % q               # col transform: M -> U M V
    return U, V, D


def full_row_U(mA, mB, U, q):
    """Rows indexed (i,g,mu) = (i*8+g)*mB+mu; apply U on g."""
    n = mA * 8 * mB
    M = np.zeros((n, n), dtype=np.int64)
    for i in range(mA):
        for mu in range(mB):
            for s in range(8):
                for g in range(8):
                    M[(i * 8 + s) * mB + mu, (i * 8 + g) * mB + mu] = U[s, g] % q
    return M


def full_col_V(nblks, V, q):
    """Columns indexed blk*8+g; apply V on g: M -> M V (V[g,s])."""
    N = nblks * 8
    M = np.zeros((N, N), dtype=np.int64)
    for b in range(nblks):
        for s in range(8):
            for g in range(8):
                M[b * 8 + g, b * 8 + s] = V[g, s] % q   # col s <- sum_g col g V[g,s]
    return M


def comp_idx_HX(mA, nA, mB, nB, p):
    """Row/col indices of component p of transformed H_X, in compact order."""
    N1 = nA * mB * 8
    if p <= 4:
        s = p - 1
        rows = [((i * 8 + s) * mB + mu) for i in range(mA) for mu in range(mB)]
        cols = [((j * mB + mu) * 8 + s)
                for j in range(nA) for mu in range(mB)] + \
               [N1 + ((i * nB + nu) * 8 + s)
                for i in range(mA) for nu in range(nB)]
    else:
        rows = [((i * 8 + 4 + 2 * u + w) * mB + mu)
                for i in range(mA) for u in range(2)
                for w in range(2) for mu in range(mB)]
        cols = [((j * mB + mu) * 8 + 4 + 2 * u + w)
                for j in range(nA) for u in range(2)
                for w in range(2) for mu in range(mB)] + \
               [N1 + ((i * nB + nu) * 8 + 4 + 2 * u + w)
                for i in range(mA) for u in range(2)
                for w in range(2) for nu in range(nB)]
    return rows, cols


def comp_idx_HZ(mA, nA, mB, nB, p):
    N1 = nA * mB * 8
    if p <= 4:
        s = p - 1
        rows = [((j * 8 + s) * nB + be) for j in range(nA) for be in range(nB)]
        cols = [((j * mB + mu) * 8 + s)
                for j in range(nA) for mu in range(mB)] + \
               [N1 + ((i * nB + be) * 8 + s)
                for i in range(mA) for be in range(nB)]
    else:
        rows = [((j * 8 + 4 + 2 * u + w) * nB + be)
                for j in range(nA) for u in range(2)
                for w in range(2) for be in range(nB)]
        cols = [((j * mB + mu) * 8 + 4 + 2 * u + w)
                for j in range(nA) for u in range(2)
                for w in range(2) for mu in range(mB)] + \
               [N1 + ((i * nB + be) * 8 + 4 + 2 * u + w)
                for i in range(mA) for u in range(2)
                for w in range(2) for be in range(nB)]
    return rows, cols


# ------------------------------------------------------- raw/proposed [3] --
def raw5_HX(A, B, q, rhos, S, T, Tinv):
    """M2 block of H_X in T-coords, from the ORIGINAL entries:
    term1 = transport of L(a)^T  = rho(a^iota) (x) I ;
    term2 = -transport of R(b)   = -I (x) rho(b)^T ."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    H = np.zeros((4 * mA * mB, 4 * nA * mB + 4 * mA * nB), dtype=np.int64)
    for i in range(mA):
        for j in range(nA):
            _, Lodd, _, _ = blocks_of(A[i, j], q, S)
            G = (T @ (Lodd.T % q) @ Tinv) % q
            for s in range(4):
                for sp in range(4):
                    v = int(G[s, sp]) % q
                    if v == 0:
                        continue
                    u, w = divmod(s, 2)
                    up, wp = divmod(sp, 2)
                    for mu in range(mB):
                        r = ((i * 2 + u) * 2 + w) * mB + mu
                        c = ((j * 2 + up) * 2 + wp) * mB + mu
                        H[r, c] = (H[r, c] + v) % q
    for i in range(mA):
        for mu in range(mB):
            for nu in range(nB):
                _, _, _, Rodd = blocks_of(B[mu, nu], q, S)
                G = (T @ Rodd @ Tinv) % q
                for s in range(4):
                    for sp in range(4):
                        v = (-int(G[s, sp])) % q
                        if v == 0:
                            continue
                        u, w = divmod(s, 2)
                        up, wp = divmod(sp, 2)
                        r = ((i * 2 + u) * 2 + w) * mB + mu
                        c = 4 * nA * mB + ((i * 2 + up) * 2 + wp) * nB + nu
                        H[r, c] = (H[r, c] + v) % q
    return H


def raw5_HZ(A, B, q, rhos, S, T, Tinv):
    """M2 block of H_Z in T-coords:
    term1 = transport of R(b)^T = I (x) (-J rho(b) J) ;
    term2 = transport of L(a)   = rho(a) (x) I ."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    H = np.zeros((4 * nA * nB, 4 * nA * mB + 4 * mA * nB), dtype=np.int64)
    for j in range(nA):
        for be in range(nB):
            for mu in range(mB):
                _, _, _, Rodd = blocks_of(B[mu, be], q, S)
                G = (T @ (Rodd.T % q) @ Tinv) % q
                for s in range(4):
                    for sp in range(4):
                        v = int(G[s, sp]) % q
                        if v == 0:
                            continue
                        u, w = divmod(s, 2)
                        up, wp = divmod(sp, 2)
                        r = ((j * 2 + u) * 2 + w) * nB + be
                        c = ((j * 2 + up) * 2 + wp) * mB + mu
                        H[r, c] = (H[r, c] + v) % q
    for i in range(mA):
        for j in range(nA):
            _, Lodd, _, _ = blocks_of(A[i, j], q, S)
            G = (T @ Lodd @ Tinv) % q
            for s in range(4):
                for sp in range(4):
                    v = int(G[s, sp]) % q
                    if v == 0:
                        continue
                    u, w = divmod(s, 2)
                    up, wp = divmod(sp, 2)
                    for be in range(nB):
                        r = ((j * 2 + u) * 2 + w) * nB + be
                        c = 4 * nA * mB + ((i * 2 + up) * 2 + wp) * nB + be
                        H[r, c] = (H[r, c] + v) % q
    return H


def proposed5_HX(A, B, q, rhos):
    """[A5 (x) I_{2mB}, -I_{2mA} (x) B5], A5=[rho(a)^T], B5=[rho(b)^T]."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    H = np.zeros((4 * mA * mB, 4 * nA * mB + 4 * mA * nB), dtype=np.int64)
    for i in range(mA):
        for j in range(nA):
            raT = rho_val(A[i, j], rhos, q).T % q
            for u in range(2):
                for up in range(2):
                    v = int(raT[u, up]) % q
                    if v == 0:
                        continue
                    for w in range(2):
                        for mu in range(mB):
                            r = ((i * 2 + u) * 2 + w) * mB + mu
                            c = ((j * 2 + up) * 2 + w) * mB + mu
                            H[r, c] = (H[r, c] + v) % q
    for i in range(mA):
        for mu in range(mB):
            for nu in range(nB):
                rbT = rho_val(B[mu, nu], rhos, q).T % q
                for w in range(2):
                    for wp in range(2):
                        v = (-int(rbT[w, wp])) % q
                        if v == 0:
                            continue
                        for u in range(2):
                            r = ((i * 2 + u) * 2 + w) * mB + mu
                            c = 4 * nA * mB + ((i * 2 + u) * 2 + wp) * nB + nu
                            H[r, c] = (H[r, c] + v) % q
    return H


def proposed5_HZ(A, B, q, rhos):
    """[I_{2nA} (x) Bb5, Atilde5 (x) I_{2nB}] as in the dimension formula."""
    mA, nA = A.shape[0], A.shape[1]
    mB, nB = B.shape[0], B.shape[1]
    H = np.zeros((4 * nA * nB, 4 * nA * mB + 4 * mA * nB), dtype=np.int64)
    for j in range(nA):
        for be in range(nB):
            for mu in range(mB):
                rb = rho_val(B[mu, be], rhos, q)
                for w in range(2):
                    for wp in range(2):
                        v = int(rb[w, wp]) % q
                        if v == 0:
                            continue
                        for u in range(2):
                            r = ((j * 2 + u) * 2 + w) * nB + be
                            c = ((j * 2 + u) * 2 + wp) * mB + mu
                            H[r, c] = (H[r, c] + v) % q
    for i in range(mA):
        for j in range(nA):
            ra = rho_val(A[i, j], rhos, q)
            for u in range(2):
                for up in range(2):
                    v = int(ra[u, up]) % q
                    if v == 0:
                        continue
                    for w in range(2):
                        for be in range(nB):
                            r = ((j * 2 + u) * 2 + w) * nB + be
                            c = 4 * nA * mB + ((i * 2 + up) * 2 + w) * nB + be
                            H[r, c] = (H[r, c] + v) % q
    return H


def row_slot(H, X, Y, slot, Jm, q):
    """Conjugate rows (structured (X,2,2,Y)) by J on slot u or w."""
    R, C = H.shape
    T4 = H.reshape(X, 2, 2, Y, C)
    if slot == "u":
        T4 = np.einsum("Uu,iuwyc->iUwyc", Jm, T4)
    else:
        T4 = np.einsum("Ww,iuwyc->iuWyc", Jm, T4)
    return T4.reshape(R, C) % q


def col_slot(H, X, Y, slot, Jm, q):
    """Conjugate columns (structured (X,2,2,Y)) by Jm on slot u or w."""
    R, C = H.shape
    T4 = H.reshape(R, X, 2, 2, Y)
    if slot == "u":
        T4 = np.einsum("uU,riuwy->riUwy", Jm, T4)   # new col U = sum_u old u * Jinv[u,U]
    else:
        T4 = np.einsum("wW,riuwy->riuWy", Jm, T4)
    return T4.reshape(R, C) % q


def twist5(H, layout, slot, J, Jinv, q):
    """twisted = P H P^{-1} with J on the given slot of rows and of both
    column registers. layout = (rX, rY, c1X, c1Y, c2X, c2Y, off)."""
    rX, rY, c1X, c1Y, c2X, c2Y, off = layout
    H = row_slot(H, rX, rY, slot, J, q)
    H[:, :off] = col_slot(H[:, :off], c1X, c1Y, slot, Jinv, q)
    H[:, off:] = col_slot(H[:, off:], c2X, c2Y, slot, Jinv, q)
    return H % q


# ----------------------------------------------------------------- [4] ----
def nullspace_modq(M, q):
    """Basis of {v : M v = 0} (column nullspace), exact mod q."""
    A = np.array(M, dtype=np.int64) % q
    m, n = A.shape
    r = 0
    pivots = []
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % q != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), q - 2, q)) % q
        for i in range(m):
            if i != r and A[i, c] % q != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % q
        pivots.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for f in free:
        v = np.zeros(n, dtype=np.int64)
        v[f] = 1
        for idx, p in enumerate(pivots):
            v[p] = (-A[idx, f]) % q
        basis.append(v)
    return basis, pivots


# ------------------------------------------------------------ main case ----
def run_case(q, mA, nA, mB, nB, seed):
    rhos = rho_mats(q)
    rng = np.random.default_rng(seed)
    A = rng.integers(0, q, size=(mA, nA, 8), dtype=np.int64)
    B = rng.integers(0, q, size=(mB, nB, 8), dtype=np.int64)
    N = (nA * mB + mA * nB) * 8
    label = f"q={q} A={mA}x{nA} B={mB}x{nB}"
    ok = True

    HX, HZ = build_direct(A, B, q)
    assert HX.shape == (mA * 8 * mB, N) and HZ.shape == (nA * 8 * nB, N)
    rX, rZ = rank_q(HX, q), rank_q(HZ, q)

    # ---- [1]+[2]: invertible block decomposition of the originals --------
    U, V, _ = make_UV(q, rhos)
    UF = full_row_U(mA, mB, U, q)
    UZ = full_row_U(nA, nB, U, q)
    VF = full_col_V(nA * mB + mA * nB, V, q)
    HXt = (UF @ HX % q @ VF) % q
    HZt = (UZ @ HZ % q @ VF) % q

    off_ok = True
    sumX = sumZ = 0
    EX, EZ = {}, {}
    for p in range(1, 6):
        rx_, cx_ = comp_idx_HX(mA, nA, mB, nB, p)
        rz_, cz_ = comp_idx_HZ(mA, nA, mB, nB, p)
        # off-component blocks vanish
        for q2 in range(1, 6):
            if p == q2:
                continue
            _, cx2 = comp_idx_HX(mA, nA, mB, nB, q2)
            _, cz2 = comp_idx_HZ(mA, nA, mB, nB, q2)
            if np.any(HXt[np.ix_(rx_, cx2)] % q != 0):
                off_ok = False
            if np.any(HZt[np.ix_(rz_, cz2)] % q != 0):
                off_ok = False
        EX[p] = HXt[np.ix_(rx_, cx_)]
        EZ[p] = HZt[np.ix_(rz_, cz_)]
        sumX += rank_q(EX[p], q)
        sumZ += rank_q(EZ[p], q)
    add_ok = (sumX == rX) and (sumZ == rZ)
    ok &= off_ok and add_ok
    print(f"    B1  off-component blocks of U H V vanish (H_X, H_Z): "
          f"{'OK' if off_ok else 'FAIL'}")
    print(f"    B2  sum of extracted component ranks == direct rank: "
          f"rX {sumX}=={rX}, rZ {sumZ}=={rZ}: "
          f"{'OK' if add_ok else 'FAIL'}")

    # ---- scalar components: extracted == approved formulas entrywise ----
    sc_ok = True
    for (e, d) in CHIS:
        p = CHIS.index((e, d)) + 1
        MA = np.array([[chi_val(A[i, j], e, d, q) for j in range(nA)]
                       for i in range(mA)], dtype=np.int64)
        MB = np.array([[chi_val(B[i, j], e, d, q) for j in range(nB)]
                       for i in range(mB)], dtype=np.int64)
        ImA = np.eye(mA, dtype=np.int64)
        ImB = np.eye(mB, dtype=np.int64)
        InA = np.eye(nA, dtype=np.int64)
        InB = np.eye(nB, dtype=np.int64)
        HXp = np.hstack([np.kron(MA, ImB) % q, (-np.kron(ImA, MB)) % q])
        HZp = np.hstack([np.kron(InA, MB.T % q) % q,
                         np.kron(MA.T % q, InB) % q])
        if not mat_eq(EX[p], HXp, q):
            sc_ok = False
        if not mat_eq(EZ[p], HZp, q):
            sc_ok = False
    ok &= sc_ok
    print(f"    B3  extracted scalar blocks == approved chi-formulas "
          f"(entrywise, all 4 comps, both matrices): "
          f"{'OK' if sc_ok else 'FAIL'}")

    # ---- [3]: M2 block, separate twists ---------------------------------
    S = build_basis(q, rhos)
    T = T_matrix(q, rhos)
    Tinv = inv_mat(T, q)
    J = rhos[I]
    Jinv = inv_mat(J, q)
    rawX = raw5_HX(A, B, q, rhos, S, T, Tinv)
    rawZ = raw5_HZ(A, B, q, rhos, S, T, Tinv)
    bridge_ok = mat_eq(EX[5], rawX, q) and mat_eq(EZ[5], rawZ, q)
    ok &= bridge_ok
    print(f"    C1  extracted M2 block == raw blocks built from Def 2.10 "
          f"entries (entrywise): {'OK' if bridge_ok else 'FAIL'}")

    layX = (mA, mB, nA, mB, mA, nB, 4 * nA * mB)
    layZ = (nA, nB, nA, mB, mA, nB, 4 * nA * mB)
    propX = proposed5_HX(A, B, q, rhos)
    propZ = proposed5_HZ(A, B, q, rhos)
    twX_u = twist5(rawX.copy(), layX, "u", J, Jinv, q)   # H_X: J on u-slot
    twZ_w = twist5(rawZ.copy(), layZ, "w", J, Jinv, q)   # H_Z: J on w-slot
    right_ok = mat_eq(twX_u, propX, q) and mat_eq(twZ_w, propZ, q)
    ok &= right_ok
    print(f"    C2  H_X: J-twist on u-slot == proposed; H_Z: J-twist on "
          f"w-slot == proposed (entrywise): {'OK' if right_ok else 'FAIL'}")

    twX_w = twist5(rawX.copy(), layX, "w", J, Jinv, q)
    twZ_u = twist5(rawZ.copy(), layZ, "u", J, Jinv, q)
    cross_ok = (not mat_eq(twX_w, propX, q)) and (not mat_eq(twZ_u, propZ, q))
    ok &= cross_ok
    print(f"    C3  cross-twists FAIL as expected (w-twist wrong for H_X, "
          f"u-twist wrong for H_Z): {'OK' if cross_ok else 'FAIL'}")

    rk5_ok = (rank_q(twX_u, q) == rank_q(EX[5], q) == rank_q(propX, q)) and \
             (rank_q(twZ_w, q) == rank_q(EZ[5], q) == rank_q(propZ, q))
    ok &= rk5_ok
    print(f"    C4  rank invariance under the twists: "
          f"{'OK' if rk5_ok else 'FAIL'}")

    # ---- [5]: CSS orthogonality on the ORIGINALS only --------------------
    orth = bool(np.all((HX @ HZ.T) % q == 0))
    ok &= orth
    print(f"    D1  ORIGINAL H_X H_Z^T == 0 (exact): "
          f"{'OK' if orth else 'FAIL'}")
    cross = (HXt @ HZt.T) % q
    nnz = int(np.count_nonzero(cross))
    neg_ok = nnz > 0
    ok &= neg_ok
    print(f"    D2  negative control: after the rank-transforms the pairing "
          f"has nnz={nnz} > 0: {'OK (orthogonality NOT inherited)' if neg_ok else 'FAIL'}")

    # ---- [4]: K via explicit nullspace of the ORIGINAL H_Z --------------
    basis, piv = nullspace_modq(HZ, q)
    ns_ok = all(np.all((HZ @ v) % q == 0) for v in basis) and \
            len(basis) == N - rZ
    K_ns = len(basis) - rX
    K_f = N - rX - rZ
    k_ok = ns_ok and K_ns == K_f
    ok &= k_ok
    print(f"    E1  nullspace ker H_Z: dim={len(basis)}==N-rZ={N - rZ}, "
          f"vectors verified; K = dim - rX = {K_ns} == N-rX-rZ = {K_f}: "
          f"{'OK' if k_ok else 'FAIL'}")

    print(f"  >> {label}: N={N} rX={rX} rZ={rZ} K={K_f} "
          f"{'ALL OK' if ok else '*** FAILURES ***'}")
    return ok


def main():
    all_ok = True
    print("=== [A] operator-level foundations (analytic claims, exact) ===")
    for q in (5, 13):
        rhos = rho_mats(q)
        print(f"  q={q}:")
        all_ok &= part_A(q, rhos)
        id_ok = analytic_identities(q)   # J-identities from the H_Z derivation
        all_ok &= id_ok
        print(f"    A5  J-identities rho(x^iota)=J rho(x)^T J^-1 etc.: "
              f"{'OK' if id_ok else 'FAIL'}")
        all_ok &= part_A6(q, rhos)

    print("=== [B-E] per-instance checks (originals -> components -> K) ===")
    shapes = [(1, 1, 1, 1), (2, 2, 2, 2), (1, 2, 2, 1),
              (2, 1, 1, 2), (3, 2, 2, 3)]
    for q in (5, 13):
        for idx, (mA, nA, mB, nB) in enumerate(shapes):
            all_ok &= run_case(q, mA, nA, mB, nB, seed=q * 100 + idx)

    print("=" * 60)
    print("PROOF-SUPPORT VERIFICATION:", "ALL CHECKS PASSED"
          if all_ok else "*** SOME CHECKS FAILED ***")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
