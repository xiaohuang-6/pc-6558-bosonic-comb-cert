#!/usr/bin/env python3
"""
Standalone rigorous interval-arithmetic verifier for PC-6558.

Certifies I_c(rho, G_eta) > 0 for the emergent single-mode bosonic Gaussian channel
  G_eta = A_G o L_tau,  eta = 1 - 4p/3,  tau = 2*eta^2/(1+eta),  G = (1+eta)/(2*eta)
of Ahmed et al. (arXiv:2609.39747, Theorem 6) on rank-2 mod-M Fock-comb inputs:
  rho = q0 |psi_0><psi_0| + (1 - q0) |psi_1><psi_1|,
  supp(psi_r) subset {n in [0, K] : n == a_r (mod M)},  a_0 != a_1 (mod M).

Proof components checked by this script:
  1. Factored mod-M syndrome Gram assembly S^{(t)} = X^{(t)} (X^{(t)})^T, verified
     directly against unfactored Kraus Gram matrices W W^T on small rational states.
  2. Zero-subtraction closed-form geometric-series amplifier tail bound for q > Q:
       sum_{q > Q} G_{u,q}^2 <= G_{u,Q+1}^2 / (1 - rho_u),  rho_u = ((u+Q+2)/(Q+2))*z < 1.
  3. Zero-trust Ostrowski + connected-component Gershgorin spectral certification
     on V^T Rs V, with exact midpoint matrix V verified via ||V^T V - I||_inf < 1.
  4. Outward-rounded big-integer decimal formatting (strict floor/ceil) verified
     against exact rational comparisons in FLINT arb arithmetic.

Default mode (no positional arguments) runs all built-in self-tests and certifies:
  - witness_M4_p020390.json  (M=4, U=90,  K=357, Q=220, D=340, p = 2039/10000)
  - witness_M3_p020667.json  (M=3, U=160, K=478, Q=260, D=470, p = 20667/100000)
Output is deterministic (no wall-clock timings) for byte-exact replay.
"""

import argparse
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from functools import cmp_to_key
from pathlib import Path

import flint
from flint import arb, arb_mat, ctx, fmpq


def to_arb(val):
    if isinstance(val, arb):
        return val
    if isinstance(val, fmpq):
        return arb(val)
    if isinstance(val, Fraction):
        return arb(fmpq(val.numerator, val.denominator))
    if isinstance(val, int):
        return arb(val)
    if isinstance(val, str):
        s = val.strip()
        if "/" in s:
            num, den = s.split("/", 1)
            return arb(fmpq(int(num), int(den)))
        return to_arb(Fraction(s))
    raise TypeError(f"Unsupported exact scalar type: {type(val)}")


def parse_exact_rational(val):
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, str):
        s = val.strip()
        if "/" in s:
            num, den = s.split("/", 1)
            return Fraction(int(num), int(den))
        return Fraction(s)
    raise TypeError(f"Unsupported rational encoding: {type(val)}")


def _scaled_divmod(am, e, k):
    num = am << e if e >= 0 else am
    den = 1 if e >= 0 else (1 << (-e))
    if k >= 0:
        num *= 10 ** k
    else:
        den *= 10 ** (-k)
    return divmod(num, den)


def fmt_arb_outward(a, direction, sig=16):
    """
    Exact big-integer outward-rounded scientific string for FLINT arb ball `a`.
      direction == 'floor': rational value(out) <= a.lower()
      direction == 'ceil':  rational value(out) >= a.upper()
    """
    if direction not in ("floor", "ceil"):
        raise ValueError(f"Invalid rounding direction: {direction}")
    pt = a.lower() if direction == "floor" else a.upper()
    if pt.rad() != 0:
        raise ArithmeticError(f"Expected point arb endpoint, got rad={pt.rad()}")
    if not pt.is_finite():
        raise ArithmeticError(f"Non-finite arb endpoint: {pt}")
    man, exp = pt.man_exp()
    m, e = int(man), int(exp)
    if m == 0:
        return "0"
    neg = m < 0
    am = -m if neg else m
    want_down = (direction == "floor" and not neg) or (direction == "ceil" and neg)
    log10_est = (am.bit_length() - 1 + e) * math.log10(2.0)
    k = sig - 1 - math.floor(log10_est)
    lo_t = 10 ** (sig - 1)
    hi_t = 10 ** sig
    q, r = _scaled_divmod(am, e, k)
    while q >= hi_t:
        k -= 1
        q, r = _scaled_divmod(am, e, k)
    while q < lo_t:
        k += 1
        q, r = _scaled_divmod(am, e, k)
    d = q if want_down else (q + (1 if r != 0 else 0))
    if d == hi_t:
        k -= 1
        q, r = _scaled_divmod(am, e, k)
        d = q if want_down else (q + (1 if r != 0 else 0))
    s = str(d)
    mant = f"{s[0]}.{s[1:]}" if sig > 1 else s[0]
    exp10 = -k + (sig - 1)
    out = f"{'-' if neg else ''}{mant}e{exp10:+d}"
    # Exact rational containment check against point arb endpoint
    fr = Fraction(out)
    chk_prec = max(256, abs(e) + 128, fr.numerator.bit_length() + fr.denominator.bit_length() + 64)
    with ctx.workprec(chk_prec):
        chk = arb(fmpq(fr.numerator, fr.denominator))
        if direction == "floor":
            if not (chk <= pt):
                raise ArithmeticError(f"Outward floor check failed: {out} > {pt}")
        else:
            if not (chk >= pt):
                raise ArithmeticError(f"Outward ceil check failed: {out} < {pt}")
    return out


def _eta_interval(lo, hi, ln2, inv_e, max_h):
    """Rigorous enclosure of h(x) = -x log_2(x) over x in [lo, hi] subset [0, 1]."""
    lo = max(arb(0), lo)
    hi = min(arb(1), hi)
    if lo.upper() > hi.lower():
        lo_m = max(arb(0), lo.lower())
        hi_m = min(arb(1), hi.upper())
    else:
        lo_m = lo.lower()
        hi_m = hi.upper()
    if hi_m == 0:
        return arb(0)

    def val(x):
        if x == 0:
            return arb(0)
        return -x * x.log() / ln2

    out = val(lo_m).union(val(hi_m))
    # Concave h(x) attains its unique global maximum on [0, 1] at x = 1/e.
    if lo_m.lower() <= inv_e.upper() and hi_m.upper() >= inv_e.lower():
        out = out.union(max_h)
    return out


def certify_psd_entropy(M, label, prec, eig_prec=None, threads=1):
    """
    Rigorous enclosure of S_sub(M) = -sum_k lambda_k log_2(lambda_k) for a real
    symmetric PSD interval matrix M with true trace <= 1 (so eigenvalues in [0, 1]).
    Uses Ostrowski's theorem + connected-component Gershgorin intervals on V^T Rs V.
    """
    d = M.nrows()
    if M.ncols() != d:
        raise ValueError(f"{label}: matrix must be square, got {d}x{M.ncols()}")
    if d == 0:
        return arb(0), {"dim": 0, "active": 0, "delta_upper": "0", "max_rad_upper": "0", "components": 0}
    ctx.threads = threads
    if eig_prec is None:
        eig_prec = prec

    # Remove rows/columns proved identically [0 +/- 0] (use `not (x == 0)`, NOT `x != 0`, for arb balls)
    active = [i for i in range(d) if any(not (M[i, j] == 0) for j in range(d))]
    if not active:
        return arb(0), {"dim": d, "active": 0, "delta_upper": "0", "max_rad_upper": "0", "components": 0}
    R = M if len(active) == d else arb_mat([[M[i, j] for j in active] for i in active])
    n = R.nrows()

    # Fail-closed symmetry enforcement: off-diagonal transpose entries must overlap
    with ctx.workprec(prec):
        sym = [[arb(0)] * n for _ in range(n)]
        tr = arb(0)
        for i in range(n):
            sym[i][i] = R[i, i]
            tr += R[i, i]
            for j in range(i + 1, n):
                if not R[i, j].overlaps(R[j, i]):
                    raise ArithmeticError(
                        f"{label}: asymmetric non-overlapping entries ({i},{j}): {R[i, j]} vs {R[j, i]}"
                    )
                v = R[i, j].intersection(R[j, i])
                sym[i][j] = v
                sym[j][i] = v
        if tr.lower() > 1:
            raise ArithmeticError(f"{label}: matrix trace exceeds 1: {tr}")
        if tr.upper() < 0:
            raise ArithmeticError(f"{label}: matrix trace negative: {tr}")
        Rs = arb_mat(sym)

    # Step 1: Compute approximate eigenvectors V (untrusted!) at eig_prec
    with ctx.workprec(eig_prec):
        Rs_mid = arb_mat([[Rs[i, j].mid() for j in range(n)] for i in range(n)])
        _, V_c = Rs_mid.eig(algorithm="approx", left=False, right=True)
        # Extract exact real midpoints (rad == 0)
        V = arb_mat([[V_c[i, j].real.mid() for j in range(n)] for i in range(n)])

    # Step 2: Rigorous orthogonality defect delta >= ||V^T V - I||_2 via ||.||_inf
    with ctx.workprec(prec):
        Vt = V.transpose()
        E = Vt * V - arb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
        delta = arb(0)
        for i in range(n):
            rs = sum((abs(E[i, j]).upper() for j in range(n)), arb(0))
            if rs.upper() > delta.upper():
                delta = rs.upper()
        if not (delta < 1):
            raise ArithmeticError(f"{label}: orthogonality defect delta={delta} >= 1")
        # By Ostrowski's theorem (V^T V symmetric, spec in [1-delta, 1+delta]):
        #   mu_k(Rs) in [lambda_k(V^T Rs V)/(1+delta), lambda_k(V^T Rs V)/(1-delta)].
        ost_lo = (1 / (1 + delta)).lower()
        ost_hi = (1 / (1 - delta)).upper()

        # Step 3: Rigorous congruence transform A = V^T Rs V and Gershgorin intervals
        A = Vt * Rs * V
        disks = []
        max_rad = arb(0)
        for i in range(n):
            c = A[i, i].mid()
            r = A[i, i].rad()
            for j in range(n):
                if j != i:
                    r += abs(A[i, j]).upper()
            r = r.upper()
            if r.upper() > max_rad.upper():
                max_rad = r
            lo = (c - r).lower()
            hi = (c + r).upper()
            if lo.rad() != 0 or hi.rad() != 0:
                raise ArithmeticError(f"{label}: non-point Gershgorin endpoint")
            disks.append((lo, hi))

        # Step 4: Merge overlapping intervals into connected components (strict total order on point arbs)
        def cmp_lo(a, b):
            if a[0] < b[0]:
                return -1
            if a[0] > b[0]:
                return 1
            return 0

        cmp_key = cmp_to_key(cmp_lo)
        disks.sort(key = cmp_key)
        comps = []
        cur_lo, cur_hi, cur_m = disks[0][0], disks[0][1], 1
        for lo, hi in disks[1:]:
            if not (lo > cur_hi):
                if not (hi <= cur_hi):
                    cur_hi = max(cur_hi.upper(), hi.upper())
                if not (lo >= cur_lo):
                    cur_lo = min(cur_lo.lower(), lo.lower())
                cur_m += 1
            else:
                comps.append((cur_lo, cur_hi, cur_m))
                cur_lo, cur_hi, cur_m = lo, hi, 1
        comps.append((cur_lo, cur_hi, cur_m))

        if sum(m for _, _, m in comps) != n:
            raise ArithmeticError(f"{label}: Gershgorin multiplicity mismatch")

        # Step 5: Compute S_sub(Rs) enclosure via Ostrowski + h(x) concavity
        ln2 = arb(2).log()
        inv_e = (-arb(1)).exp()
        max_h = 1 / (arb(1).exp() * ln2)
        total = arb(0)
        for lo, hi, mult in comps:
            if hi.upper() < 0:
                raise ArithmeticError(f"{label}: negative Gershgorin interval [{lo}, {hi}]")
            a_lo = max(arb(0), lo)
            a_hi = max(arb(0), hi)
            lam_lo = max(arb(0), (a_lo * ost_lo).lower())
            lam_hi = min(arb(1), (a_hi * ost_hi).upper())
            if lam_lo.upper() > 1:
                raise ArithmeticError(f"{label}: eigenvalue > 1: [{lam_lo}, {lam_hi}]")
            total += mult * _eta_interval(lam_lo, lam_hi, ln2, inv_e, max_h)

        if not total.is_finite():
            raise ArithmeticError(f"{label}: non-finite entropy")
        return total, {
            "dim": d,
            "active": n,
            "delta_upper": fmt_arb_outward(delta, "ceil", 6),
            "max_rad_upper": fmt_arb_outward(max_rad, "ceil", 6),
            "components": len(comps),
            "entropy_lo": fmt_arb_outward(total, "floor", 20),
            "entropy_hi": fmt_arb_outward(total, "ceil", 20),
        }


def assemble_factored_blocks(A, M, residues, K, Q, D, eta, prec, threads=1):
    """
    Build factored mod-M blocks RB^{(s)} (s=0..M-1) and B^{(c)} (c=0..M-1) plus
    zero-subtraction tail bounds (delta_q_upper, crop_upper, one_minus_t_upper).
    Expects caller to run inside `ctx.workprec(prec)` with `ctx.threads = threads`.
    """
    ctx.threads = threads
    e = to_arb(eta)
    tau = 2 * e * e / (1 + e)
    omt = 1 - tau
    G = (1 + e) / (2 * e)
    z = (G - 1) / G
    omz = 1 / G

    max_f = K + Q + 2
    sf = [arb(1)]
    for i in range(1, max_f + 1):
        sf.append(sf[-1] * arb(i).sqrt())
    st, so = tau.sqrt(), omt.sqrt()
    sz, sm = z.sqrt(), omz.sqrt()
    pst, pso = [arb(1)], [arb(1)]
    for i in range(1, K + 1):
        pst.append(pst[-1] * st)
        pso.append(pso[-1] * so)
    psz, psm = [arb(1)], [arb(1)]
    for i in range(1, max(Q + 1, K + 1) + 2):
        psz.append(psz[-1] * sz)
        psm.append(psm[-1] * sm)

    b_lens = [(D - 1 - c) // M + 1 if D - 1 >= c else 0 for c in range(M)]
    S_info = []
    for t in range(M):
        ls = list(range(t, K + 1, M))
        ug = [list(range((residues[r] - t) % M, K + 1, M)) for r in range(2)]
        u0 = len(ug[0])
        nu = u0 + len(ug[1])
        X_rows = [[arb(0)] * len(ls) for _ in range(nu)]
        for r in range(2):
            off = 0 if r == 0 else u0
            ar = A[r]
            for j, l in enumerate(ls):
                pl = pso[l] / sf[l]
                for i, u in enumerate(ug[r]):
                    n = u + l
                    if n in ar:
                        X_rows[off + i][j] = ar[n] * (sf[n] / sf[u] * pst[u] * pl)
        X = arb_mat(X_rows)
        S_info.append((ug, u0, X * X.transpose()))

    gain_cache = {}

    def get_g(u, q):
        key = (u, q)
        v = gain_cache.get(key)
        if v is None:
            v = (sf[u + q] / sf[u]) * psm[u + 1] * (psz[q] / sf[q])
            gain_cache[key] = v
        return v

    RB_blocks = []
    B_acc = [[[arb(0)] * b_lens[c] for _ in range(b_lens[c])] for c in range(M)]
    for s in range(M):
        o0 = b_lens[(residues[0] + s) % M]
        o1 = b_lens[(residues[1] + s) % M]
        dim = o0 + o1
        acc = [[arb(0)] * dim for _ in range(dim)]
        for t in range(M):
            ug, u0, St = S_info[t]
            qs = list(range((s + t) % M, Q + 1, M))
            nu = St.nrows()
            St_py = [[St[i, j] for j in range(nu)] for i in range(nu)]
            for q in qs:
                imap = []
                for r in range(2):
                    uo = 0 if r == 0 else u0
                    bo = 0 if r == 0 else o0
                    for i, u in enumerate(ug[r]):
                        b = u + q
                        if b >= D:
                            break
                        if St_py[uo + i][uo + i] == 0:
                            continue
                        imap.append((bo + b // M, uo + i, get_g(u, q)))
                m = len(imap)
                for ai in range(m):
                    rbi, si, gi = imap[ai]
                    row = acc[rbi]
                    srow = St_py[si]
                    for aj in range(ai, m):
                        rbj, sj, gj = imap[aj]
                        sv = srow[sj]
                        if not (sv == 0):
                            row[rbj] += sv * gi * gj
        for i in range(dim):
            for j in range(i + 1, dim):
                acc[j][i] = acc[i][j]
        RB_blocks.append(arb_mat(acc))
        for r in range(2):
            c = (residues[r] + s) % M
            bd = b_lens[c]
            bo = 0 if r == 0 else o0
            bc = B_acc[c]
            for i in range(bd):
                src = acc[bo + i]
                dst = bc[i]
                for j in range(bd):
                    dst[j] += src[bo + j]
    B_blocks = [arb_mat(B_acc[c]) for c in range(M)]

    # Rigorous zero-subtraction tail bounds
    photons = [arb(0)] * (K + 1)
    for r in range(2):
        for n, x in A[r].items():
            photons[n] += x * x
    after_loss = [arb(0)] * (K + 1)
    for n in range(K + 1):
        if photons[n] == 0:
            continue
        for l in range(n + 1):
            u = n - l
            prob = ((sf[n] / (sf[l] * sf[u])) * pst[u] * pso[l]) ** 2
            after_loss[u] += photons[n] * prob

    dq_upper = arb(0)
    crop_upper = arb(0)
    max_rho = arb(0)
    for u in range(K + 1):
        if after_loss[u] == 0:
            continue
        rho_u = arb(u + Q + 2) / arb(Q + 2) * z
        if not (rho_u < 1):
            raise ArithmeticError(f"Q={Q} too small for geometric tail at u={u}: rho_u={rho_u}")
        if rho_u.upper() > max_rho.upper():
            max_rho = rho_u.upper()
        g_next2 = ((sf[u + Q + 1] / (sf[u] * sf[Q + 1])) * psm[u + 1] * psz[Q + 1]) ** 2
        dq_upper += after_loss[u] * (g_next2 / (1 - rho_u))
        q_start = max(0, D - u)
        if q_start <= Q:
            s_crop = arb(0)
            for q in range(q_start, Q + 1):
                g2 = ((sf[u + q] / (sf[u] * sf[q])) * psm[u + 1] * psz[q]) ** 2
                s_crop += g2
            crop_upper += after_loss[u] * s_crop

    return RB_blocks, B_blocks, dq_upper, crop_upper, max_rho


def parse_witness(witness, Q=None, D=None):
    M = int(witness.get("M", 3))
    if M < 2:
        raise ValueError(f"M={M} must be >= 2")
    residues = list(witness.get("residues", [0, 1]))
    if len(residues) != 2 or (residues[0] % M) == (residues[1] % M):
        raise ValueError(f"residues={residues} must be 2 distinct classes mod {M}")
    residues = [residues[0] % M, residues[1] % M]
    p = parse_exact_rational(witness["p"])
    if not (Fraction(0) < p < Fraction(1, 4)):
        raise ValueError(f"p={p} outside (0, 1/4)")
    eta = Fraction(1) - Fraction(4, 3) * p
    q0 = parse_exact_rational(witness["q0"])
    if not (Fraction(0) <= q0 <= Fraction(1)):
        raise ValueError(f"q0={q0} outside [0, 1]")

    raw = []
    K = 0
    for r, key in enumerate(("psi0", "psi1")):
        d = {}
        for k, v in witness[key].items():
            n = int(k)
            if n < 0 or n % M != residues[r]:
                raise ValueError(f"{key} has invalid Fock index {n} for residue {residues[r]} mod {M}")
            fv = parse_exact_rational(v)
            if fv != 0:
                d[n] = fv
                if n > K:
                    K = n
        if not d:
            raise ValueError(f"{key} is identically zero")
        raw.append(d)

    if Q is None:
        Q = int(witness["Q"])
    if D is None:
        D = int(witness["D"])
    if Q < 0:
        raise ValueError(f"Q={Q} must be >= 0")
    if D < 1 or D > K + Q + 1:
        raise ValueError(f"D={D} must be in [1, K+Q+1={K+Q+1}]")
    return M, residues, p, eta, q0, raw, K, Q, D


def normalize_codewords(raw, q0):
    w_arb = [to_arb(q0), 1 - to_arb(q0)]
    A = []
    for r in range(2):
        vec = {n: to_arb(v) for n, v in raw[r].items()}
        nrm2 = sum((x * x for x in vec.values()), arb(0))
        if not (nrm2 > 0):
            raise ArithmeticError(f"psi{r} norm^2 not resolved positive")
        sc = (w_arb[r] / nrm2).sqrt()
        A.append({n: x * sc for n, x in vec.items()})
    return A


def verify_witness(witness, label="witness", Q=None, D=None, prec=320, eig_prec=None, threads=8, sha256=None):
    M, residues, p, eta, q0, raw, K, Q, D = parse_witness(witness, Q=Q, D=D)
    if eig_prec is None:
        eig_prec = prec

    old_threads = ctx.threads
    ctx.threads = threads
    try:
        with ctx.workprec(prec):
            A = normalize_codewords(raw, q0)
            RB_blocks, B_blocks, dq_upper, crop_upper, max_rho = assemble_factored_blocks(
                A, M, residues, K, Q, D, eta, prec, threads=threads
            )

            trace = sum((RB[i, i] for RB in RB_blocks for i in range(RB.nrows())), arb(0))
            if trace.lower() <= 0:
                raise ArithmeticError(f"{label}: retained trace not positive: {trace}")
            if trace.lower() > 1:
                raise ArithmeticError(f"{label}: retained trace exceeds 1: {trace}")

            one_minus_t = dq_upper + crop_upper
            one_minus_t_bound = arb(0).union(one_minus_t.upper())
            dq_bound = arb(0).union(dq_upper.upper())

            ln2 = arb(2).log()
            dq_hi = dq_bound.upper()
            if dq_hi > 1:
                raise ArithmeticError(f"{label}: delta_q upper bound exceeds 1: {dq_hi}")
            if dq_hi == 0:
                h2_dq = arb(0)
            elif dq_hi < arb(1) / 2:
                h2_dq = arb(0).union((-dq_hi * dq_hi.log() - (1 - dq_hi) * (1 - dq_hi).log()) / ln2)
            else:
                h2_dq = arb(0).union(arb(1))

            spectra = {}
            SB = arb(0)
            SRB = arb(0)
            for c, B in enumerate(B_blocks):
                H, info = certify_psd_entropy(B, f"{label}:B{c}", prec, eig_prec=eig_prec, threads=threads)
                SB += H
                spectra[f"B{c}"] = info
            for s, RB in enumerate(RB_blocks):
                H, info = certify_psd_entropy(RB, f"{label}:RB{s}", prec, eig_prec=eig_prec, threads=threads)
                SRB += H
                spectra[f"RB{s}"] = info

            Ic_ret = SB - SRB
            # Exact proved lower bound for the full untruncated channel G_eta:
            #   I_c(rho, G_eta) >= (S_sub(rho_B^{<D,<=Q}) - S_sub(rho_{RB}^{<D,<=Q})) - (1 - t) - h_2(delta_q)
            lower = Ic_ret - one_minus_t_bound - h2_dq
            # Weaker cross-check matching t * Ic_ret - (1 - t) - h_2(delta_q)
            t_safe = trace.intersection(arb(0).union(arb(1)))
            lower_weak = t_safe * Ic_ret - one_minus_t_bound - h2_dq

            # Check trace + 1-t consistency: 1 must lie inside [trace, trace + one_minus_t]
            if not (trace + one_minus_t_bound).overlaps(arb(1)):
                raise ArithmeticError(f"{label}: trace + (1-t) upper bound does not enclose 1: {trace + one_minus_t_bound}")

            res = {
                "label": label,
                "status": "positive_certified" if lower > 0 else "sign_unresolved",
                "p_exact": str(p),
                "p_decimal": fmt_arb_outward(to_arb(p), "floor", 10),
                "eta_exact": str(eta),
                "M": M,
                "residues": residues,
                "K": K,
                "U_per_codeword": [len(raw[0]), len(raw[1])],
                "Q": Q,
                "D": D,
                "prec_bits": prec,
                "eig_prec_bits": eig_prec,
                "max_rho_upper": fmt_arb_outward(max_rho, "ceil", 8),
                "Ic_ret_lo": fmt_arb_outward(Ic_ret, "floor", 20),
                "Ic_ret_hi": fmt_arb_outward(Ic_ret, "ceil", 20),
                "crop_upper": fmt_arb_outward(crop_upper, "ceil", 10),
                "delta_q_upper": fmt_arb_outward(dq_upper, "ceil", 10),
                "one_minus_t_upper": fmt_arb_outward(one_minus_t, "ceil", 10),
                "h2_dq_upper": fmt_arb_outward(h2_dq, "ceil", 10),
                "full_channel_lower_lo": fmt_arb_outward(lower, "floor", 20),
                "full_channel_lower_hi": fmt_arb_outward(lower, "ceil", 20),
                "weak_t_scaled_positive": bool(lower_weak > 0),
                "total_active_eigs": sum(v["active"] for v in spectra.values()),
                "total_components": sum(v["components"] for v in spectra.values()),
                "spectra": spectra,
            }
            if sha256 is not None:
                res["witness_sha256"] = sha256
            return res
    finally:
        ctx.threads = old_threads


def _direct_unfactored_blocks(A, M, residues, K, Q, D, eta):
    """Direct unfactored Kraus Gram assembly W W^T for independent parity testing."""
    e = to_arb(eta)
    tau = 2 * e * e / (1 + e)
    omt = 1 - tau
    G = (1 + e) / (2 * e)
    z = (G - 1) / G
    omz = 1 / G

    sf = [arb(1)]
    for i in range(1, K + Q + 2):
        sf.append(sf[-1] * arb(i).sqrt())
    b_lens = [(D - 1 - c) // M + 1 if D - 1 >= c else 0 for c in range(M)]
    full_dim = 2 * D
    cols = []
    for l in range(K + 1):
        for q in range(Q + 1):
            col = [arb(0)] * full_dim
            for r in range(2):
                for n, x in A[r].items():
                    if l > n:
                        continue
                    u = n - l
                    b = u + q
                    if b >= D:
                        continue
                    kl = (sf[n] / (sf[l] * sf[u])) * (tau ** (arb(u) / 2)) * (omt ** (arb(l) / 2))
                    aq = (sf[u + q] / (sf[u] * sf[q])) * (omz ** (arb(u + 1) / 2)) * (z ** (arb(q) / 2))
                    col[r * D + b] += x * kl * aq
            cols.append(col)
    W = arb_mat([[cols[j][i] for j in range(len(cols))] for i in range(full_dim)])
    RB_full = W * W.transpose()

    # Check exact block-diagonality of RB_full across syndromes s=(b-a_r) mod M
    RB_blocks = []
    for s in range(M):
        idx = []
        for r in range(2):
            c = (residues[r] + s) % M
            idx.extend(r * D + b for b in range(c, D, M))
        RB_blocks.append(arb_mat([[RB_full[i, j] for j in idx] for i in idx]))

    # Assert all cross-syndrome entries are identically zero
    for r1 in range(2):
        for b1 in range(D):
            s1 = (b1 - residues[r1]) % M
            for r2 in range(2):
                for b2 in range(D):
                    s2 = (b2 - residues[r2]) % M
                    if s1 != s2 and not (RB_full[r1 * D + b1, r2 * D + b2] == 0):
                        raise AssertionError(f"Nonzero cross-syndrome entry ({r1},{b1})-({r2},{b2})")

    # Build direct B_blocks = Tr_R(RB_full)
    B_blocks = []
    for c in range(M):
        bs = list(range(c, D, M))
        B_blocks.append(arb_mat([
            [RB_full[b1, b2] + RB_full[D + b1, D + b2] for b2 in bs]
            for b1 in bs
        ]))
    return RB_blocks, B_blocks


def run_self_tests():
    checks = {}
    prec = 256

    # 1. Factored mod-M Gram identity vs direct unfactored W W^T (including negative signs & non-adjacent residues)
    cases = [
        ("M3_01_signed", 3, [0, 1], Fraction(1, 10), Fraction(47, 100),
         {0: Fraction(1, 10), 3: Fraction(-2, 5), 6: Fraction(3, 7), 9: Fraction(1, 11)},
         {1: Fraction(-1, 8), 4: Fraction(3, 5), 7: Fraction(2, 9), 10: Fraction(-1, 13)}, 8, 12),
        ("M4_02_nonadj", 4, [0, 2], Fraction(1, 8), Fraction(2, 5),
         {0: Fraction(1, 5), 4: Fraction(-1, 3), 8: Fraction(2, 7), 12: Fraction(1, 9)},
         {2: Fraction(2, 5), 6: Fraction(1, 4), 10: Fraction(-1, 6)}, 7, 13),
    ]
    with ctx.workprec(prec):
        for name, M, residues, p, q0, p0, p1, Q, D in cases:
            eta = Fraction(1) - Fraction(4, 3) * p
            K = max(max(p0), max(p1))
            A = normalize_codewords([p0, p1], q0)
            RB_f, B_f, _, _, _ = assemble_factored_blocks(A, M, residues, K, Q, D, eta, prec, threads=1)
            RB_d, B_d = _direct_unfactored_blocks(A, M, residues, K, Q, D, eta)
            for s in range(M):
                assert RB_f[s].nrows() == RB_d[s].nrows()
                for i in range(RB_f[s].nrows()):
                    for j in range(RB_f[s].ncols()):
                        assert RB_f[s][i, j].overlaps(RB_d[s][i, j])
            for c in range(M):
                assert B_f[c].nrows() == B_d[c].nrows()
                for i in range(B_f[c].nrows()):
                    for j in range(B_f[c].ncols()):
                        assert B_f[c][i, j].overlaps(B_d[c][i, j])
            # Compare certified Ic_ret intervals
            ic_f = sum((certify_psd_entropy(B, f"{name}:Bf{c}", prec)[0] for c, B in enumerate(B_f)), arb(0)) - \
                   sum((certify_psd_entropy(RB, f"{name}:RBf{s}", prec)[0] for s, RB in enumerate(RB_f)), arb(0))
            ic_d = sum((certify_psd_entropy(B, f"{name}:Bd{c}", prec)[0] for c, B in enumerate(B_d)), arb(0)) - \
                   sum((certify_psd_entropy(RB, f"{name}:RBd{s}", prec)[0] for s, RB in enumerate(RB_d)), arb(0))
            assert ic_f.overlaps(ic_d)
            assert abs(ic_f - ic_d).upper() < arb("1e-50")
            checks[f"parity_{name}"] = "PASS"

    # 2. Geometric-series amplifier tail bound vs direct partial sum + normalization
    with ctx.workprec(320):
        for eta_val, u, Q in [
            (Fraction(18111, 25000), 0, 40),
            (Fraction(18111, 25000), 100, 120),
            (Fraction(18111, 25000), 478, 260),
            (Fraction(5461, 7500), 357, 220),
        ]:
            e = to_arb(eta_val)
            G = (1 + e) / (2 * e)
            z = (G - 1) / G
            omz = 1 / G
            rho_u = arb(u + Q + 2) / arb(Q + 2) * z
            assert rho_u < 1
            sf = [arb(1)]
            for i in range(1, u + Q + 85):
                sf.append(sf[-1] * arb(i).sqrt())
            def g2(q):
                return ((sf[u + q] / (sf[u] * sf[q])) ** 2) * (omz ** (u + 1)) * (z ** q)
            geom_ub = g2(Q + 1) / (1 - rho_u)
            part_tail = sum((g2(q) for q in range(Q + 1, Q + 81)), arb(0))
            head = sum((g2(q) for q in range(0, Q + 1)), arb(0))
            assert geom_ub >= part_tail
            assert (head + geom_ub).upper() >= 1
    checks["geom_tail_bound"] = "PASS"

    # 3. Fail-closed negative tests
    try:
        with ctx.workprec(256):
            A = normalize_codewords([{0: Fraction(1)}, {19: Fraction(1)}], Fraction(1, 2))
            assemble_factored_blocks(A, 3, [0, 1], 19, 0, 2, Fraction(18111, 25000), 256, threads=1)
        raise AssertionError("Expected ArithmeticError for Q=0, K=19 (rho >= 1)")
    except ArithmeticError:
        pass

    try:
        with ctx.workprec(128):
            bad = arb_mat([[arb("0.2"), arb("0.1")], [arb("0.0"), arb("0.2")]])
            certify_psd_entropy(bad, "neg_asym", 128)
        raise AssertionError("Expected ArithmeticError for non-overlapping asymmetric matrix")
    except ArithmeticError:
        pass

    try:
        with ctx.workprec(128):
            bad_tr = arb_mat([[arb("0.7"), arb(0)], [arb(0), arb("0.7")]])
            certify_psd_entropy(bad_tr, "neg_trace", 128)
        raise AssertionError("Expected ArithmeticError for trace > 1")
    except ArithmeticError:
        pass

    try:
        parse_witness({"p": "1/5", "q0": "1/2", "M": 3, "residues": [0, 1], "Q": 10, "D": 10,
                       "psi0": {"1": "1"}, "psi1": {"1": "1"}})
        raise AssertionError("Expected ValueError for invalid residue")
    except ValueError:
        pass
    checks["negative_fail_closed"] = "PASS"

    # 4. Outward-rounding formatter edge cases
    with ctx.workprec(512):
        for x in [
            arb("4.120185909358234e-52"),
            arb("1e-52"),
            -arb("1.2345678901234567e-52"),
            arb(0),
            arb("9.99999999999999999e-10"),
            arb("1.93e-91"),
        ]:
            fl = fmt_arb_outward(x, "floor", 12)
            cl = fmt_arb_outward(x, "ceil", 12)
            assert to_arb(Fraction(fl)) <= x.lower()
            assert to_arb(Fraction(cl)) >= x.upper()
    checks["outward_rounding"] = "PASS"

    # 5. Zero-straddling arb ball must NOT be pruned by active-row filter
    with ctx.workprec(128):
        strad = arb_mat([[arb(0, arb("1e-20"))]])
        h_strad, info_strad = certify_psd_entropy(strad, "strad", 128)
        assert info_strad["active"] == 1
        assert h_strad.upper() > 0
    checks["straddling_zero_ball"] = "PASS"
    return checks


def main():
    ap = argparse.ArgumentParser(description="Standalone FLINT arb verifier for PC-6558.")
    ap.add_argument("witness", nargs="?", default=None, help="Optional single witness JSON to certify")
    ap.add_argument("--Q", type=int, default=None)
    ap.add_argument("--D", type=int, default=None)
    ap.add_argument("--prec", type=int, default=None)
    ap.add_argument("--eig-prec", type=int, default=None)
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1))
    args = ap.parse_args()

    here = Path(__file__).resolve().parent
    if args.witness is not None:
        wp = Path(args.witness)
        raw_bytes = wp.read_bytes()
        sha = hashlib.sha256(raw_bytes).hexdigest()
        w = json.loads(raw_bytes.decode("utf-8"))
        prec = args.prec if args.prec is not None else 384
        eig_prec = args.eig_prec if args.eig_prec is not None else prec + 128
        res = verify_witness(w, label=wp.name, Q=args.Q, D=args.D, prec=prec, eig_prec=eig_prec,
                             threads=args.threads, sha256=sha)
        print("SUMMARY_JSON: " + json.dumps(res, sort_keys=True))
        if res["status"] != "positive_certified":
            sys.exit(2)
        return

    print(f"PC-6558 standalone FLINT arb verifier (flint {flint.__version__})")
    self_tests = run_self_tests()
    print(f"Self-tests: {json.dumps(self_tests, sort_keys=True)}", flush=True)

    specs = [
        ("witness_M4_p020390.json", 384, 512),
        ("witness_M3_p020667.json", 512, 640),
    ]
    results = []
    all_ok = True
    for fname, prec, eig_prec in specs:
        wp = here / fname
        raw_bytes = wp.read_bytes()
        sha = hashlib.sha256(raw_bytes).hexdigest()
        w = json.loads(raw_bytes.decode("utf-8"))
        res = verify_witness(w, label=fname, prec=prec, eig_prec=eig_prec, threads=args.threads, sha256=sha)
        results.append(res)
        ok = res["status"] == "positive_certified"
        all_ok = all_ok and ok
        print(
            f"[{res['status']}] {fname}: M={res['M']} K={res['K']} Q={res['Q']} D={res['D']} "
            f"p={res['p_exact']} ({res['p_decimal']}) "
            f"Ic_ret>={res['Ic_ret_lo']} "
            f"1-t<={res['one_minus_t_upper']} dq<={res['delta_q_upper']} h2(dq)<={res['h2_dq_upper']} "
            f"full_Ic>={res['full_channel_lower_lo']} "
            f"weak_ok={res['weak_t_scaled_positive']} "
            f"eigs={res['total_active_eigs']} comps={res['total_components']}",
            flush=True,
        )

    summary = {
        "pc": "PC-6558",
        "flint_version": flint.__version__,
        "self_tests": self_tests,
        "all_certified": all_ok,
        "witnesses": results,
    }
    print("SUMMARY_JSON: " + json.dumps(summary, sort_keys=True))
    if not all_ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
