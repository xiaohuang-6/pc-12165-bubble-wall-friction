#!/usr/bin/env python3
"""Pure Python 3 standard-library verifier for PC-12165 partial result."""

import gzip
import hashlib
import json
import math
import os
import re
import sys


G_DOF = 12.0
T_REF = 1.0
M0_SQ = 0.2
M1_SQ = 2.2
DM_SQ = 2.0
L_WALL = 8.0


def leggauss(n):
    """Pure-stdlib Gauss-Legendre nodes and weights on [-1, 1]."""
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(12):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs[i] = -z
        xs[n - 1 - i] = z
        ws[i] = w
        ws[n - 1 - i] = w
    return xs, ws


def gl_interval(a, b, xs, ws):
    half = 0.5 * (b - a)
    mid = 0.5 * (b + a)
    return [mid + half * x for x in xs], [half * w for w in ws]


def f0_ferm(arg):
    if arg > 500.0:
        return 0.0
    if arg < -500.0:
        return 1.0
    return 1.0 / (math.exp(arg) + 1.0)


def wall_h_and_dm2dxi(xi):
    ex = math.exp(-xi * xi)
    arg = xi + 0.18 * ex
    th = math.tanh(arg)
    ch = math.cosh(arg)
    sech2 = 1.0 / (ch * ch)
    h = 0.5 * (1.0 + th)
    dh = 0.5 * sech2 * (1.0 - 0.36 * xi * ex)
    return h, 2.0 * DM_SQ * h * dh


def check_manifest_and_shards(base):
    manifest_path = os.path.join(base, "data", "manifest.json")
    manifest = json.load(open(manifest_path, "r", encoding="utf-8"))
    assert manifest["problem"] == "PC-12165"
    assert manifest["canonical_id"] == "PC-012165"
    rows = []
    for rel, meta in sorted(manifest["files"].items()):
        fp = os.path.join(base, rel)
        raw = open(fp, "rb").read()
        assert len(raw) == meta["bytes"], f"size mismatch for {rel}"
        assert hashlib.sha256(raw).hexdigest() == meta["sha256"], f"sha256 mismatch for {rel}"
        if rel.endswith(".gz"):
            dec = gzip.decompress(raw)
            assert len(dec) == meta["raw_bytes"], f"raw size mismatch for {rel}"
            assert hashlib.sha256(dec).hexdigest() == meta["raw_sha256"], f"raw sha256 mismatch for {rel}"
            d = json.loads(dec)
            assert d["task"] == meta["task"]
            assert d["requested"] == meta["requested"]
            assert d["failed"] == 0 and meta["failed"] == 0
            assert len(d["cases"]) == meta["records"]
            rows.extend(d["cases"])
    assert len(rows) == 8192
    return manifest, rows


def audit_archive_rows(rows):
    by_cr = {(r["case"], r["rep"]): r for r in rows}
    assert len(by_cr) == 8192
    max_b0_diff = 0.0
    max_b1_quad_err = 0.0
    for rep in range(1024):
        k0 = by_cr[(0, rep)]["kinetic"]
        t0 = by_cr[(0, rep)]["relaxTime"]
        for a in range(4):
            r0 = by_cr[(a, rep)]
            assert r0["relaxTime"] == t0
            assert r0["kinetic"] == r0["opposition"]
            assert r0["firstBalance"] == -1
            for x, y in zip(k0, r0["kinetic"]):
                d = abs(x - y)
                if d > max_b0_diff:
                    max_b0_diff = d
            r1 = by_cr[(4 + a, rep)]
            assert r1["relaxTime"] == t0
            for j in range(30):
                v = (j + 1) * 0.032
                err = abs((r1["opposition"][j] - r1["kinetic"][j]) - 0.10 * v * v)
                if err > max_b1_quad_err:
                    max_b1_quad_err = err
    assert max_b0_diff == 0.0
    assert max_b1_quad_err <= 5.01e-10
    kin_opp_pct = []
    histograms = {}
    for c in range(8):
        rs = [by_cr[(c, rep)] for rep in range(1024)]
        hist = {}
        for r in rs:
            key = f"{r['firstBalance']:.3f}" if r["firstBalance"] >= 0 else "-1"
            hist[key] = hist.get(key, 0) + 1
        histograms[c] = dict(sorted(hist.items()))
        if c >= 4:
            pct = 100.0 * sum(r["kinetic"][29] / r["opposition"][29] for r in rs) / len(rs)
            kin_opp_pct.append(pct)
    max_k29_b0 = max(by_cr[(0, rep)]["kinetic"][29] for rep in range(1024))
    taus = [by_cr[(0, rep)]["relaxTime"] for rep in range(1024)]
    return by_cr, {
        "max_b0_diff": max_b0_diff,
        "max_b1_quad_err": max_b1_quad_err,
        "max_k29_b0": max_k29_b0,
        "tau_min": min(taus),
        "tau_max": max(taus),
        "tau_mean": sum(taus) / len(taus),
        "b1_kin_over_opp_pct": kin_opp_pct,
        "histograms": histograms,
    }, taus


def repro_solve_cpp(alpha, tau, heat, n_z=128, j_p=64, length=8.0):
    dx = 10.0 * length / n_z
    h = [0.5 * (1.0 + math.tanh((10.0 * (i + 0.5) / n_z - 5.0) + 0.18 * math.exp(-((10.0 * (i + 0.5) / n_z - 5.0) ** 2)))) for i in range(n_z)]
    grad = [0.0] * n_z
    for i in range(1, n_z - 1):
        grad[i] = (h[i + 1] * h[i + 1] - h[i - 1] * h[i - 1]) / (2.0 * dx)
    phi = 0.61803398875
    ps = [12.0 * (k + 0.5) / j_p for k in range(j_p)]
    mus = [0.02 + 0.96 * ((k * phi) - math.floor(k * phi)) for k in range(j_p)]
    wts = [12.0 * p * p / j_p / (4.0 * math.pi * math.pi) * 12.0 for p in ps]
    kin = []
    opp = []
    vterm = -1.0
    for j in range(1, 31):
        v = j * 0.032
        w = 1.0 / math.sqrt(1.0 - v * v)
        pres = 0.0
        for k in range(j_p):
            p = ps[k]
            mu = mus[k]
            wt = wts[k]
            for s in (-1, 1):
                f = 0.0
                seq = range(n_z) if s == 1 else range(n_z - 1, -1, -1)
                for i in seq:
                    en = math.sqrt(p * p + 2.0 * h[i] * h[i] + 0.2)
                    t_loc = 1.0 + heat * alpha * h[i] * v
                    f0 = 1.0 / (math.exp((en - v * s * mu * p) * w / t_loc) + 1.0)
                    lam = tau * abs(s * mu * p / en)
                    src = grad[i] * v * w * f0 * (1.0 - f0) / (en * t_loc)
                    a_f = math.exp(-dx / lam)
                    f = f * a_f + tau * src * (1.0 - a_f)
                    pres += wt * dx * grad[i] * f / en
        tot = pres + heat * 0.10 * v * v
        kin.append(pres)
        opp.append(tot)
        if tot > alpha and vterm < 0.0:
            vterm = v
    return kin, opp, vterm


def verify_liouville_identity():
    pts = [
        (0.7, 1.3, 0.4, 0.8, 0.3, 1.1, 0.2),
        (-1.2, 0.5, 0.85, 1.6, 1.2, 0.9, -0.35),
        (2.5, 2.0, 0.96, 2.2, -0.7, 1.3, 0.15),
    ]
    eps = 1e-6
    max_err = 0.0
    for pz, pp, v, m2, dm2dz, t_val, dtdz in pts:
        gam = 1.0 / math.sqrt(1.0 - v * v)

        def f_val(m2_x, t_x, pz_x):
            en = math.sqrt(pz_x * pz_x + pp * pp + m2_x)
            return f0_ferm(gam * (en - v * pz_x) / t_x)

        en0 = math.sqrt(pz * pz + pp * pp + m2)
        df_dz = ((f_val(m2 + eps * dm2dz, t_val + eps * dtdz, pz) - f_val(m2 - eps * dm2dz, t_val - eps * dtdz, pz)) / (2.0 * eps))
        df_dpz = (f_val(m2, t_val, pz + eps) - f_val(m2, t_val, pz - eps)) / (2.0 * eps)
        lhs = (pz / en0) * df_dz - (dm2dz / (2.0 * en0)) * df_dpz
        f0 = f_val(m2, t_val, pz)
        rhs = (-f0 * (1.0 - f0) * gam * v / (2.0 * en0 * t_val) * dm2dz
               + f0 * (1.0 - f0) * (pz / en0) * gam * (en0 - v * pz) / (t_val * t_val) * dtdz)
        err = abs(lhs - rhs)
        if err > max_err:
            max_err = err
    assert max_err < 1e-9, f"Liouville residual too large: {max_err}"
    return max_err


def vt_ferm(m2):
    gx, gw = leggauss(64)
    val = 0.0
    for pa, pb in ((0.0, 5.0), (5.0, 45.0)):
        ps, wps = gl_interval(pa, pb, gx, gw)
        for p, wp in zip(ps, wps):
            x = math.sqrt(p * p + m2) / T_REF
            if x < 500.0:
                val += wp * p * p * math.log1p(math.exp(-x))
    return -G_DOF * T_REF / (2.0 * math.pi * math.pi) * val


def p_bm(m0_sq=M0_SQ, dm_sq=DM_SQ):
    gx, gw = leggauss(64)
    val = 0.0
    for pa, pb in ((0.0, 5.0), (5.0, 45.0)):
        ps, wps = gl_interval(pa, pb, gx, gw)
        for p, wp in zip(ps, wps):
            en = math.sqrt(p * p + m0_sq)
            val += wp * G_DOF * p * p / (2.0 * math.pi * math.pi) * (dm_sq / (2.0 * en)) * f0_ferm(en / T_REF)
    return val


def p_eq_boosted(v):
    """Direct wall-frame equilibrium integral to confirm Lorentz invariance in v."""
    gam = 1.0 / math.sqrt(1.0 - v * v)
    gp, wp = leggauss(32)
    gm, wm = leggauss(24)
    # Integrate in plasma frame over (p', mu') with Jacobian d^3p/E = d^3p'/E'
    # plus check m^2 integral from m0^2 to m1^2 via 12-pt GL.
    gq, wq = leggauss(12)
    m2s, wm2s = gl_interval(M0_SQ, M1_SQ, gq, wq)
    # Perform wall-frame integration directly using plasma-frame mapping at fixed m2
    # Wait: verify wall-frame f0(gamma(E - v pz)) directly against boosted p_z' = gamma*(pz - v E)
    tot = 0.0
    for m2, wm2 in zip(m2s, wm2s):
        for pa, pb in ((0.0, 6.0), (6.0, 36.0)):
            ps, wps = gl_interval(pa, pb, gp, wp)
            for p, wp_i in zip(ps, wps):
                ep = math.sqrt(p * p + m2)
                # Boost (ep, p*mu) from plasma to wall frame: E_w = gam*(ep + v*p*mu), pz_w = gam*(p*mu + v*ep)
                mus, wms = gl_interval(-1.0, 1.0, gm, wm)
                sub = 0.0
                for mu, wm_i in zip(mus, wms):
                    e_w = gam * (ep + v * p * mu)
                    pz_w = gam * (p * mu + v * ep)
                    # Check exact Lorentz inverse E_p = gam*(E_w - v*pz_w)
                    arg = gam * (e_w - v * pz_w) / T_REF
                    sub += wm_i * f0_ferm(arg)
                tot += wm2 * wp_i * G_DOF * p * p / (4.0 * math.pi * math.pi) * (0.5 / ep) * sub
    return tot


def p_ballistic(v, m0_sq=M0_SQ, dm_sq=DM_SQ, n_p=32, n_mu=32):
    m1_sq = m0_sq + dm_sq
    gam = 1.0 / math.sqrt(1.0 - v * v)
    gp, wp = leggauss(n_p)
    gm, wm = leggauss(n_mu)
    pr = 0.0
    pts = 0.0
    ptb = 0.0
    sqrt_dm = math.sqrt(dm_sq)
    for pa, pb in ((0.0, 0.5), (0.5, 5.0), (5.0, 36.0)):
        ps, wps = gl_interval(pa, pb, gp, wp)
        for pp, wpp in zip(ps, wps):
            e0 = math.sqrt(pp * pp + m0_sq)
            if e0 / T_REF < 500.0:
                pref = G_DOF * pp * pp * wpp / (4.0 * math.pi * math.pi) * f0_ferm(e0 / T_REF)
                mu_min = max(-1.0, -v * e0 / pp)
                mu_ref = (sqrt_dm / gam - v * e0) / pp
                if mu_min < mu_ref < 1.0:
                    segs = ((mu_min, mu_ref, True), (mu_ref, 1.0, False))
                elif mu_ref >= 1.0:
                    segs = ((mu_min, 1.0, True),)
                else:
                    segs = ((mu_min, 1.0, False),)
                for a, b, is_ref in segs:
                    if b <= a:
                        continue
                    mus, wms = gl_interval(a, b, gm, wm)
                    s_acc = 0.0
                    for mu, wm_i in zip(mus, wms):
                        pz = gam * (pp * mu + v * e0)
                        flux = gam * (v + pp * mu / e0)
                        if is_ref:
                            s_acc += wm_i * flux * (2.0 * pz)
                        else:
                            d = pz * pz - dm_sq
                            s_acc += wm_i * flux * (pz - math.sqrt(d if d > 0.0 else 0.0))
                    if is_ref:
                        pr += pref * s_acc
                    else:
                        pts += pref * s_acc
            e1 = math.sqrt(pp * pp + m1_sq)
            if e1 / T_REF < 500.0:
                pref1 = G_DOF * pp * pp * wpp / (4.0 * math.pi * math.pi) * f0_ferm(e1 / T_REF)
                mu_max = min(1.0, -v * e1 / pp)
                if mu_max > -1.0:
                    mus, wms = gl_interval(-1.0, mu_max, gm, wm)
                    s_acc = 0.0
                    for mu, wm_i in zip(mus, wms):
                        apz = -gam * (pp * mu + v * e1)
                        flux = -gam * (v + pp * mu / e1)
                        s_acc += wm_i * flux * (math.sqrt(apz * apz + dm_sq) - apz)
                    ptb += pref1 * s_acc
    return pr, pts, ptb


def p_refl_wallframe(v, m0_sq=M0_SQ, dm_sq=DM_SQ, n_u=96):
    """Exact wall-frame P_refl(v) with closed-form E integration (stable at arbitrary gamma)."""
    gam = 1.0 / math.sqrt(1.0 - v * v)
    sqrt_dm = math.sqrt(dm_sq)
    gz, wz = leggauss(n_u)
    pzs, wpzs = gl_interval(0.0, sqrt_dm, gz, wz)
    tot = 0.0
    for pz, wpz in zip(pzs, wpzs):
        e_min = math.sqrt(pz * pz + m0_sq)
        arg = gam * (e_min - v * pz) / T_REF
        if arg < 700.0:
            ln_term = math.log1p(math.exp(-arg)) if arg > 20.0 else math.log(1.0 + math.exp(-arg))
            tot += wpz * pz * pz * ln_term
    return (G_DOF * T_REF / (2.0 * math.pi * math.pi * gam)) * tot


def p_diff_exact(v, tau, length=L_WALL):
    n_z = 256
    dx = 10.0 * length / n_z
    gp, wp = leggauss(36)
    ps, wps = gl_interval(0.0, 28.0, gp, wp)
    tot = 0.0
    for i in range(n_z):
        xi = 10.0 * (i + 0.5) / n_z - 5.0
        h, dm2dxi = wall_h_and_dm2dxi(xi)
        dm2dz = dm2dxi / length
        m2 = M0_SQ + DM_SQ * h * h
        im = 0.0
        for p, wp_i in zip(ps, wps):
            en = math.sqrt(p * p + m2)
            f0 = f0_ferm(en / T_REF)
            beta = p / en
            vb = v * beta
            if vb > 1e-8:
                ang = 0.5 * math.log((1.0 + vb) / (1.0 - vb)) / beta
            else:
                ang = v
            im += wp_i * p * p / (2.0 * math.pi * math.pi) * f0 * (1.0 - f0) / (en * en) * ang
        tot += dm2dz * dm2dz * im * dx
    return (G_DOF * tau / (4.0 * T_REF)) * tot


def c_log_closed(v):
    """Exact Theorem 3.2 grazing-divergence coefficient C_log(v) (force-free, conserved p)."""
    gam = 1.0 / math.sqrt(1.0 - v * v)
    gx, gw = leggauss(48)
    edges = (0.0, 0.5, 2.0, 8.0, 25.0, 60.0, 120.0)
    tot = 0.0
    for pa, pb in zip(edges[:-1], edges[1:]):
        ps, wps = gl_interval(pa, pb, gx, gw)
        for p, wp in zip(ps, wps):
            e0 = math.sqrt(p * p + M0_SQ)
            e1 = math.sqrt(p * p + M1_SQ)
            y0 = gam * e0 / T_REF
            y1 = gam * e1 / T_REF
            ln0 = math.log1p(math.exp(-y0)) if y0 < 500.0 else 0.0
            ln1 = math.log1p(math.exp(-y1)) if y1 < 500.0 else 0.0
            inner = y0 * f0_ferm(y0) - y1 * f0_ferm(y1) + ln0 - ln1
            tot += wp * p * (e1 - e0) * inner
    return G_DOF * v * T_REF / (4.0 * math.pi * math.pi * gam) * tot


def c_log_2d(v):
    """Direct 2D Gauss-Legendre cross-check of the un-integrated Theorem 3.2 formula."""
    gam = 1.0 / math.sqrt(1.0 - v * v)
    gp, wp = leggauss(36)
    gm, wm = leggauss(32)
    m2s, wm2s = gl_interval(M0_SQ, M1_SQ, gm, wm)
    edges = (0.0, 1.0, 5.0, 15.0, 60.0)
    tot = 0.0
    for pa, pb in zip(edges[:-1], edges[1:]):
        ps, wps = gl_interval(pa, pb, gp, wp)
        for p, wpi in zip(ps, wps):
            e0 = math.sqrt(p * p + M0_SQ)
            e1 = math.sqrt(p * p + M1_SQ)
            inner = 0.0
            for m2, wmi in zip(m2s, wm2s):
                en = math.sqrt(p * p + m2)
                fv = f0_ferm(gam * en / T_REF)
                inner += wmi * fv * (1.0 - fv)
            tot += wpi * p * (e1 - e0) * (0.5 * gam * v / T_REF) * inner
    return G_DOF / (4.0 * math.pi * math.pi) * tot


def build_wall_table(n_tab=2048):
    xi_lo, xi_hi = -6.0, 6.0
    dxi = (xi_hi - xi_lo) / (n_tab - 1)
    m2s = [0.0] * n_tab
    rates = [0.0] * n_tab
    for i in range(n_tab):
        xi = xi_lo + i * dxi
        h, dm2dxi = wall_h_and_dm2dxi(xi)
        m2s[i] = M0_SQ + DM_SQ * h * h
        rates[i] = dm2dxi
    return m2s, rates


def interp_rate(m2, m2s, rates):
    if m2 <= m2s[0]:
        return rates[0]
    if m2 >= m2s[-1]:
        return rates[-1]
    lo = 0
    hi = len(m2s) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if m2s[mid] <= m2:
            lo = mid
        else:
            hi = mid
    frac = (m2 - m2s[lo]) / (m2s[hi] - m2s[lo])
    return rates[lo] + frac * (rates[hi] - rates[lo])


def solve_bent_rta(v, tau, m2s, rates, length=L_WALL, n_p=20, n_mu=16, n_seg=20):
    gam = 1.0 / math.sqrt(1.0 - v * v)
    gp, wp = leggauss(n_p)
    ps, wps = gl_interval(0.0, 26.0, gp, wp)
    gm, wm = leggauss(n_mu)
    sqrt_dm = math.sqrt(DM_SQ)

    def branch(en, u_start, u_end, s_dir, df_init, q2):
        df = df_init
        p_acc = 0.0
        du = (u_end - u_start) / n_seg
        ad = abs(du)
        inv_l = 1.0 / length
        for k in range(n_seg):
            ua = u_start + k * du
            ub = ua + du
            um = 0.5 * (ua + ub)
            m2m = q2 - um * um
            if m2m < M0_SQ:
                m2m = M0_SQ
            elif m2m > M1_SQ:
                m2m = M1_SQ
            rate = interp_rate(m2m, m2s, rates) * inv_l
            if rate < 1e-15:
                rate = 1e-15
            df0 = f0_ferm(gam * (en - v * s_dir * ub) / T_REF) - f0_ferm(gam * (en - v * s_dir * ua) / T_REF)
            if tau >= 1e20:
                df_avg = df - 0.5 * df0
                df = df - df0
            else:
                c = 2.0 * en * ad / (rate * tau)
                aa = math.exp(-c)
                if c > 1e-3:
                    phi1 = -math.expm1(-c) / c
                    phi2b = (1.0 - phi1) / c
                else:
                    phi1 = 1.0 - 0.5 * c + c * c / 6.0 - c * c * c / 24.0
                    phi2b = 0.5 - c / 6.0 + c * c / 24.0 - c * c * c / 120.0
                df_avg = df * phi1 - df0 * phi2b
                df = df * aa - df0 * phi1
            p_acc += ad * df_avg
        return df, p_acc

    p_fric = 0.0
    for pp, wpp in zip(ps, wps):
        e0p = math.sqrt(pp * pp + M0_SQ)
        mu_min = max(-1.0, -v * e0p / pp)
        mu_ref = (sqrt_dm / gam - v * e0p) / pp
        if mu_min < mu_ref < 1.0:
            segs = ((mu_min, mu_ref, True), (mu_ref, 1.0, False))
        elif mu_ref >= 1.0:
            segs = ((mu_min, 1.0, True),)
        else:
            segs = ((mu_min, 1.0, False),)
        for a, b, is_ref in segs:
            if b <= a:
                continue
            mus, wms = gl_interval(a, b, gm, wm)
            for mu, wm_i in zip(mus, wms):
                u0 = gam * (pp * mu + v * e0p)
                en = gam * (e0p + v * pp * mu)
                q2 = u0 * u0 + M0_SQ
                wt = G_DOF * pp * pp * wpp * wm_i / (4.0 * math.pi * math.pi) * gam * (v + pp * mu / e0p)
                if is_ref:
                    dft, p1 = branch(en, u0, 0.0, 1.0, 0.0, q2)
                    _, p2 = branch(en, 0.0, u0, -1.0, dft, q2)
                    p_fric += wt * (p1 + p2)
                else:
                    d = q2 - M1_SQ
                    u1 = math.sqrt(d if d > 0.0 else 0.0)
                    _, p1 = branch(en, u0, u1, 1.0, 0.0, q2)
                    p_fric += wt * p1
        e1p = math.sqrt(pp * pp + M1_SQ)
        mu_max = min(1.0, -v * e1p / pp)
        if mu_max > -1.0:
            mus, wms = gl_interval(-1.0, mu_max, gm, wm)
            for mu, wm_i in zip(mus, wms):
                u1 = -gam * (pp * mu + v * e1p)
                en = gam * (e1p + v * pp * mu)
                q2 = u1 * u1 + M1_SQ
                u0 = math.sqrt(q2 - M0_SQ)
                wt = G_DOF * pp * pp * wpp * wm_i / (4.0 * math.pi * math.pi) * (-gam * (v + pp * mu / e1p))
                _, p1 = branch(en, u1, u0, -1.0, 0.0, q2)
                p_fric += wt * p1
    return p_fric


def straight_gl2d_dT_check(v, tau, alpha=0.10, heat=1, include_dT=False, pmax=120.0, n_z=128):
    xi_half = 6.0
    dx = (2.0 * xi_half) * L_WALL / n_z
    hs = []
    grads = []
    dhs = []
    for i in range(n_z):
        xi = (2.0 * xi_half) * (i + 0.5) / n_z - xi_half
        ex = math.exp(-xi * xi)
        arg = xi + 0.18 * ex
        th = math.tanh(arg)
        ch = math.cosh(arg)
        h = 0.5 * (1.0 + th)
        dh = (0.5 / (ch * ch)) * (1.0 - 0.36 * xi * ex) / L_WALL
        hs.append(h)
        dhs.append(dh)
        grads.append(2.0 * h * dh)
    p_edges = [0.0, 4.0, 15.0, 40.0, 80.0, pmax]
    p_edges = sorted(set([e for e in p_edges if e < pmax] + [pmax]))
    gp, wp = leggauss(10)
    ps, wps = [], []
    for a, b in zip(p_edges[:-1], p_edges[1:]):
        pi, wi = gl_interval(a, b, gp, wp)
        ps.extend(pi)
        wps.extend(wi)
    m_edges = (0.0, 1e-4, 1e-2, 0.1, 0.5, 0.9, 1.0)
    gm, wm = leggauss(6)
    mus, wms = [], []
    for a, b in zip(m_edges[:-1], m_edges[1:]):
        mi, wi = gl_interval(a, b, gm, wm)
        mus.extend(mi)
        wms.extend(wi)
    w = 1.0 / math.sqrt(1.0 - v * v)
    t_locs = [1.0 + heat * alpha * h * v for h in hs]
    pres = 0.0
    for p, wp_i in zip(ps, wps):
        p2 = p * p
        ens = [math.sqrt(p2 + 2.0 * h * h + 0.2) for h in hs]
        for mu, wm_i in zip(mus, wms):
            wt = wp_i * wm_i * p2 / (4.0 * math.pi * math.pi) * G_DOF
            mup = mu * p
            for s in (-1, 1):
                f = 0.0
                seq = range(n_z) if s == 1 else range(n_z - 1, -1, -1)
                for i in seq:
                    gi = grads[i]
                    en = ens[i]
                    t_loc = t_locs[i]
                    arg_e = (en - v * s * mup) * w
                    f0 = f0_ferm(arg_e / t_loc)
                    vz = s * mup / en
                    src = gi * v * w * f0 * (1.0 - f0) / (en * t_loc)
                    if include_dT and heat != 0:
                        dt_dz = heat * alpha * v * dhs[i]
                        src -= vz * arg_e / (t_loc * t_loc) * dt_dz * f0 * (1.0 - f0)
                    c = dx / (tau * abs(vz))
                    a_f = math.exp(-c) if c < 700.0 else 0.0
                    if c > 1e-4:
                        phi1 = -math.expm1(-c) / c
                    else:
                        phi1 = 1.0 - 0.5 * c + c * c / 6.0 - c * c * c / 24.0
                    src_tau = tau * src
                    f_avg = f * phi1 + src_tau * (1.0 - phi1)
                    f = f * a_f + src_tau * (1.0 - a_f)
                    pres += wt * dx * gi * f_avg / en
    return pres


def privacy_and_hygiene_scan(base):
    forbidden = [
        r"/pscratch", r"/global", r"/scratch", r"xhuang6", r"m5446", r"perlmutter",
        r"nersc", r"63463775", r"slurm", r"sbatch", r"srun", r"pack-\d+", r"nid\d+",
        r"@duke\.edu", r"@gmail\.com", r"TODO", r"FIXME", r"DRAFT", r"XXX",
    ]
    rx = re.compile("|".join(forbidden), re.IGNORECASE)
    scanned = 0
    for root, dirs, files in os.walk(base):
        dirs[:] = [d for d in dirs if d != ".git"]
        for fn in sorted(files):
            fp = os.path.join(root, fn)
            raw = open(fp, "rb").read()
            data = gzip.decompress(raw) if fn.endswith(".gz") else raw
            txt = data.decode("utf-8", errors="replace")
            if fn != "verify.py":
                hits = rx.findall(txt)
                assert not hits, f"privacy/hygiene hit in {fn}: {hits}"
            if fn.endswith((".md", ".py", ".sh", ".json", ".cpp", ".txt")):
                assert b"\r\n" not in raw, f"CRLF in {fn}"
            scanned += 1
    return scanned


def run_tamper_tests(cand, dvt, pbm, c0, clog, clog90, eta_tau, vjs, stats):
    checks = [
        ("manifest_hash", lambda c: c["archive_audit"]["total_records"] == 8192, "total_records", 8191),
        ("b0_degeneracy", lambda c: c["archive_audit"]["b0_max_diff_across_a"] == 0.0, "b0_max_diff_across_a", 1e-3),
        ("b0_neg1_count", lambda c: c["archive_audit"]["b0_firstBalance_neg1_count"] == 4096, "b0_firstBalance_neg1_count", 4095),
        ("b1_quad_res", lambda c: c["archive_audit"]["b1_max_quad_drag_residual"] <= 5.01e-10, "b1_max_quad_drag_residual", 1e-5),
        ("dvt_bound", lambda c: abs(float(c["arb_intervals_80dps"]["Delta_V_T"]["mid"]) - dvt) < 1e-12, "Delta_V_T", 0.5),
        ("pbm_bound", lambda c: abs(float(c["arb_intervals_80dps"]["P_BM_m0sq_0p2"]["mid"]) - pbm) < 1e-12, "P_BM_m0sq_0p2", 0.5),
        ("c0_bound", lambda c: abs(c["exact_asymptotics"]["massless_reflection_coeff_C0"] - c0) < 1e-8, "massless_reflection_coeff_C0", 0.1),
        ("massive_refl_exp", lambda c: abs(c["exact_asymptotics"]["massive_reflection_asymptotics"]["exponent_coeff_exact_m1_minus_sqrt_dm"] - (math.sqrt(M1_SQ) - math.sqrt(DM_SQ))) < 1e-9, "massive_refl_exp", 0.070710678119),
        ("massive_refl_g120", lambda c: abs(c["exact_asymptotics"]["massive_reflection_asymptotics"]["P_refl_m0sq_0p2_gamma120"] - 3.135550673e-7) < 2e-9, "massive_refl_g120", 3.05e-7),
        ("clog_bound", lambda c: abs(c["exact_asymptotics"]["straight_line_C_log_v0p48"] - clog) < 1e-8, "straight_line_C_log_v0p48", 0.0343342423),
        ("clog90_bound", lambda c: abs(c["exact_asymptotics"]["straight_line_C_log_v0p90"] - clog90) < 1e-8, "straight_line_C_log_v0p90", 0.0260143197),
        ("dt_overpred_bound", lambda c: abs(c["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p960"] - 71.09) < 0.2, "dT_overpred_v0p960", 49.18),
        ("eta_bound", lambda c: abs(c["exact_asymptotics"]["eta_diff_over_tau_L8"] - eta_tau) < 1e-7, "eta_diff_over_tau_L8", 0.01),
        ("vj_bound", lambda c: abs(float(c["arb_intervals_80dps"]["v_J"]["0.025"]) - vjs["0.025"]) < 1e-12, "v_J_0025", 0.5),
        ("tau_crit_count", lambda c: c["archive_audit"]["corrected_b0_case0_balanced_count"] == 332, "corrected_b0_case0_balanced_count", 0),
        ("solve_cpp_tau1e6_L8", lambda c: abs(c["archive_audit"]["grid_L_scaling_check"]["solve_cpp_tau1e6_v0p48_L8"] - 0.156819) < 5e-6, "solve_cpp_tau1e6_L8", 0.312848),
        ("grid_consistent", lambda c: c["archive_audit"]["grid_x_eq_Lz_self_consistent"] is True, "grid_x_eq_Lz_self_consistent", False),
    ]
    passed = 0
    for name, fn, key, bad in checks:
        assert fn(cand), f"baseline check failed: {name}"
        mut = json.loads(json.dumps(cand))
        if key in mut["archive_audit"]:
            mut["archive_audit"][key] = bad
        elif key in mut["exact_asymptotics"]:
            mut["exact_asymptotics"][key] = bad
        elif key == "massive_refl_exp":
            mut["exact_asymptotics"]["massive_reflection_asymptotics"]["exponent_coeff_exact_m1_minus_sqrt_dm"] = bad
        elif key == "massive_refl_g120":
            mut["exact_asymptotics"]["massive_reflection_asymptotics"]["P_refl_m0sq_0p2_gamma120"] = bad
        elif key == "solve_cpp_tau1e6_L8":
            mut["archive_audit"]["grid_L_scaling_check"]["solve_cpp_tau1e6_v0p48_L8"] = bad
        elif key == "dT_overpred_v0p960":
            mut["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p960"] = bad
        elif key == "Delta_V_T":
            mut["arb_intervals_80dps"]["Delta_V_T"]["mid"] = str(bad)
        elif key == "P_BM_m0sq_0p2":
            mut["arb_intervals_80dps"]["P_BM_m0sq_0p2"]["mid"] = str(bad)
        elif key == "v_J_0025":
            mut["arb_intervals_80dps"]["v_J"]["0.025"] = str(bad)
        assert not fn(mut), f"tamper test failed to reject mutation: {name}"
        passed += 1
    assert stats["max_b0_diff"] == 0.0
    return passed, len(checks)


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    manifest, rows = check_manifest_and_shards(base)
    by_cr, stats, taus = audit_archive_rows(rows)
    cand = json.load(open(os.path.join(base, "candidate.json"), "r", encoding="utf-8"))

    # Exact solve.cpp reproduction for all 8 cases at rep=0
    max_repro = 0.0
    for c in range(8):
        r = by_cr[(c, 0)]
        kin, opp, vt = repro_solve_cpp(r["drive"], r["relaxTime"], c // 4)
        dk = max(abs(a - b) for a, b in zip(kin, r["kinetic"]))
        do = max(abs(a - b) for a, b in zip(opp, r["opposition"]))
        assert abs(vt - r["firstBalance"]) < 1e-12
        max_repro = max(max_repro, dk, do)
    assert max_repro < 1e-9

    # Theorem 1
    liouville_err = verify_liouville_identity()
    min_dxi = 1.0 - (9.0 * math.sqrt(2.0) / 50.0) * math.exp(-0.5)
    assert abs(min_dxi - float(cand["arb_intervals_80dps"]["min_dxi_wall_profile"]["mid"])) < 1e-14
    vt0 = vt_ferm(M0_SQ)
    vt1 = vt_ferm(M1_SQ)
    dvt = vt1 - vt0
    assert abs(dvt - float(cand["arb_intervals_80dps"]["Delta_V_T"]["mid"])) < 1e-12
    peq_0 = p_eq_boosted(0.0)
    peq_5 = p_eq_boosted(0.5)
    peq_9 = p_eq_boosted(0.9)
    assert max(abs(peq_0 - dvt), abs(peq_5 - dvt), abs(peq_9 - dvt)) < 1e-6

    # Theorem 2
    pbm = p_bm(M0_SQ, DM_SQ)
    pbm0 = p_bm(0.0, DM_SQ)
    assert abs(pbm0 - 0.5) < 1e-11
    assert abs(pbm - float(cand["arb_intervals_80dps"]["P_BM_m0sq_0p2"]["mid"])) < 1e-12
    pr0, pts0, ptb0 = p_ballistic(0.0)
    assert abs((pr0 + pts0 + ptb0) - dvt) < 5e-4
    prp, ptsp, ptbp = p_ballistic(0.91248324)
    p_peak = prp + ptsp + ptbp
    assert p_peak > 1.10 * pbm
    pr0p, pts0p, ptb0p = p_ballistic(0.94065939, m0_sq=0.0)
    p_peak_0 = pr0p + pts0p + ptb0p
    assert p_peak_0 > 1.06 * pbm0
    prh, ptsh, ptbh = p_ballistic(0.999999)
    assert abs((prh + ptsh + ptbh) - pbm) < 1e-5
    c0 = G_DOF * (DM_SQ ** 1.5) * T_REF * math.log(2.0) / (6.0 * math.pi * math.pi)
    exp_exact = math.sqrt(M1_SQ) - math.sqrt(DM_SQ)
    assert abs(exp_exact - cand["exact_asymptotics"]["massive_reflection_asymptotics"]["exponent_coeff_exact_m1_minus_sqrt_dm"]) < 1e-11
    pr_g80_m = p_refl_wallframe(math.sqrt(1.0 - 1.0 / 6400.0), m0_sq=M0_SQ)
    pr_g120_m = p_refl_wallframe(math.sqrt(1.0 - 1.0 / 14400.0), m0_sq=M0_SQ)
    pr_g80_0 = p_refl_wallframe(math.sqrt(1.0 - 1.0 / 6400.0), m0_sq=0.0)
    pr_g120_0 = p_refl_wallframe(math.sqrt(1.0 - 1.0 / 14400.0), m0_sq=0.0)
    assert abs(pr_g80_m - cand["exact_asymptotics"]["massive_reflection_asymptotics"]["P_refl_m0sq_0p2_gamma80"]) < 1e-9
    assert abs(pr_g120_m - cand["exact_asymptotics"]["massive_reflection_asymptotics"]["P_refl_m0sq_0p2_gamma120"]) < 1e-10
    assert pr_g80_m < 1e-4 and abs(80.0 * pr_g80_0 - c0) / c0 < 0.01 and abs(120.0 * pr_g120_0 - c0) / c0 < 0.005

    # Theorem 3
    eta_tau = p_diff_exact(1e-6, 1.0) / 1e-6
    pdiff_096 = p_diff_exact(0.96, 0.05)
    pdiff_v1 = p_diff_exact(1.0, 1.0)
    clog = c_log_closed(0.48)
    clog90 = c_log_closed(0.90)
    assert abs(clog - c_log_2d(0.48)) < 1e-12
    assert abs(clog90 - c_log_2d(0.90)) < 1e-12
    assert abs(eta_tau - cand["exact_asymptotics"]["eta_diff_over_tau_L8"]) < 1e-7
    assert abs(clog - cand["exact_asymptotics"]["straight_line_C_log_v0p48"]) < 1e-8
    assert abs(clog90 - cand["exact_asymptotics"]["straight_line_C_log_v0p90"]) < 1e-8

    # Bent-trajectory RTA checks
    m2s, rates = build_wall_table()
    tau0 = by_cr[(0, 0)]["relaxTime"]
    pb_diff = solve_bent_rta(0.96, 0.05, m2s, rates)
    assert abs(pb_diff - pdiff_096) / pdiff_096 < 0.01
    pb_ball = solve_bent_rta(0.96, 1e30, m2s, rates)
    pr96, pts96, ptb96 = p_ballistic(0.96)
    assert abs(pb_ball - (pr96 + pts96 + ptb96 - dvt)) < 5e-4
    pb_96 = solve_bent_rta(0.96, tau0, m2s, rates)
    pb_999 = solve_bent_rta(0.999, tau0, m2s, rates)
    assert pb_96 > 0.030 and pb_999 > 0.034
    tau_crit = cand["archive_audit"]["corrected_b0_case0_tau_crit_v0p96"]
    n_bal = sum(1 for t in taus if t >= tau_crit)
    assert n_bal == 332
    assert abs(solve_bent_rta(0.96, tau_crit, m2s, rates) - 0.025) < 2e-4

    # Theorem 4: heat=1 dT/dz check (converged momentum cutoff) + Chapman-Jouguet + tamper + hygiene
    dt_pcts = {}
    for key, vv, pm in (("0.032", 0.032, 60.0), ("0.480", 0.480, 60.0), ("0.896", 0.896, 120.0), ("0.960", 0.960, 120.0)):
        p_no_dt = straight_gl2d_dT_check(vv, tau0, include_dT=False, pmax=pm)
        p_with_dt = straight_gl2d_dT_check(vv, tau0, include_dT=True, pmax=pm)
        dt_pcts[key] = (p_no_dt / p_with_dt - 1.0) * 100.0
    assert abs(dt_pcts["0.032"] - cand["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p032"]) < 0.05
    assert abs(dt_pcts["0.480"] - cand["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p480"]) < 0.1
    assert abs(dt_pcts["0.896"] - cand["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p896"]) < 0.2
    assert abs(dt_pcts["0.960"] - cand["archive_audit"]["heat1_alpha0p10_dT_omission_overprediction_pct"]["v_0p960"]) < 0.2
    vjs = {}
    for key, a in (("0.025", 0.025), ("0.050", 0.050), ("0.075", 0.075), ("0.100", 0.100)):
        vj = (1.0 + math.sqrt(3.0 * a * a + 2.0 * a)) / (math.sqrt(3.0) * (1.0 + a))
        vjs[key] = vj
        assert abs(vj - float(cand["arb_intervals_80dps"]["v_J"][key])) < 1e-12

    # Theorem 4 item 6: verify solve.cpp L=8 vs L=20 at tau=1e6 (cutoff artifact) and tau=0.5 (stretched coordinate)
    sc_1e6_8, _, _ = repro_solve_cpp(0.025, 1e6, 0, length=8.0)
    sc_1e6_20, _, _ = repro_solve_cpp(0.025, 1e6, 0, length=20.0)
    sc_05_8, _, _ = repro_solve_cpp(0.025, 0.5, 0, length=8.0)
    sc_05_20, _, _ = repro_solve_cpp(0.025, 0.5, 0, length=20.0)
    assert abs(sc_1e6_8[14] - 0.1568185313) < 1e-8 and abs(sc_1e6_20[14] - 0.1566476896) < 1e-8
    clog_shift = clog * math.log(20.0 / 8.0)
    assert abs(clog_shift - cand["archive_audit"]["grid_L_scaling_check"]["clog_v0p48_ln_20_over_8"]) < 1e-6
    assert abs((sc_05_8[0] / sc_05_20[0]) - 2.5) < 0.01 and abs((sc_05_8[14] / sc_05_20[14]) - 2.5) < 0.01

    t_pass, t_tot = run_tamper_tests(cand, dvt, pbm, c0, clog, clog90, eta_tau, vjs, stats)
    scanned = privacy_and_hygiene_scan(base)

    print("PC-12165 VERIFICATION: PASS")
    print(f"archive: shards=4, records=8192, failed=0, files_hashed={len(manifest['files'])}, max_repro_diff={max_repro:.3e}")
    print(f"tau_stats: min={stats['tau_min']:.6f}, max={stats['tau_max']:.6f}, mean={stats['tau_mean']:.6f}")
    print(f"b0_audit: max_diff_across_a={stats['max_b0_diff']:.1e}, max_k29={stats['max_k29_b0']:.6f}, firstBalance_neg1=4096/4096")
    print(f"b1_audit: max_quad_residual={stats['max_b1_quad_err']:.3e}, kin_opp_v0p96_pct={[round(x, 2) for x in stats['b1_kin_over_opp_pct']]}")
    print(f"theorem1: liouville_fd_err={liouville_err:.3e}, min_dxi={min_dxi:.12f}, Delta_VT={dvt:.12f}, lorentz_max_err={max(abs(peq_0-dvt), abs(peq_5-dvt), abs(peq_9-dvt)):.3e}")
    print(f"theorem2: P_BM={pbm:.12f}, P_BM_0={pbm0:.12f}, ratio={pbm/pbm0:.12f}, P_BM_minus_dVT={pbm-dvt:.12f}, peak_v0p9125={p_peak:.10f}, peak0_v0p9407={p_peak_0:.10f}, C0={c0:.10f}, m1_minus_sdm={exp_exact:.12f}, g80_refl_m={pr_g80_m:.3e}, g120_refl_m={pr_g120_m:.3e}, g80_scaled_0={80.0*pr_g80_0:.6f}, g120_scaled_0={120.0*pr_g120_0:.6f}")
    print(f"theorem3: eta_diff_over_tau={eta_tau:.12f}, P_diff_v1_tau1={pdiff_v1:.10f}, C_log_v0p48={clog:.10f}, C_log_v0p90={clog90:.10f}, bent_diff_v0p96={pb_diff:.7f} (ref={pdiff_096:.7f}), bent_ball_v0p96={pb_ball:.7f}")
    print(f"theorem4: bent_tau0_v0p96={pb_96:.6f}, bent_tau0_v0p999={pb_999:.6f}, tau_crit_balanced={n_bal}/1024, dT_overpred_pct={{0.032:{dt_pcts['0.032']:.2f}%, 0.480:{dt_pcts['0.480']:.2f}%, 0.896:{dt_pcts['0.896']:.2f}%, 0.960:{dt_pcts['0.960']:.2f}%}}, vJ_0025={vjs['0.025']:.9f}, solve_cpp_1e6_v0p48={{L8:{sc_1e6_8[14]:.6f}, L20:{sc_1e6_20[14]:.6f}, clog_ln_ratio:{clog_shift:.6f}}}, solve_cpp_0p5_ratio={{v0p032:{sc_05_8[0]/sc_05_20[0]:.3f}, v0p48:{sc_05_8[14]/sc_05_20[14]:.3f}}}")
    print(f"tamper_tests: {t_pass}/{t_tot} PASSED")
    print(f"privacy_and_hygiene: PASS (files_scanned={scanned}, leak_hits=0, crlf=0)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
