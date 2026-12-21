namespace linalg_svd;

import std;
import math;
import .internal.linalg_svd_core;

struct SvdResult {
    ok:           bool   = false,
    rc:           i64    = 0,
    count:        i64    = 0,
    sigma:        f64[6] = [0.0; 6],
    frobenius_sq: f64    = 0.0,
}

inline fn svd_diagnostic(rc: i64) -> const u8[:] {
    if rc == 0 { return "ok"; }
    if rc == 1 { return "invalid matrix dimensions"; }
    if rc == 2 { return "input buffer mismatch"; }
    return "non-finite matrix entry";
}

inline fn singular_values(a: const f64[:], m: i64, n: i64) -> SvdResult {
    if m < 1 || n < 1 || m > 6 || n > 6 {
        return SvdResult { ok: false, rc: 1, .. };
    }
    if a.len != m * n {
        return SvdResult { ok: false, rc: 2, .. };
    }
    var am: f64[64] = [0.0; 64];
    var frob2 = 0.0;
    for i in 0..a.len {
        let v = a[i];
        if !is_finite(v) { return SvdResult { ok: false, rc: 3, .. }; }
        am[i & 63] = v;
        frob2 += v * v;
    }
    var g: f64[64] = [0.0; 64];
    for i in 0..n {
        for j in 0..n {
            var acc = 0.0;
            for r in 0..m {
                let rn = r * n;
                acc += am[(rn + i) & 63] * am[(rn + j) & 63];
            }
            g[(i * n + j) & 63] = acc;
        }
    }
    linalg_svd_core::jacobi_sym_eigenvalues(g, n);
    let k = if m < n { m } else { n };
    var out = SvdResult { ok: true, rc: 0, count: k, frobenius_sq: frob2, .. };
    var tmp: f64[6] = [0.0; 6];
    for i in 0..n {
        let ev = g[(i * n + i) & 63];
        tmp[i] = if ev > 0.0 { sqrt(ev) } else { 0.0 };
    }
    linalg_svd_core::sort_desc(tmp[..], n);
    for i in 0..k { out.sigma[i] = tmp[i]; }
    return out;
}
