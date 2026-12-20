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

fn svd_diagnostic(rc: i64) -> const u8[:] {
    if rc == 0 { return "ok"; }
    if rc == 1 { return "invalid matrix dimensions"; }
    if rc == 2 { return "input buffer mismatch"; }
    return "non-finite matrix entry";
}

fn singular_values(a: const f64[:], m: i64, n: i64) -> SvdResult {
    if m < 1 || n < 1 || m > 6 || n > 6 {
        return SvdResult { ok: false, rc: 1, .. };
    }
    if a.len != m * n {
        return SvdResult { ok: false, rc: 2, .. };
    }
    var frob2 = 0.0;
    for i in 0..(m * n) {
        if !is_finite(a[i]) { return SvdResult { ok: false, rc: 3, .. }; }
        frob2 += a[i] * a[i];
    }
    var g: f64[36] = [0.0; 36];
    for i in 0..n {
        for j in 0..n {
            var acc = 0.0;
            for r in 0..m { acc += a[r * n + i] * a[r * n + j]; }
            g[i * n + j] = acc;
        }
    }
    linalg_svd_core::jacobi_sym_eigenvalues(g[..], n);
    let k = if m < n { m } else { n };
    var out = SvdResult { ok: true, rc: 0, count: k, frobenius_sq: frob2, .. };
    var tmp: f64[6] = [0.0; 6];
    for i in 0..n {
        let ev = g[i * n + i];
        tmp[i] = if ev > 0.0 { sqrt(ev) } else { 0.0 };
    }
    linalg_svd_core::sort_desc(tmp[..], n);
    for i in 0..k { out.sigma[i] = tmp[i]; }
    return out;
}
