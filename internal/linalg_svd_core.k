namespace linalg_svd_core;

import std;
import math;

inline fn sort_desc(vals: f64[:], n: i64) {
    let lim = if n < vals.len { n } else { vals.len };
    for i in 0..lim {
        for j in (i + 1)..lim {
            if vals[j] > vals[i] {
                let t = vals[i];
                vals[i] = vals[j];
                vals[j] = t;
            }
        }
    }
}

inline fn jacobi_sym_eigenvalues(g: f64[64]&, n: i64) {
    for sweep in 0..24 {
        for p in 0..n {
            let pn = p * n;
            for q in (p + 1)..n {
                let qn = q * n;
                let gpq = g[(pn + q) & 63];
                if abs(gpq) > 1.0e-13 {
                    let gpp = g[(pn + p) & 63];
                    let gqq = g[(qn + q) & 63];
                    let tau = (gqq - gpp) / (2.0 * gpq);
                    let t = if tau >= 0.0 { 1.0 / (tau + sqrt(1.0 + tau * tau)) } else { -1.0 / (-tau + sqrt(1.0 + tau * tau)) };
                    let c = 1.0 / sqrt(1.0 + t * t);
                    let s = t * c;
                    for k in 0..n {
                        if k != p && k != q {
                            let kn = k * n;
                            let gkp = g[(kn + p) & 63];
                            let gkq = g[(kn + q) & 63];
                            let np = c * gkp - s * gkq;
                            let nq = s * gkp + c * gkq;
                            g[(kn + p) & 63] = np;
                            g[(pn + k) & 63] = np;
                            g[(kn + q) & 63] = nq;
                            g[(qn + k) & 63] = nq;
                        }
                    }
                    g[(pn + p) & 63] = gpp - t * gpq;
                    g[(qn + q) & 63] = gqq + t * gpq;
                    g[(pn + q) & 63] = 0.0;
                    g[(qn + p) & 63] = 0.0;
                }
            }
        }
    }
}
