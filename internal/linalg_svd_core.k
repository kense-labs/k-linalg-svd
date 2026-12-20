namespace linalg_svd_core;

import std;
import math;

fn sort_desc(vals: f64[:], n: i64) {
    for i in 0..n {
        for j in (i + 1)..n {
            if vals[j] > vals[i] {
                let t = vals[i];
                vals[i] = vals[j];
                vals[j] = t;
            }
        }
    }
}

fn jacobi_sym_eigenvalues(g: f64[:], n: i64) {
    for sweep in 0..24 {
        for p in 0..n {
            for q in (p + 1)..n {
                let gpq = g[p * n + q];
                if abs(gpq) > 1.0e-13 {
                    let gpp = g[p * n + p];
                    let gqq = g[q * n + q];
                    let tau = (gqq - gpp) / (2.0 * gpq);
                    let t = if tau >= 0.0 { 1.0 / (tau + sqrt(1.0 + tau * tau)) } else { -1.0 / (-tau + sqrt(1.0 + tau * tau)) };
                    let c = 1.0 / sqrt(1.0 + t * t);
                    let s = t * c;
                    for k in 0..n {
                        if k != p && k != q {
                            let gkp = g[k * n + p];
                            let gkq = g[k * n + q];
                            g[k * n + p] = c * gkp - s * gkq;
                            g[p * n + k] = g[k * n + p];
                            g[k * n + q] = s * gkp + c * gkq;
                            g[q * n + k] = g[k * n + q];
                        }
                    }
                    g[p * n + p] = gpp - t * gpq;
                    g[q * n + q] = gqq + t * gpq;
                    g[p * n + q] = 0.0;
                    g[q * n + p] = 0.0;
                }
            }
        }
    }
}
