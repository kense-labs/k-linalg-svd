import std;
import math;
import linalg_svd from "..";

fn main() {
    let a = [3.0, 0.0, 0.0, 4.0];
    let r = linalg_svd::singular_values(a[..], 2, 2);
    assert(r.ok && r.count == 2 && abs(r.sigma[0] - 4.0) < 1.0e-10 && abs(r.sigma[1] - 3.0) < 1.0e-10);

    let bad = linalg_svd::singular_values(a[..], 0, 2);
    assert(!bad.ok && bad.rc == 1);
    assert(linalg_svd::svd_diagnostic(bad.rc) == "invalid matrix dimensions");

    let b = [1.0, 2.0, 2.0, 1.0];
    let r2 = linalg_svd::singular_values(b[..], 2, 2);
    assert(r2.ok && abs(r2.sigma[0] - 3.0) < 1.0e-9 && abs(r2.sigma[1] - 1.0) < 1.0e-9);

    let bad_len = linalg_svd::singular_values(a[..], 2, 3);
    assert(!bad_len.ok && bad_len.rc == 2);
    assert(linalg_svd::svd_diagnostic(0) == "ok");
    assert(linalg_svd::svd_diagnostic(2) == "input buffer mismatch");
    let nf = [exp(1000.0)];
    let bad_nf = linalg_svd::singular_values(nf[..], 1, 1);
    assert(!bad_nf.ok && bad_nf.rc == 3);
    assert(linalg_svd::svd_diagnostic(3) == "non-finite matrix entry");
    let a3 = [2.0, 1.0, 0.0, 1.0, 2.0, 1.0, 0.0, 1.0, 2.0];
    let r3 = linalg_svd::singular_values(a3[..], 3, 3);
    assert(r3.ok && r3.count == 3 && r3.sigma[0] > r3.sigma[1] && r3.sigma[1] > r3.sigma[2]);
    print("E2E OK");
}
