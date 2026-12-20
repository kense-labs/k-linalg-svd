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
    print("E2E OK");
}
