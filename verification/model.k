import std;
import math;
import linalg_svd from "..";

fn law(index: i64, expected: bool, actual: bool, post: bool) {
    print(index, " ", if expected { 1 } else { 0 }, " ", if actual { 1 } else { 0 }, " ", if post { 1 } else { 0 });
}

fn main() {
    var idx: i64 = 0;
    let ms = [0, 1, 2, 6];
    for mi in 0..4 {
        let m = ms[mi];
        for n in 1..3 {
            for s1 in 1..4 {
                let mm = if m < 1 { 1 } else { m };
                var a: f64[>..] = [];
                for r in 0..mm {
                    for c in 0..n {
                        a.push(if r == c { (s1 + r) * 1.0 } else { 0.0 });
                    }
                }
                let res = linalg_svd::singular_values(a[..], m, n);
                let exp = m >= 1 && m <= 6;
                var post = !exp && res.rc == 1;
                if exp {
                    var sum_sq = 0.0;
                    for i in 0..res.count { sum_sq += res.sigma[i] * res.sigma[i]; }
                    post = res.rc == 0 && abs(sum_sq - res.frobenius_sq) < 1.0e-9 && (res.count < 2 || res.sigma[0] >= res.sigma[1]);
                }
                law(idx, exp, res.ok, post);
                idx += 1;
            }
        }
    }
}
