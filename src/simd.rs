//! Portable vectorisation: plain loops, compiled several times for wider instruction sets.
//!
//! The hot kernels are ordinary Rust loops over g-points that LLVM auto-vectorises. `dispatch!`
//! compiles each one for baseline x86-64, AVX2 and AVX-512 and picks at run time. No fused
//! multiply-adds are ever generated, so every variant returns bit-identical results.

/// `exp(x)` for `x <= 0`, branch-free so that it vectorises (Cephes-style reduction,
/// degree-13 Taylor polynomial; relative error below 3e-16, flushes to 0 below -708).
#[inline(always)]
pub fn exp_neg(x: f64) -> f64 {
    const MAGIC: f64 = 6755399441055744.0; // 1.5 * 2^52
    let xc = if x < -708.0 { -708.0 } else { x };
    let kf = xc * std::f64::consts::LOG2_E + MAGIC;
    let k = kf - MAGIC;
    let r = xc - k * 6.931_471_803_691_238e-1 - k * 1.908_214_929_270_587_7e-10;
    let mut p = 1.0 / 6227020800.0;
    for c in [
        1.0 / 479001600.0,
        1.0 / 39916800.0,
        1.0 / 3628800.0,
        1.0 / 362880.0,
        1.0 / 40320.0,
        1.0 / 5040.0,
        1.0 / 720.0,
        1.0 / 120.0,
        1.0 / 24.0,
        1.0 / 6.0,
        0.5,
        1.0,
        1.0,
    ] {
        p = p * r + c;
    }
    let scale = f64::from_bits(kf.to_bits().wrapping_add(1023) << 52);
    let y = p * scale;
    if x < -708.0 { 0.0 } else { y }
}

/// Define `pub fn $name` that dispatches to the best build of an `#[inline(always)]` body.
macro_rules! dispatch {
    ($(#[$m:meta])* $vis:vis fn $name:ident($($a:ident: $t:ty),* $(,)?) = $body:path;) => {
        $(#[$m])*
        #[allow(clippy::too_many_arguments)]
        $vis fn $name($($a: $t),*) {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx512f,avx512dq,avx512vl")]
                #[allow(clippy::too_many_arguments)]
                fn v4($($a: $t),*) { $body($($a),*) }
                #[target_feature(enable = "avx2")]
                #[allow(clippy::too_many_arguments)]
                fn v3($($a: $t),*) { $body($($a),*) }
                if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512dq")
                    && is_x86_feature_detected!("avx512vl") {
                    // SAFETY: the required CPU features were just detected.
                    return unsafe { v4($($a),*) };
                }
                if is_x86_feature_detected!("avx2") {
                    // SAFETY: as above.
                    return unsafe { v3($($a),*) };
                }
            }
            $body($($a),*)
        }
    };
}
pub(crate) use dispatch;

#[cfg(test)]
mod tests {
    #[test]
    fn exp_matches_std() {
        let mut worst = 0.0f64;
        for i in 0..2_000_000 {
            let x = -(i as f64) * 3.5e-4;
            worst = worst.max((super::exp_neg(x) / x.exp() - 1.0).abs());
        }
        assert!(worst < 5e-16, "{worst:e}");
        assert_eq!(super::exp_neg(0.0), 1.0);
        assert_eq!(super::exp_neg(-1e6), 0.0);
    }
}
