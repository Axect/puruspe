use puruspe::{erf, erfc, erfcx, inverf, inverfc};

const ERFCX_REF: [(f64, f64); 40] = [
    (-26.6, 3.894_337_719_605_585e307),
    (-10.0, 5.376_234_283_632_271e43),
    (-6.1001, 2.895_059_613_383_367e16),
    (-6.1, 2.891_529_765_367_185_6e16),
    (-6.0999, 2.888_004_278_935_110_4e16),
    (-3.0, 1.620_598_885_399_958_6e4),
    (-1.0, 5.008_980_080_762_283),
    (-0.1251, 1.158_415_380_203_459_4),
    (-0.125, 1.158_273_572_091_220_7),
    (-0.1249, 1.158_131_790_689_322_5),
    (-1e-6, 1.000_001_128_380_167),
    (-0.0, 1.0),
    (0.0, 1.0),
    (1e-10, 9.999_999_998_871_62e-1),
    (1e-6, 9.999_988_716_218_329e-1),
    (0.1249, 8.733_128_600_479_031e-1),
    (0.125, 8.732_218_450_821_508e-1),
    (0.1251, 8.731_308_453_056_512e-1),
    (0.25, 7.703_465_477_309_968e-1),
    (0.5, 6.156_903_441_929_259e-1),
    (1.0, 4.275_835_761_558_07e-1),
    (2.0, 2.553_956_763_105_057_5e-1),
    (4.0, 1.369_994_576_250_613_8e-1),
    (8.0, 6.998_516_620_088_092e-2),
    (11.9999, 4.685_460_880_436_627_4e-2),
    (12.0, 4.685_422_101_489_376e-2),
    (12.0001, 4.685_383_323_181_861e-2),
    (23.1999, 2.429_609_295_577_933_6e-2),
    (23.2, 2.429_598_842_491_206e-2),
    (23.2001, 2.429_588_389_494_341e-2),
    (50.0, 1.128_153_626_532_377_3e-2),
    (149.9999, 3.761_182_819_591_775e-3),
    (150.0, 3.761_180_312_247_992e-3),
    (150.0001, 3.761_177_804_907_551_7e-3),
    (10_000.0, 5.641_895_807_268_084e-5),
    (68_999_000.0, 8.176_779_135_172_338e-9),
    (69_000_000.0, 8.176_660_631_126_901e-9),
    (69_001_000.0, 8.176_542_130_516_315e-9),
    (1e12, 5.641_895_835_477_563e-13),
    (1e100, 5.641_895_835_477_562_5e-101),
];

const ERF_REF: [(f64, f64); 21] = [
    (-10.0, -1.0),
    (-5.0, -9.999_999_999_984_626e-1),
    (-3.0, -9.999_779_095_030_014e-1),
    (-2.0, -9.953_222_650_189_527e-1),
    (-1.0, -8.427_007_929_497_149e-1),
    (-0.5, -5.204_998_778_130_465e-1),
    (-0.1, -1.124_629_160_182_849e-1),
    (-1e-6, -1.128_379_167_095_136_4e-6),
    (-0.0, 0.0),
    (0.0, 0.0),
    (1e-6, 1.128_379_167_095_136_4e-6),
    (0.1, 1.124_629_160_182_849e-1),
    (0.5, 5.204_998_778_130_465e-1),
    (1.0, 8.427_007_929_497_149e-1),
    (2.0, 9.953_222_650_189_527e-1),
    (3.0, 9.999_779_095_030_014e-1),
    (5.0, 9.999_999_999_984_626e-1),
    (10.0, 1.0),
    (20.0, 1.0),
    (26.0, 1.0),
    (27.0, 1.0),
];

const ERFC_REF: [(f64, f64); 21] = [
    (-10.0, 2.0),
    (-5.0, 1.999_999_999_998_462_6),
    (-3.0, 1.999_977_909_503_001_5),
    (-2.0, 1.995_322_265_018_952_8),
    (-1.0, 1.842_700_792_949_714_8),
    (-0.5, 1.520_499_877_813_046_5),
    (-0.1, 1.112_462_916_018_284_8),
    (-1e-6, 1.000_001_128_379_167),
    (-0.0, 1.0),
    (0.0, 1.0),
    (1e-6, 9.999_988_716_208_329e-1),
    (0.1, 8.875_370_839_817_15e-1),
    (0.5, 4.795_001_221_869_535e-1),
    (1.0, 1.572_992_070_502_851_3e-1),
    (2.0, 4.677_734_981_047_266e-3),
    (3.0, 2.209_049_699_858_544e-5),
    (5.0, 1.537_459_794_428_035e-12),
    (10.0, 2.088_487_583_762_545e-45),
    (20.0, 5.395_865_611_607_901e-176),
    (26.0, 5.663_192_408_856_143e-296),
    (27.0, 5.237_05e-319),
];

#[test]
fn test_erfcx_full_domain_reference() {
    for &(x, expected) in &ERFCX_REF {
        let got = erfcx(x);
        let rel = (got - expected).abs() / expected.abs();
        // For x < -6.1, 2 * exp(x^2) amplifies the 0.5-ULP rounding of x * x by O(x^2 * eps).
        let rel_tol = if x < -6.1 { 1e-13 } else { 1e-14 };
        assert!(
            rel < rel_tol,
            "erfcx({}) = {:.17e}, expected {:.17e}, rel_err = {:.3e}",
            x,
            got,
            expected,
            rel
        );
    }
}

#[test]
fn test_erf_full_domain_reference() {
    for &(x, expected) in &ERF_REF {
        let got = erf(x);
        let tol = f64::EPSILON + 1e-14 * expected.abs();
        let diff = (got - expected).abs();
        assert!(
            diff <= tol,
            "erf({}) = {:.17e}, expected {:.17e}, diff = {:.3e}",
            x,
            got,
            expected,
            diff
        );
    }
}

#[test]
fn test_erfc_full_domain_reference() {
    for &(x, expected) in &ERFC_REF {
        let got = erfc(x);
        // For large z (e.g. z = 26, 27), (-z^2 + sum) rounds at the scale of z^2,
        // so relative error scales with O(z^2 * eps) (~1e-12 at z=27).
        let rel_tol = if x > 10.0 { 1e-12 } else { 1e-14 };
        let rel = (got - expected).abs() / expected.abs();
        assert!(
            rel < rel_tol,
            "erfc({}) = {:.17e}, expected {:.17e}, rel_err = {:.3e}",
            x,
            got,
            expected,
            rel
        );
    }
}

#[test]
fn test_error_functions_special_and_boundary_values() {
    // NaN propagation
    assert!(erf(f64::NAN).is_nan());
    assert!(erfc(f64::NAN).is_nan());
    assert!(erfcx(f64::NAN).is_nan());
    assert!(inverf(f64::NAN).is_nan());
    assert!(inverfc(f64::NAN).is_nan());

    // Infinities
    assert_eq!(erf(f64::INFINITY), 1.0);
    assert_eq!(erf(f64::NEG_INFINITY), -1.0);
    assert_eq!(erfc(f64::INFINITY), 0.0);
    assert_eq!(erfc(f64::NEG_INFINITY), 2.0);
    assert_eq!(erfcx(f64::INFINITY), 0.0);
    assert_eq!(erfcx(f64::NEG_INFINITY), f64::INFINITY);

    // Tail underflow / overflow boundaries
    assert_eq!(erfc(28.0), 0.0);
    assert_eq!(erfc(100.0), 0.0);
    assert!(erfc(27.0) > 0.0);
    assert_eq!(erfcx(-27.0), f64::INFINITY);
    assert!(erfcx(-26.6).is_finite());

    // Exact zeros
    assert_eq!(erf(0.0), 0.0);
    assert_eq!(erf(-0.0), 0.0);
    assert_eq!(erfc(0.0), 1.0);
    assert_eq!(erfc(-0.0), 1.0);
    assert_eq!(erfcx(0.0), 1.0);
    assert_eq!(erfcx(-0.0), 1.0);
}

#[test]
fn test_erfc_erfcx_consistency_and_symmetry() {
    // Check symmetry erf(-x) == -erf(x), erfc(-x) == 2 - erfc(x),
    // and cross-consistency erfcx(x) * exp(-x^2) ~= erfc(x) across all regimes.
    let mut prev_erfc = 2.0;
    let mut prev_erfcx = f64::INFINITY;
    for i in 0..=2000 {
        let x = i as f64 * 0.0125; // [0, 25]
        let ef_pos = erf(x);
        let ef_neg = erf(-x);
        assert_eq!(ef_pos, -ef_neg, "odd symmetry failed at x={}", x);

        let ec_pos = erfc(x);
        let ec_neg = erfc(-x);
        assert_eq!(ec_neg, 2.0 - ec_pos, "erfc symmetry failed at x={}", x);
        assert!(ec_pos <= prev_erfc, "erfc not monotone at x={}", x);
        prev_erfc = ec_pos;

        let ex = erfcx(x);
        assert!(ex <= prev_erfcx, "erfcx not monotone at x={}", x);
        prev_erfcx = ex;

        let from_erfcx = ex * (-x * x).exp();
        if ec_pos > 1e-300 {
            let rel = (from_erfcx - ec_pos).abs() / ec_pos;
            assert!(
                rel < 1e-12,
                "erfcx/erfc mismatch at x={}: erfc={:.17e}, erfcx*exp(-x^2)={:.17e}, rel={:.3e}",
                x,
                ec_pos,
                from_erfcx,
                rel
            );
        }
    }
}

#[test]
fn test_erfcx_branch_continuity() {
    // Verify smooth continuity across every internal branch boundary of erfcx.
    let boundaries: [f64; 13] = [
        -6.1, -0.125, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 23.2, 150.0, 6.9e7,
    ];
    for &b in &boundaries {
        let lo = f64::from_bits(b.to_bits().wrapping_sub(1));
        let hi = f64::from_bits(b.to_bits().wrapping_add(1));
        let v_lo = erfcx(lo);
        let v_mid = erfcx(b);
        let v_hi = erfcx(hi);
        let rel_lo = (v_mid - v_lo).abs() / v_mid.abs();
        let rel_hi = (v_hi - v_mid).abs() / v_mid.abs();
        assert!(
            rel_lo < 1e-12 && rel_hi < 1e-12,
            "discontinuity at x={}: lo={:.17e}, mid={:.17e}, hi={:.17e}",
            b,
            v_lo,
            v_mid,
            v_hi
        );
    }
}

#[test]
fn test_inverf_and_inverfc_roundtrip() {
    for &x in &[-3.0, -1.5, -0.5, -1e-4, 0.0, 1e-4, 0.5, 1.5, 3.0] {
        let p = erf(x);
        let x_back = inverf(p);
        // Near |erf(x)| ~= 1, 1 - erf(x) cancels ~16 bits at |x| = 3.
        let tol = if x.abs() > 2.0 { 1e-11 } else { 1e-14 };
        assert!(
            (x_back - x).abs() < tol * (1.0 + x.abs()),
            "inverf(erf({})) = {:.17e}",
            x,
            x_back
        );

        let q = erfc(x);
        let x_back_c = inverfc(q);
        let tol_c = if x < -2.0 { 1e-11 } else { 1e-14 };
        assert!(
            (x_back_c - x).abs() < tol_c * (1.0 + x.abs()),
            "inverfc(erfc({})) = {:.17e}",
            x,
            x_back_c
        );
    }
}
