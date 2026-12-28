use puruspe::dawson;

// Accuracy tolerance. `dawson` documents ~2e-7; the differential grid below
// agrees with mpmath to better than 6e-8.
const TOL: f64 = 1e-7;

#[test]
fn dawson_test() {
    let expected = 0.13818492867352312; // From Wolfram|Alpha
    let res = dawson(0.14);
    dbg!(expected, res);
    assert!((expected - res).abs() < TOL); // Verify accuracy.
}

// Series branch (|x| < 0.2): the Maclaurin approximation must stay correct.
// Oracle: mpmath D(x) = sqrt(pi)/2 * exp(-x^2) * erfi(x) at dps 40.
#[test]
fn dawson_series_branch_test() {
    let cases = [
        (0.0, 0.0),
        (0.05, 0.049916749940476193),
        (0.1, 0.099335992397852861),
        (0.14, 0.13818492867352313),
        (0.19, 0.18549268702269875),
        (0.199, 0.19382855517484729),
        (-0.1, -0.099335992397852861),
    ];
    for (x, expected) in cases {
        let res = dawson(x);
        println!("dawson({x}) = {res:.17e}  expected {expected:.17e}");
        assert!(
            (res - expected).abs() < TOL,
            "series branch wrong at x={}",
            x
        );
    }
}

// Exponential-sum branch (|x| >= 0.2), which was previously wrong for every
// argument (wrong sign near x=0.5, orders of magnitude off at x=10). Covers the
// branch boundary, the sign-flip region, the asymptotic tail, and negatives.
#[test]
fn dawson_exp_sum_branch_test() {
    let cases = [
        (0.2, 0.19475103336802805),
        (0.201, 0.19567275321979942),
        (0.25, 0.23983916356289821),
        (0.3, 0.28263166502131193),
        (0.5, 0.4244363835020223),
        (0.7, 0.51050405755923178),
        (1.0, 0.53807950691276842),
        (1.5, 0.42824907108539863),
        (2.0, 0.30134038892379197),
        (3.0, 0.17827103061055829),
        (5.0, 0.10213407442427684),
        (8.0, 0.063000198707553388),
        (10.0, 0.050253847187598528),
        (-0.3, -0.28263166502131193),
        (-0.5, -0.4244363835020223),
        (-1.0, -0.53807950691276842),
        (-2.0, -0.30134038892379197),
        (-5.0, -0.10213407442427684),
    ];
    for (x, expected) in cases {
        let res = dawson(x);
        println!("dawson({x}) = {res:.17e}  expected {expected:.17e}");
        assert!(
            (res - expected).abs() < TOL,
            "exp-sum branch wrong at x={}",
            x
        );
    }
}

// Dawson's integral is odd: D(-x) = -D(x). Exercises both branches together.
#[test]
fn dawson_odd_symmetry_test() {
    for x in [0.05, 0.14, 0.2, 0.5, 1.0, 3.0, 7.5] {
        let a = dawson(x);
        let b = dawson(-x);
        println!("dawson({x}) = {a:.17e}, dawson({}) = {b:.17e}", -x);
        assert!((a + b).abs() < 1e-15, "not odd at x={}", x);
    }
}
