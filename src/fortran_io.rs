//! Output helpers that mimic the FORTRAN `Ew.d` format used in the
//! `Write` statements of `mc.f` and `sample.f`.

/// Format a float like FORTRAN `E20.10`: width 20, 10 decimal places,
/// normalized mantissa in [0.1, 1) and a two-digit signed exponent,
/// e.g. `1.0` -> `"    0.1000000000E+01"`.
pub fn fmt_e20(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x:>20}");
    }
    let core = if x == 0.0 {
        "0.0000000000E+00".to_string()
    } else {
        let neg = x < 0.0;
        let a = x.abs();
        // Rust's {:e} gives d.ddddddddd e<exp> (10 significant digits);
        // FORTRAN's E20.10 gives 0.dddddddddd E<exp+1> (also 10 digits).
        let s = format!("{a:.9e}");
        let (mant, exp) = s.split_once('e').unwrap();
        let exp: i32 = exp.parse().unwrap();
        let digits: String = mant.chars().filter(|c| *c != '.').collect();
        let fexp = exp + 1;
        let core = format!(
            "0.{digits}E{}{:02}",
            if fexp < 0 { '-' } else { '+' },
            fexp.abs()
        );
        if neg {
            format!("-{core}")
        } else {
            core
        }
    };
    format!("{core:>20}")
}

#[cfg(test)]
mod tests {
    use super::fmt_e20;

    #[test]
    fn matches_fortran_examples() {
        assert_eq!(fmt_e20(1.0), "    0.1000000000E+01");
        assert_eq!(fmt_e20(-0.5), "   -0.5000000000E+00");
        assert_eq!(fmt_e20(0.7), "    0.7000000000E+00");
        assert_eq!(fmt_e20(123.456), "    0.1234560000E+03");
        assert_eq!(fmt_e20(1.0e-5), "    0.1000000000E-04");
        assert_eq!(fmt_e20(0.0), "    0.0000000000E+00");
        assert_eq!(fmt_e20(-2.5), "   -0.2500000000E+01");
        assert_eq!(fmt_e20(7.5), "    0.7500000000E+01");
    }

    #[test]
    fn rounding_renormalizes_the_mantissa() {
        // 9.99999999999 rounds to 10.0 at 10 decimals.
        let s = fmt_e20(9.99999999999);
        assert_eq!(s, "    0.1000000000E+02");
    }

    #[test]
    fn total_width_is_always_20() {
        for x in [0.0, 1.0, -123.456, 1e-5, 9.99999999999, 1e30] {
            assert_eq!(fmt_e20(x).len(), 20);
        }
    }
}
