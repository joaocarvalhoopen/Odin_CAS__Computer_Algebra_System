package cas

// cubic solves x^3+a*x^2+b*x+c by Cardano or the real three-angle formula.
// Its first entry is real and is the largest root when three distinct real roots exist.
//
// Mathematical definition:
//   Substitute x = y-a/3, giving y^3+p*y+q = 0.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//   - c: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
cubic :: proc(a, b, c: E) -> []E {
	third := rat(1, 3)
	shift := mul(a, third)
	p := sub(b, mul(third, powi(a, 2)))
	q := add(mul(rat(2, 27), powi(a, 3)), minus(mul(shift, b)), c)
	half := mul(rat(1, 2), q)
	d := add(powi(half, 2), powi(mul(third, p), 3))
	roots := make([]E, 3)
	if negative(d) {
		h := sqrt_e(mul(rat(-1, 3), p))
		theta := mul(third, unary("acos", div_e(minus(half), powi(h, 3))))
		for &v, k in roots {
			angle := sub(theta, mul(rat(2 * k, 3), sym("pi")))
			v = sub(mul(int_e(2), h, unary("cos", angle)), shift)
		}
		return roots
	}
	u: E
	if positive(half) { u = minus(pow(add(half, sqrt_e(d)), third)) } else { u = pow(sub(sqrt_e(d), half), third) }
	if is_int(u, 0) {
		for &v in roots { v = minus(shift) }
		return roots
	}
	v := div_e(minus(p), mul(int_e(3), u))
	total := add(u, v)
	roots[0] = sub(total, shift)
	re := sub(mul(rat(-1, 2), total), shift)
	im := mul(rat(1, 2), sym("i"), sqrt_e(int_e(3)), sub(u, v))
	roots[1], roots[2] = add(re, im), sub(re, im)
	return roots
}

// quartic depresses a monic quartic and splits it into quadratics with Ferrari's resolvent.
//
// Mathematical definition:
//   Substitute x = y-a/4, then solve w*(p+w)^2-4*r*w = q^2.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//   - c: Symbolic expression.
//   - d: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
quartic :: proc(a, b, c, d: E) -> []E {
	shift := mul(a, rat(1, 4))
	p := sub(b, mul(rat(3, 8), powi(a, 2)))
	q := add(c, mul(rat(-1, 2), a, b), mul(rat(1, 8), powi(a, 3)))
	r := add(d, minus(mul(shift, c)), mul(powi(shift, 2), b), mul(int_e(-3), powi(shift, 4)))
	roots: [dynamic]E
	if is_int(q, 0) {
		for z in quadratic(int_e(1), p, r) {
			h := sqrt_e(z)
			append(&roots, sub(minus(h), shift), sub(h, shift))
		}
	} else {
		// With w = s^2, (y^2+s*y+t)*(y^2-s*y+u) gives w*(p+w)^2 - 4*r*w = q^2.
		b1, b2, b3 := mul(int_e(2), p), sub(powi(p, 2), mul(int_e(4), r)), minus(powi(q, 2))
		w: E
		if b1.kind == .Number && b2.kind == .Number && b3.kind == .Number {
			res := Poly{b3.value, b2.value, b1.value, int_e(1).value}
			if z, ok := rational_root(res); ok {
				w = number(z)
			}
		}
		if w == nil || negative(w) { w = cubic(b1, b2, b3)[0] }
		s := sqrt_e(w)
		for sign in ([2]int{1, -1}) {
			h := mul(int_e(sign), s)
			t := mul(rat(1, 2), sub(add(p, w), div_e(q, h)))
			for y in quadratic(int_e(1), h, t) { append(&roots, sub(y, shift)) }
		}
	}
	return roots[:]
}
