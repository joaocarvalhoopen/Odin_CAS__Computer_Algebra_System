package cas

import n "../num"

// trig_arguments recognizes a rational function of commensurate circular functions of x.
//
// Mathematical definition:
//   Record slopes k for circular functions of k*x over Q.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - nodes: Trigonometric subexpressions.
//   - slopes: Rational angular frequencies.
//
// Output parameters:
//   nodes and slopes receive the recognized pairs.
//
// Return values:
//   True if the stated condition holds, false otherwise.
trig_arguments :: proc(a, x: E, nodes, slopes: ^[dynamic]E) -> bool {
	if a.kind == .Number { return true }
	if a.kind == .Sum || a.kind == .Product {
		for f in a.args {
			if !trig_arguments(f, x, nodes, slopes) {
				return false
			}
		}
		return true
	}
	if a.kind == .Power && integer_arg(a.args[1]) { return trig_arguments(a.args[0], x, nodes, slopes) }
	if a.kind != .Call || len(a.args) != 1 { return false }
	switch a.name {
	case "sin", "cos", "tan", "cot", "sec", "csc":
	case:
		return false
	}
	slope := linear_slope(a.args[0], x)
	if slope == nil || slope.kind != .Number || mul(slope, x) != a.args[0] { return false }
	append(nodes, a); append(slopes, slope)
	return true
}

// half_angle_pair takes real and imaginary parts of (1+i*t)^(2*k)/(1+t^2)^k.
//
// Mathematical definition:
//   For t=tan(theta/2), exp(i*theta)=(1+i*t)^2/(1+t^2).
//
// Input parameters:
//   - t: Symbolic expression.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Sine and cosine of k*theta.
half_angle_pair :: proc(t: E, k: int) -> (E, E) {
	m := abs(k)
	sine, cosine := zeros(2 * m + 1), zeros(2 * m + 1)
	for j in 0 ..= 2 * m {
		v := choose(2 * m, j)
		if (j / 2) % 2 == 1 { v = n.neg(v) }
		if j % 2 == 0 { cosine[j] = n.whole(v) } else {
			if k < 0 { v = n.neg(v) }
			sine[j] = n.whole(v)
		}
	}
	den := powi(add(int_e(1), powi(t, 2)), m)
	return div_e(from_poly(sine, t), den), div_e(from_poly(cosine, t), den)
}

// trig_integral changes a rational trigonometric integral to a rational differential in tan(unit*x/2).
//
// Mathematical definition:
//   With t=tan(unit*x/2), dx=2*dt/(unit*(1+t^2)).
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   An exact primitive or nil when the substitution does not apply.
trig_integral :: proc(f, x: E) -> E {
	nodes, slopes: [dynamic]E
	if !trig_arguments(f, x, &nodes, &slopes) || len(nodes) == 0 { return nil }
	if f.kind == .Call {
		if v := primitive_table(f, f.args[0]); v != nil { return div_e(v, slopes[0]) }
	}
	num, den := n.Z{}, n.integer(1)
	for d in slopes { num = n.gcd(num, d.value.n); den = n.lcm(den, d.value.d) }
	unit := number(n.ratio(num, den))
	t := sym("_tangent")
	if t == x { t = sym("_tangent1") }
	replacements := make([]E, len(nodes))
	for e, j in nodes {
		k := small(div_e(slopes[j], unit), 0, 16)
		if k == 0 { return nil }
		s, c := half_angle_pair(t, k)
		switch e.name {
		case "sin":
			replacements[j] = s
		case "cos":
			replacements[j] = c
		case "tan":
			replacements[j] = div_e(s, c)
		case "cot":
			replacements[j] = div_e(c, s)
		case "sec":
			replacements[j] = powi(c, -1)
		case "csc":
			replacements[j] = powi(s, -1)
		}
	}
	jacobian := div_e(int_e(2), mul(unit, add(int_e(1), powi(t, 2))))
	u := mul(jacobian, substitute_many(f, nodes[:], replacements))
	v, _ := risch_integrate(cancel(u, t), t)
	if v == nil { return nil }
	return subst(v, t, unary("tan", mul(rat(1, 2), unit, x)))
}
