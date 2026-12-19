package cas

import n "../num"

// numeric evaluates an expression on a common outward-rounded integer grid.
//
// Mathematical definition:
//   A valid result contains the real value of a in units of 1/scale.
//
// Input parameters:
//   - a: Symbolic expression.
//   - scale: Positive grid units per unit of real value.
//   - variable: Optional free variable for interval substitution.
//   - argument: Enclosure for the free variable.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
numeric :: proc(a: E, scale: n.Z, variable: E = nil, argument := n.Ball{}) -> n.Ball {
	if a == variable { return argument }
	one := n.point(scale)
	#partial switch a.kind {
	case .Number:
		return n.enclosure(a.value, scale)
	case .Symbol:
		if a.name == "pi" { return n.b_pi(scale) }
		if a.name == "e" { return n.b_exp(one, scale) }
	case .Sum, .Product:
		r := one if a.kind == .Product else n.point(n.Z{})
		for f in a.args {
			b := numeric(f, scale, variable, argument)
			if !b.valid { return {} }
			if a.kind == .Product { r = n.b_mul(r, b, scale) } else { r = n.b_add(r, b) }
		}
		return r
	case .Power:
		b := numeric(a.args[0], scale, variable, argument)
		if !b.valid { return {} }
		p := a.args[1]
		if p.kind == .Number && n.one(p.value.n) && n.small(p.value.d, 0, 2) == 2 { return n.b_sqrt(b, scale) }
		if k := small(p, 100001); k != 100001 {
			return n.b_power(b, k, scale)
		}
		t := numeric(p, scale, variable, argument)
		if t.valid { return n.b_exp(n.b_mul(t, n.b_ln(b, scale), scale), scale) }
	case .Call:
		if is_call(a, "rootof", 2) || is_call(a, "logsum", 3) {
			return real_algebraic_value(a, scale, variable, argument)
		}
		if len(a.args) != 1 { return {} }
		x := numeric(a.args[0], scale, variable, argument)
		if !x.valid { return {} }
		switch a.name {
		case "exp":
			return n.b_exp(x, scale)
		case "ln":
			return n.b_ln(x, scale)
		case "sin", "cos":
			return n.b_trig(x, a.name == "cos", scale)
		case "tan":
			return n.b_div(n.b_trig(x, false, scale), n.b_trig(x, true, scale), scale)
		case "atan":
			return n.b_atan(x, scale)
		case "asinh":
			s := n.b_sqrt(n.b_add(one, n.b_mul(x, x, scale)), scale)
			if x.hi.negative { return n.b_neg(n.b_ln(n.b_sub(s, x), scale)) }
			return n.b_ln(n.b_add(s, x), scale)
		case "asin", "acos":
			r := n.b_sqrt(n.b_sub(one, n.b_mul(x, x, scale)), scale)
			t := n.b_atan(n.b_div(x, r, scale), scale)
			return t if a.name == "asin" else n.b_sub(n.b_div_int(n.b_pi(scale), 2), t)
		case "sinh", "cosh", "tanh":
			e := n.b_exp(x, scale)
			inv := n.b_div(one, e, scale)
			if a.name == "tanh" { return n.b_div(n.b_sub(e, inv), n.b_add(e, inv), scale) }
			return n.b_div_int(n.b_add(e, inv) if a.name == "cosh" else n.b_sub(e, inv), 2)
		case "abs":
			if n.contains_zero(x) { return {n.Z{}, n.b_max(x), true} }
			return n.b_neg(x) if x.hi.negative else x
		case "sign":
			if x.hi.negative { return n.b_neg(one) }
			if !x.lo.negative && !n.zero(x.lo) { return one }
			if n.zero(x.lo) && n.zero(x.hi) { return n.point(n.Z{}) }
			return {}
		}
	}
	return {}
}

// numeric_command prints certified endpoints or a decimal on which both rounded endpoints agree.
//
// Mathematical definition:
//   A rounded digit string is accepted only if both endpoints agree at the target precision.
//
// Input parameters:
//   - name: Operation or function name.
//   - args: Ordered argument expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
numeric_command :: proc(name: string, args: []E) -> E {
	if name != "N" && name != "evalf" && name != "approx" && name != "ball" { return nil }
	if len(args) < 1 || len(args) > 2 { return fail("expected N(expression, decimal_places)") }
	places := engine().precision
	if len(args) == 2 { places = small(args[1], -1, work_limit(.digits)) }
	if places < 0 ||
	   places > work_limit(.digits) { return fail("expected nonnegative decimal places within :limit digits") }
	for guard in ([4]int{10, 24, 64, 160}) {
		scale := n.power(n.integer(10), places + guard)
		b := numeric(args[0], scale)
		if !b.valid { continue }
		divisor := n.power(n.integer(10), guard)
		if name == "ball" {
			l := n.decimal(n.directed(b.lo, divisor, .Down), places)
			h := n.decimal(n.directed(b.hi, divisor, .Up), places)
			return intern(.Decimal, cat("[", l, ", ", h, "]"))
		}
		l, r := n.directed(b.lo, divisor, .Nearest), n.directed(b.hi, divisor, .Nearest)
		if n.compare(l, r) == 0 { return intern(.Decimal, n.decimal(l, places)) }
	}
	return fail("could not certify requested precision for this real expression")
}
