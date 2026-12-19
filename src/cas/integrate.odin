package cas

import n "../num"

// log_abs builds the real logarithm of the magnitude for a primitive on each regular interval.
//
// Mathematical definition:
//   ln(|a|) has derivative a'/a away from real zeros.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
log_abs :: proc(a: E) -> E { return unary("ln", unary("abs", a)) }

// primitive_table looks up a primitive with respect to the inner argument u.
//
// Mathematical definition:
//   A recognized primitive G satisfies dG/du = f.
//
// Input parameters:
//   - f: Symbolic expression.
//   - u: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
primitive_table :: proc(f, u: E) -> E {
	one := int_e(1)
	if f == u { return mul(rat(1, 2), powi(u, 2)) }
	if f.kind == .Power && f.args[0] == u {
		p := f.args[1]
		if is_int(p, -1) { return log_abs(u) }
		h := add(p, one)
		return div_e(pow(u, h), h)
	}
	if f.kind == .Power && f.args[1] == u { return div_e(f, unary("ln", f.args[0])) }
	if f.kind != .Call || len(f.args) != 1 || f.args[0] != u { return nil }
	switch f.name {
	case "exp":
		return f
	case "sin":
		return minus(unary("cos", u))
	case "cos":
		return unary("sin", u)
	case "tan":
		return minus(log_abs(unary("cos", u)))
	case "cot":
		return log_abs(unary("sin", u))
	case "sinh":
		return unary("cosh", u)
	case "cosh":
		return unary("sinh", u)
	case "tanh":
		return unary("ln", unary("cosh", u))
	case "ln":
		return sub(mul(u, f), u)
	case "atan":
		return sub(mul(u, f), mul(rat(1, 2), unary("ln", add(one, powi(u, 2)))))
	case "asin":
		return add(mul(u, f), sqrt_e(sub(one, powi(u, 2))))
	case "acos":
		return sub(mul(u, f), sqrt_e(sub(one, powi(u, 2))))
	case "abs":
		return mul(rat(1, 2), u, f)
	case "sign":
		return unary("abs", u)
	}
	return nil
}

// linear_slope extracts a nonzero constant derivative of an affine argument.
//
// Mathematical definition:
//   Return b for u = b*x+c with nonzero b independent of x.
//
// Input parameters:
//   - u: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
linear_slope :: proc(u, x: E) -> E {
	d := derivative(u, x)
	if is_int(d, 0) || !free(d, x) || d == engine().bad { return nil }
	return d
}

// subst_integral recognizes a constant multiple of g'(x)*f(g(x)).
//
// Mathematical definition:
//   The integral of c*g'(x)*f(g(x)) is c*F(g(x)) where F' = f.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
subst_integral :: proc(a, x: E) -> E {
	factors := flatten(.Product, {a})
	for f, i in factors {
		u: E
		if f.kind == .Call && len(f.args) == 1 { u = f.args[0] } else if f.kind == .Power {
			if free(f.args[1], x) { u = f.args[0] } else if free(f.args[0], x) { u = f.args[1] } else { continue }
		} else { continue }
		if free(u, x) { continue }
		g := primitive_table(f, u)
		if g == nil { continue }
		d := derivative(u, x)
		if is_int(d, 0) || d == engine().bad { continue }
		// Remove the matched factor structurally, including noninteger
		// powers with parameters for which division would preserve a branch.
		r := div_e(mul(product(factors[:i]), product(factors[i + 1:])), d)
		if free(r, x) && r != engine().bad { return mul(r, g) }
	}
	return nil
}

// quadratic_integral integrates (a*x+b)/(x^2+c*x+d)^k by completing the square.
//
// Mathematical definition:
//   Complete the denominator square and reduce its positive integral power by recurrence.
//
// Input parameters:
//   - top: Polynomial in ascending coefficient order.
//   - bot: Polynomial in ascending coefficient order.
//   - k: Integer parameter.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
quadratic_integral :: proc(top, bot: Poly, k: int, x: E) -> E {
	h := n.times(bot[1], n.frac(1, 2))
	d := n.minus(bot[0], n.times(h, h))
	if n.zero(d.n) { return nil }
	t := add(x, number(h))
	q := from_poly(bot, x)
	a, b := coeff(top, 1), coeff(top, 0)
	logterm := log_abs(q)
	if !d.n.negative { logterm = unary("ln", q) }
	if k > 1 { logterm = mul(rat(1, 1 - k), powi(q, 1 - k)) }
	v := mul(number(n.times(a, n.frac(1, 2))), logterm)
	scale := number(n.minus(b, n.times(a, h)))
	if is_int(scale, 0) { return v }
	j: E
	if d.n.negative {
		s := sqrt_e(number(n.opposite(d)))
		j = div_e(log_abs(div_e(sub(t, s), add(t, s))), mul(int_e(2), s))
	} else {
		s := sqrt_e(number(d))
		j = div_e(unary("atan", div_e(t, s)), s)
	}
	for i in 2 ..= k {
		j = div_e(add(div_e(t, powi(q, i - 1)), mul(int_e(2 * i - 3), j)), mul(int_e(2 * i - 2), number(d)))
	}
	return add(v, mul(scale, j))
}

// rational_integral integrates the polynomial quotient and local partial fractions.
//
// Mathematical definition:
//   Integrate the polynomial quotient and local proper fractions over real regular intervals.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - q: Polynomial in ascending coefficient order.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
rational_integral :: proc(p, q: Poly, x: E) -> E {
	whole, rem := p_divmod(p, q)
	terms: [dynamic]E
	for c, i in whole {
		if !n.zero(c.n) { append(&terms, mul(number(n.divide(c, n.q(i + 1))), powi(x, i + 1))) }
	}
	if len(rem) == 0 { return sum(terms[:]) }
	for f in factors(q) {
		if len(f.p) > 3 { return nil }
		m := p_one()
		for _ in 0 ..< f.power { m = p_mul(m, f.p) }
		inv := inverse_mod_poly(p_quo(q, m), m)
		_, t := p_divmod(p_mul(rem, inv), m)
		for j := f.power; j > 0; j -= 1 {
			w, r := p_divmod(t, f.p)
			t = w
			if len(r) == 0 { continue }
			if len(f.p) == 2 {
				u := from_poly(f.p, x)
				append(&terms, mul(number(r[0]), primitive_table(powi(u, -j), u)))
			} else {
				val := quadratic_integral(r, f.p, j, x)
				if val == nil { return nil }
				append(&terms, val)
			}
		}
	}
	return sum(terms[:])
}

// by_parts handles a polynomial times an affine exponential, sine or cosine.
//
// Mathematical definition:
//   Integral of u*v' equals u*v minus integral of u'*v.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - depth: Current recursion depth.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
by_parts :: proc(a, x: E, depth: int) -> E {
	if a.kind != .Product || depth > 32 { return nil }
	for f in a.args {
		if !(is_call(f, "exp", 1) || is_call(f, "sin", 1) || is_call(f, "cos", 1)) { continue }
		u := f.args[0]
		d := linear_slope(u, x)
		if d == nil { continue }
		p := div_e(a, f)
		if is_call(f, "exp", 1) && (is_call(p, "sin", 1) || is_call(p, "cos", 1)) {
			b := linear_slope(p.args[0], x)
			if b == nil { continue }
			y := sub(mul(d, p), derivative(p, x))
			return div_e(mul(f, y), add(powi(d, 2), powi(b, 2)))
		}
		poly, ok := polynomial(p, x)
		if !ok || len(poly) < 2 || len(poly) > 25 { continue }
		g := div_e(primitive_table(f, u), d)
		r := antiderivative(mul(derivative(p, x), g), x, depth + 1)
		if r != nil { return sub(mul(p, g), r) }
	}
	return nil
}

// antiderivative combines linearity, substitution, parts and exact rational integration.
//
// Mathematical definition:
//   A returned primitive has derivative a on its regular domain, up to an additive constant.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - depth: Current recursion depth.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
antiderivative :: proc(a, x: E, depth: int) -> E {
	if depth > 32 || engine().err != "" || a == engine().bad { return nil }
	if free(a, x) { return mul(a, x) }
	if a == x { return primitive_table(a, x) }
	if a.kind == .Sum {
		v := make([]E, len(a.args))
		for t, i in a.args {
			v[i] = antiderivative(t, x, depth + 1)
			if v[i] == nil { return nil }
		}
		return sum(v)
	}
	if a.kind == .Product {
		c, t := int_e(1), int_e(1)
		for f in a.args {
			if free(f, x) {
				c = mul(c, f)
			} else {
				t = mul(t, f)
			}
		}
		if !is_int(c, 1) {
			v := antiderivative(t, x, depth + 1)
			if v != nil { return mul(c, v) }
			return nil
		}
	}
	if a.kind == .Power && is_int(a.args[1], 2) {
		f := a.args[0]
		if is_call(f, "sin", 1) || is_call(f, "cos", 1) {
			b := linear_slope(f.args[0], x)
			if b != nil {
				s := -1 if f.name == "sin" else 1
				return add(mul(rat(1, 2), x), div_e(mul(rat(s, 4), unary("sin", mul(int_e(2), f.args[0]))), b))
			}
		}
	}
	if v := subst_integral(a, x); v != nil {
		return v
	}
	if v := by_parts(a, x, depth); v != nil {
		return v
	}
	p, q, ok := rational_parts(a, x)
	if ok { return rational_integral(p, q, x) }
	return nil
}

// regular_on verifies a conservative set of continuity conditions over a finite interval.
//
// Mathematical definition:
//   A sufficient proof that the expression is continuous on the closed interval.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - lo: Lower endpoint or first index.
//   - hi: Upper endpoint or last index.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
regular_on :: proc(a, x: E, lo, hi: n.Q) -> bool {
	if free(a, x) || a == x { return true }
	if a.kind == .Call {
		switch a.name {
		case "sin", "cos", "sinh", "cosh", "exp", "atan", "tanh", "abs":
		case "ln":
			if len(a.args) != 1 { return false }
			p, ok := polynomial(a.args[0], x)
			if !ok || root_count(p, lo, hi) > 0 || n.cmp(p_eval(p, lo), n.q(0)) <= 0 { return false }
		case:
			return false
		}
	}
	if a.kind == .Power {
		if a.args[1].kind != .Number { return a.args[0] == sym("e") && regular_on(a.args[1], x, lo, hi) }
		ex := a.args[1].value
		if ex.n.negative || !n.one(ex.d) {
			p, ok := polynomial(a.args[0], x)
			if !ok || len(p) == 0 { return false }
			count := root_count(p, lo, hi)
			if !n.one(ex.d) {
				if n.cmp(p_eval(p, lo), n.q(0)) < 0 || n.cmp(p_eval(p, hi), n.q(0)) < 0 { return false }
				if !ex.n.negative && len(p) <= 2 { return true }
			}
			if count > 0 { return false }
		}
	}
	for t in a.args {
		if !regular_on(t, x, lo, hi) {
			return false
		}
	}
	return true
}

// entire_real proves regularity at every finite real point for a restricted expression grammar.
//
// Mathematical definition:
//   A sufficient proof of continuity for finite real arguments.
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
entire_real :: proc(f, x: E) -> bool {
	if f == x || free(f, x) { return f != engine().bad }
	#partial switch f.kind {
	case .Sum, .Product:
	case .Power:
		if !integer_arg(f.args[1]) || negative(f.args[1]) { return false }
	case .Call:
		switch f.name {
		case "sin", "cos", "sinh", "cosh", "exp", "atan", "abs":
		case:
			return false
		}
	case:
		return false
	}
	for a in f.args {
		if !entire_real(a, x) {
			return false
		}
	}
	return true
}

// integrate_command guards definite integrals against poles before taking endpoint differences.
//
// Mathematical definition:
//   Evaluate F(hi)-F(lo) only for supported intervals and regular endpoints.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
integrate_command :: proc(name: string, a: []E) -> E {
	if name == "risch" {
		if len(a) != 2 || a[1].kind != .Symbol { return fail("expected risch(f,x)") }
		if v := trig_integral(a[0], a[1]); v != nil { return v }
		if v := radical_integral(a[0], a[1]); v != nil { return v }
		if v := parameter_moment(a[0], a[1]); v != nil { return v }
		if v, decided := binomial_integral(a[0], a[1]); decided {
			if v != nil { return v }
			return call("non_elementary", ..a)
		}
		if first_kind_obstruction(a[0], a[1]) { return call("non_elementary", ..a) }
		v, decided := risch_integrate(a[0], a[1])
		if v != nil { return v }
		if decided { return call("non_elementary", ..a) }
		if simple := antiderivative(a[0], a[1], 0); simple != nil { return simple }
		return call("risch", ..a)
	}
	if name != "integrate" && name != "integral" && name != "int" { return nil }
	if (len(a) != 2 && len(a) != 4) ||
	   a[1].kind != .Symbol { return fail("expected integrate(f,x) or integrate(f,x,lo,hi)") }
	f, x := a[0], a[1]
	if f == engine().bad { return f }
	if len(a) == 4 {
		lo, hi := a[2], a[3]
		_, q, ok := rational_parts(f, x)
		if lo.kind == .Number && hi.kind == .Number {
			if f.kind == .Power &&
			   f.args[0] == x &&
			   f.args[1].kind == .Number &&
			   negative(f.args[1]) &&
			   !negative(lo) &&
			   !negative(hi) &&
			   (is_int(lo, 0) || is_int(hi, 0)) {
				if n.cmp(f.args[1].value, n.q(-1)) <= 0 { return sym("divergent") }
				g := primitive_table(f, x)
				return sub(at(g, x, hi), at(g, x, lo))
			}
			if ok && root_count(q, lo.value, hi.value) > 0 { return sym("divergent") }
			if !ok && !regular_on(f, x, lo.value, hi.value) && !quadratic_endpoints(f, x, lo.value, hi.value) {
				return call("integrate", ..a)
			}
		} else if !ok || len(q) > 1 {
			if entire_real(f, x) && inf_sign(lo) == 0 && inf_sign(hi) == 0 {
				// The integrand is regular on any finite real interval.
			} else if f == unary("exp", minus(x)) && is_int(lo, 0) && hi == sym("infinity") {return int_e(1)
			} else if f == powi(add(int_e(1), powi(x, 2)), -1) &&
			   inf_sign(lo) == -1 &&
			   inf_sign(hi) == 1 {return sym("pi")
			} else { return call("integrate", ..a) }
		} else if inf_sign(lo) != 0 || inf_sign(hi) != 0 { return int_e(0) if is_int(f, 0) else sym("divergent") }
	}
	v := antiderivative(f, x, 0)
	if v == nil && len(a) == 2 { v = trig_integral(f, x) }
	if v == nil { v = radical_integral(f, x) }
	if v == nil { v = parameter_moment(f, x) }
	if v == nil {
		binomial, decided := binomial_integral(f, x)
		if decided && binomial == nil { return call("integrate", ..a) }
		v = binomial
	}
	if v == nil && first_kind_obstruction(f, x) { return call("integrate", ..a) }
	if v == nil { v, _ = risch_integrate(f, x) }
	if v == nil { return call("integrate", ..a) }
	if len(a) == 2 { return v }
	upper, lower := at(v, x, a[3]), at(v, x, a[2])
	if upper == engine().bad || lower == engine().bad { return call("integrate", ..a) }
	return sub(upper, lower)
}
