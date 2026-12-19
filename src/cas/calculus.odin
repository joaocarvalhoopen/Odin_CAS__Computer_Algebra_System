package cas

import n "../num"

// derivative applies linearity, Leibniz and chain rules to a scalar expression.
//
// Mathematical definition:
//   d(f(g(x)))/dx = f'(g(x))*g'(x).
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
derivative :: proc(a, x: E) -> E {
	if a == engine().bad || engine().err != "" { return engine().bad }
	if a == x { return int_e(1) }
	if free(a, x) { return int_e(0) }
	#partial switch a.kind {
	case .List, .Sum, .Relation:
		v := make([]E, len(a.args))
		for t, i in a.args { v[i] = derivative(t, x) }
		return rebuild(a, v)
	case .Product:
		terms: [dynamic]E
		factors := make([]E, len(a.args))
		copy(factors, a.args)
		for f, i in a.args {
			if free(f, x) { continue }
			factors[i] = derivative(f, x)
			append(&terms, product(factors))
			factors[i] = f
		}
		return sum(terms[:])
	case .Power:
		b, p := a.args[0], a.args[1]
		if free(p, x) { return mul(p, pow(b, sub(p, int_e(1))), derivative(b, x)) }
		if free(b, x) { return mul(a, unary("ln", b), derivative(p, x)) }
		return mul(a, add(mul(derivative(p, x), unary("ln", b)), div_e(mul(p, derivative(b, x)), b)))
	case .Call:
		if is_call(a, "rootof", 2) { return implicit_root_derivative(a, x) }
		if is_call(a, "logsum", 3) { return logsum_derivative(a, x) }
		if (a.name == "integrate" || a.name == "integral") &&
		   len(a.args) == 2 &&
		   a.args[1] == x { return a.args[0] }
		if len(a.args) != 1 { return call("diff", a, x) }
		u := a.args[0]
		one := int_e(1)
		f: E
		switch a.name {
		case "exp":
			f = a
		case "ln":
			if is_call(u, "abs", 1) && real_expr(u.args[0]) { return div_e(derivative(u.args[0], x), u.args[0]) }
			f = powi(u, -1)
		case "sin":
			f = unary("cos", u)
		case "cos":
			f = minus(unary("sin", u))
		case "tan":
			f = powi(unary("cos", u), -2)
		case "cot":
			f = minus(powi(unary("sin", u), -2))
		case "sec":
			f = mul(a, unary("tan", u))
		case "csc":
			f = minus(mul(a, unary("cot", u)))
		case "asin", "acos":
			f = div_e(one, sqrt_e(sub(one, powi(u, 2))))
			if a.name == "acos" { f = minus(f) }
		case "atan":
			f = powi(add(one, powi(u, 2)), -1)
		case "sinh":
			f = unary("cosh", u)
		case "cosh":
			f = unary("sinh", u)
		case "tanh":
			f = powi(unary("cosh", u), -2)
		case "asinh":
			f = div_e(one, sqrt_e(add(one, powi(u, 2))))
		case "acosh":
			f = div_e(one, sqrt_e(sub(powi(u, 2), one)))
		case "atanh":
			f = powi(sub(one, powi(u, 2)), -1)
		case "abs":
			f = unary("sign", u)
		case "erf":
			f = div_e(mul(int_e(2), unary("exp", minus(powi(u, 2)))), sqrt_e(sym("pi")))
		case "gamma":
			f = mul(a, unary("digamma", u))
		case "lambert_w":
			f = div_e(a, mul(u, add(one, a)))
		case:
			return call("diff", a, x)
		}
		return mul(f, derivative(u, x))
	}
	return call("diff", a, x)
}

// gradient differentiates one scalar with respect to each specified variable.
//
// Mathematical definition:
//   The i-th component is the partial derivative with respect to vars[i].
//
// Input parameters:
//   - a: Symbolic expression.
//   - vars: Variables in coordinate order.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
gradient :: proc(a: E, vars: []E) -> E {
	v := make([]E, len(vars))
	for x, i in vars { v[i] = derivative(a, x) }
	return list(v)
}

// vector_calc assembles coordinate derivatives into vectors and matrices.
//
// Mathematical definition:
//   A Jacobian has entries d(f_i)/d(x_j). The Hessian is the Jacobian of the gradient.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
vector_calc :: proc(name: string, a, x: E) -> E {
	if x.kind != .List { return fail("expected a list of variables") }
	for v in x.args {
		if v.kind != .Symbol {
			return fail("expected variable names")
		}
	}
	if name == "grad" || name == "gradient" { return gradient(a, x.args) }
	if name == "hessian" { return vector_calc("jacobian", gradient(a, x.args), x) }
	if name == "laplacian" { return vector_calc("divergence", gradient(a, x.args), x) }
	if a.kind != .List { return fail("expected a list of expressions") }
	if name == "jacobian" {
		rows := make([]E, len(a.args))
		for t, i in a.args { rows[i] = gradient(t, x.args) }
		return list(rows)
	}
	if len(a.args) != len(x.args) { return fail("vector and coordinate dimensions differ") }
	v := make([]E, len(x.args))
	if name == "curl" {
		if len(v) != 3 { return fail("curl requires three coordinates") }
		for i in 0 ..< 3 {
			j, k := (i + 1) % 3, (i + 2) % 3
			v[i] = sub(derivative(a.args[k], x.args[j]), derivative(a.args[j], x.args[k]))
		}
		return list(v)
	}
	for t, i in a.args { v[i] = derivative(t, x.args[i]) }
	return sum(v)
}

// at substitutes a point, avoiding repeated evaluation when the variable is absent.
//
// Mathematical definition:
//   Evaluate a at x = point.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - point: Evaluation point.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
at :: proc(a, x, point: E) -> E { return a if free(a, x) else subst(a, x, point) }

// inf_sign recognizes signed infinity.
//
// Mathematical definition:
//   Signs of plus and minus infinity are 1 and -1. All other inputs give 0.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
inf_sign :: proc(a: E) -> int {
	if a.kind == .Symbol && a.name == "infinity" { return 1 }
	if a.kind == .Product &&
	   len(a.args) == 2 &&
	   is_int(a.args[0], -1) &&
	   a.args[1].name == "infinity" { return -1 }
	return 0
}

// signed_inf converts a nonzero sign to a directed infinity.
//
// Mathematical definition:
//   sign*infinity for sign equal to 1 or -1.
//
// Input parameters:
//   - sign: Signed orientation.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
signed_inf :: proc(sign: int) -> E { return mul(int_e(sign), sym("infinity")) }

// limit_at evaluates rational asymptotics, direct substitutions and bounded L'Hopital steps.
//
// Mathematical definition:
//   Evaluate the limit from side -1, 0 or 1 for left, two-sided or right.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - point: Evaluation point.
//   - side: Approach direction.
//   - depth: Current recursion depth.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
limit_at :: proc(a, x, point: E, side, depth: int) -> E {
	if depth > 12 || engine().err != "" { return nil }
	if free(a, x) { return a }
	direction := inf_sign(point)
	if direction != 0 {
		if a.kind == .Product {
			for f in a.args {
				if !is_call(f, "exp", 1) { continue }
				slope := linear_slope(f.args[0], x)
				if slope == nil || slope.kind != .Number { continue }
				rest := div_e(a, f)
				_, _, rational := rational_parts(rest, x)
				if !rational { continue }
				if negative(slope) == (direction > 0) { return int_e(0) }
				coeffs, den, _ := rational_parts(rest, x)
				if len(coeffs) == 0 { return int_e(0) }
				s := 1 if !coeffs[len(coeffs) - 1].n.negative else -1
				if (len(coeffs) - len(den)) % 2 != 0 { s *= direction }
				return signed_inf(s)
			}
		}
		p, q, ok := rational_parts(a, x)
		if ok {
			if len(p) < len(q) { return int_e(0) }
			ratio := n.divide(p[len(p) - 1], q[len(q) - 1])
			if len(p) == len(q) { return number(ratio) }
			sign := -1 if ratio.n.negative else 1
			if (len(p) - len(q)) % 2 != 0 { sign *= direction }
			return signed_inf(sign)
		}
		if a.kind == .Call && len(a.args) == 1 {
			v := limit_at(a.args[0], x, point, side, depth + 1)
			if v == nil { return nil }
			s := inf_sign(v)
			if s == 0 { return unary(a.name, v) }
			switch a.name {
			case "atan":
				return mul(rat(s, 2), sym("pi"))
			case "exp":
				return int_e(0) if s < 0 else v
			case "ln":
				if s > 0 { return v }
			}
			return nil
		}
		if a.kind == .Power &&
		   a.args[0] == sym("e") { return limit_at(unary("exp", a.args[1]), x, point, side, depth + 1) }
		if a.kind == .Power && a.args[0].kind == .Sum && a.args[1] == x {
			b := limit_at(a.args[0], x, point, side, depth + 1)
			if b != nil && is_int(b, 1) {
				l := limit_at(mul(x, sub(a.args[0], int_e(1))), x, point, side, depth + 1)
				if l != nil { return unary("exp", l) }
			}
		}
		u, v := together_parts(a)
		if !is_int(v, 1) {
			numer, denom := limit_at(u, x, point, side, depth + 1), limit_at(v, x, point, side, depth + 1)
			if denom != nil && inf_sign(denom) != 0 {
				if is_call(u, "sin", 1) || is_call(u, "cos", 1) { return int_e(0) }
				if numer != nil && inf_sign(numer) == 0 && numer != engine().bad { return int_e(0) }
				if numer != nil &&
				   inf_sign(numer) !=
					   0 { return limit_at(div_e(derivative(u, x), derivative(v, x)), x, point, side, depth + 1) }
			}
		}
		return nil
	}
	if is_call(a, "ln", 1) && a.args[0] == x && is_int(point, 0) && side == 1 { return signed_inf(-1) }
	if a.kind == .Power && at(a.args[0], x, point) == int_e(1) && at(a.args[1], x, point) == engine().bad {
		v := limit_at(mul(sub(a.args[0], int_e(1)), a.args[1]), x, point, side, depth + 1)
		if v != nil && v.kind == .Number { return unary("exp", v) }
	}
	u, v := together_parts(a)
	if is_int(point, 0) &&
	   ((u == x && is_call(v, "abs", 1) && v.args[0] == x) || (v == x && is_call(u, "abs", 1) && u.args[0] == x)) {
		return int_e(side) if side != 0 else engine().bad
	}
	up, vp := at(u, x, point), at(v, x, point)
	if up == engine().bad || vp == engine().bad { return nil }
	if !is_int(vp, 0) {
		if is_call(a, "sign", 1) &&
		   a.args[0] == x &&
		   is_int(point, 0) { return int_e(side) if side != 0 else engine().bad }
		return div_e(up, vp)
	}
	if is_int(up, 0) {
		h := derivative(v, x)
		if is_int(h, 0) { return nil }
		return limit_at(div_e(derivative(u, x), h), x, point, side, depth + 1)
	}
	if up.kind != .Number { return nil }
	d := v
	for i in 1 ..= 32 {
		d = derivative(d, x)
		t := at(d, x, point)
		if is_int(t, 0) { continue }
		if t.kind != .Number { return nil }
		if i % 2 != 0 && side == 0 { return engine().bad }
		sign := 1 if t.value.n.negative == up.value.n.negative else -1
		if i % 2 != 0 { sign *= side }
		return signed_inf(sign)
	}
	return nil
}

// taylor_coeffs generates derivatives divided by factorial, stopping at exact zero.
//
// Mathematical definition:
//   v[i] = f^(i)(c)/i! when all required derivatives are defined.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - c: Expansion center.
//   - degree: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Ordered result expressions.
taylor_coeffs :: proc(a, x, c: E, degree: int) -> []E {
	v := make([]E, degree + 1)
	d, f := a, int_e(1)
	for i in 0 ..= degree {
		if engine().err != "" { return nil }
		t := at(d, x, c)
		if t == engine().bad { return nil }
		v[i] = div_e(t, f)
		if i < degree && !is_int(d, 0) {
			d = derivative(d, x)
			f = mul(f, int_e(i + 1))
		}
	}
	return v
}

// series forms a finite Taylor or Laurent sum by division of local power series.
//
// Mathematical definition:
//   Retain powers of x-c through the specified degree, including supported poles.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - c: Expansion center.
//   - degree: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
series :: proc(a, x, c: E, degree: int) -> E {
	if degree < 0 { return fail("series order must be a nonnegative integer") }
	if degree > work_limit(.series) { exceeded(.series); return engine().bad }
	h := sub(x, c)
	if a.kind == .Sum {
		v := make([]E, len(a.args))
		for e, i in a.args { v[i] = series(e, x, c, degree) }
		return sum(v)
	}
	if a.kind == .Power && a.args[0] == h && a.args[1].kind == .Number {
		if n.cmp(a.args[1].value, n.q(degree)) > 0 { return int_e(0) }
		return a
	}
	if a.kind == .Product {
		for f in a.args {
			if f.kind == .Power && f.args[0] == h && f.args[1].kind == .Number && !integer_arg(f.args[1]) {
				p := f.args[1].value
				order := degree - n.small(n.ceil(p), 100001, 100000)
				if order < 0 { return int_e(0) }
				if order > work_limit(.series) { exceeded(.series); return engine().bad }
				return expand(mul(f, series(div_e(a, f), x, c, order)))
			}
		}
	}
	u, v := together_parts(a)
	order := 0
	d := v
	for is_int(at(d, x, c), 0) {
		order += 1
		if order > work_limit(.series) || engine().err != "" { return call("series", a, x, c, int_e(degree)) }
		d = derivative(d, x)
	}
	top := taylor_coeffs(u, x, c, degree + order)
	bot := taylor_coeffs(v, x, c, degree + order * 2)
	if top == nil || bot == nil || is_int(bot[order], 0) { return call("series", a, x, c, int_e(degree)) }
	terms: [dynamic]E
	for &t, i in top {
		for j in 1 ..= i {
			if !is_int(bot[order + j], 0) && !is_int(top[i - j], 0) { t = sub(t, mul(bot[order + j], top[i - j])) }
		}
		t = div_e(t, bot[order])
		if !is_int(t, 0) { append(&terms, mul(t, powi(h, i - order))) }
	}
	return sum(terms[:])
}

// equation_zero translates lhs = rhs into a residual.
//
// Mathematical definition:
//   lhs = rhs is equivalent to lhs-rhs = 0.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
equation_zero :: proc(a: E) -> E {
	if a.kind == .Relation && a.name == "=" { return sub(a.args[0], a.args[1]) }
	return a
}

// calculus dispatches scalar and vector calculus including finite sums and products.
//
// Mathematical definition:
//   Apply the requested derivative, series, limit or finite accumulation.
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
calculus :: proc(name: string, a: []E) -> E {
	k := len(a)
	switch name {
	case "grad", "gradient", "jacobian", "hessian", "curl", "divergence", "laplacian":
		if k != 2 { return fail("expected expression and coordinate list") }
		return vector_calc(name, a[0], a[1])
	case "diff",
	     "derivative",
	     "implicit_diff",
	     "limit",
	     "gruntz",
	     "series",
	     "taylor",
	     "maclaurin",
	     "sum",
	     "product":
	case:
		return nil
	}
	if k < 2 || k > 4 || a[1].kind != .Symbol { return fail("expected expression and variable") }
	f, x := a[0], a[1]
	switch name {
	case "diff", "derivative":
		r := 1
		if k == 3 { r = small(a[2], -1, work_limit(.derivatives)) }
		if r < 0 || k > 3 { return fail("expected nonnegative order within :limit derivatives") }
		out := f
		for _ in 0 ..< r {
			out = derivative(out, x)
			if engine().err != "" || is_int(out, 0) { break }
		}
		return identities(out)
	case "implicit_diff":
		if k != 3 || a[2].kind != .Symbol { return fail("expected implicit_diff(equation, x, y)") }
		g := equation_zero(f)
		return minus(div_e(derivative(g, x), derivative(g, a[2])))
	case "maclaurin":
		if k == 3 { return series(f, x, int_e(0), small(a[2], -1)) }
	case "series", "taylor":
		if k == 4 { return series(f, x, a[2], small(a[3], -1)) }
		if k == 3 { return series(f, x, int_e(0), small(a[2], -1)) }
	case "limit", "gruntz":
		if k >= 3 {
			side := 0
			if k == 4 {
				if a[3] ==
				   sym(
					   "right",
				   ) { side = 1 } else if a[3] == sym("left") { side = -1 } else { return fail("expected left or right") }
			}
			if v := gruntz_limit(f, x, a[2], side); v != nil { return v }
			if v := limit_at(f, x, a[2], side, 0); v != nil {
				return v
			}
			return call(name, ..a)
		}
	case "sum", "product":
		if k == 4 {
			l, h := small(a[2], 1000000001, 1000000000), small(a[3], 1000000001, 1000000000)
			if l == 1000000001 || h == 1000000001 {
				if name == "sum" {
					if value := sum_powers(f, x, a[2], a[3]); value != nil {
						return value
					}
				}
				return call(name, ..a)
			}
			if h - l + 1 > work_limit(.finite_terms) {
				if name == "sum" {
					if value := sum_powers(f, x, a[2], a[3]); value != nil { return value }
				}
				exceeded(.finite_terms); return engine().bad
			}
			v := make([]E, max(0, h - l + 1))
			for &t, i in v { t = at(f, x, int_e(i + l)) }
			return sum(v) if name == "sum" else product(v)
		}
	}
	return fail("wrong number of calculus arguments")
}
