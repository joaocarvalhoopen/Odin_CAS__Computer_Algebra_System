package cas

import n "../num"

// real_expr proves real-valuedness using real variables by default and explicit complex overrides.
//
// Mathematical definition:
//   A sufficient real-domain proof under the active facts.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
real_expr :: proc(a: E) -> bool {
	#partial switch a.kind {
	case .Number:
		return true
	case .Symbol:
		return a.name != "i" && engine().facts[a.name] != "complex" && a != engine().bad
	case .Power:
		return real_expr(a.args[0]) && (small(a.args[1], 100001) != 100001 || positive(a.args[0]))
	case .Product, .Sum:
		for v in a.args {
			if !real_expr(v) {
				return false
			}
		}
		return true
	case .Call:
		if len(a.args) != 1 { return false }
		switch a.name {
		case "abs":
			return true
		case "sin", "cos", "exp", "atan", "sinh", "cosh", "tanh", "tan":
			return real_expr(a.args[0])
		case "ln":
			return positive(a.args[0])
		}
	}
	return false
}

// positive proves strict positivity without numerical sampling.
//
// Mathematical definition:
//   A sufficient proof that a > 0.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
positive :: proc(a: E) -> bool {
	if a.kind == .Number { return !n.zero(a.value.n) && !a.value.n.negative }
	if a.kind == .Symbol { return a.name == "pi" || a.name == "e" || engine().facts[a.name] == "positive" }
	if is_call(a, "exp", 1) { return real_expr(a.args[0]) }
	if a.kind == .Power { return positive(a.args[0]) && real_expr(a.args[1]) }
	if a.kind == .Product || a.kind == .Sum {
		for t in a.args {
			if !positive(t) {
				return false
			}
		}
		return true
	}
	return false
}

// trig_value uses reflection and periodicity for rational multiples of pi.
//
// Mathematical definition:
//   Evaluate exact sine, cosine or tangent at a multiple of pi/12.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
trig_value :: proc(name: string, a: E) -> E {
	c, v := split_coeff(a)
	if v != sym("pi") { return nil }
	x := n.times(c, n.q(12))
	if !n.one(x.d) { return nil }
	_, r := n.divmod(x.n, n.integer(24))
	k := n.small(r, 0, 23) %% 24
	if name == "tan" { return div_e(unary("sin", a), unary("cos", a)) }
	if name == "cos" { k = (k + 6) % 24 }
	sign := 1
	if k >= 12 {
		k -= 12
		sign = -1
	}
	if k > 6 { k = 12 - k }
	switch k {
	case 0:
		return int_e(0)
	case 1:
		return mul(rat(sign, 4), sub(sqrt_e(int_e(6)), sqrt_e(int_e(2))))
	case 2:
		return rat(sign, 2)
	case 3:
		return mul(rat(sign, 2), sqrt_e(int_e(2)))
	case 4:
		return mul(rat(sign, 2), sqrt_e(int_e(3)))
	case 5:
		return mul(rat(sign, 4), add(sqrt_e(int_e(6)), sqrt_e(int_e(2))))
	}
	return int_e(sign)
}

// unary folds exact special values and applies domain-aware identities.
//
// Mathematical definition:
//   Use special values and valid identities or preserve name(a).
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
unary :: proc(name: string, a: E) -> E {
	if a == engine().bad { return a }
	if is_int(a, 0) {
		switch name {
		case "sin", "tan", "sinh", "tanh", "asinh", "atanh", "asin", "atan", "erf", "abs", "sign", "lambert_w":
			return a
		case "cos", "exp", "cosh":
			return int_e(1)
		case "ln", "log", "gamma", "cot", "csc":
			return engine().bad
		case "acos":
			return mul(rat(1, 2), sym("pi"))
		}
	}
	switch name {
	case "log":
		return unary("ln", a)
	case "sqrt":
		return sqrt_e(a)
	case "exp":
		if inf_sign(a) != 0 { return int_e(0) if inf_sign(a) < 0 else a }
		if a == mul(sym("i"), sym("pi")) { return int_e(-1) }
		if is_int(a, 1) { return sym("e") }
		if is_call(a, "ln", 1) { return a.args[0] }
	case "ln":
		if is_int(a, -1) { return mul(sym("i"), sym("pi")) }
		if inf_sign(a) == 1 { return a }
		if is_int(a, 1) { return int_e(0) }
		if a == sym("e") { return int_e(1) }
		if is_call(a, "exp", 1) && real_expr(a.args[0]) { return a.args[0] }
		if a.kind == .Power &&
		   positive(a.args[0]) &&
		   real_expr(a.args[1]) { return mul(a.args[1], unary("ln", a.args[0])) }
	case "abs", "sign":
		if positive(a) { return a if name == "abs" else int_e(1) }
		if negative(a) { return unary(name, minus(a)) if name == "abs" else minus(unary(name, minus(a))) }
		if a.kind == .Symbol &&
		   engine().facts[a.name] == "negative" { return minus(a) if name == "abs" else int_e(-1) }
		if name == "abs" && (is_call(a, "abs", 1) || a == sym("i")) { return int_e(1) if a == sym("i") else a }
		if name == "abs" && a.kind == .Power && is_int(a.args[1], 2) && real_expr(a.args[0]) { return a }
	case "floor", "ceil", "round":
		if a.kind == .Number {
			if name == "floor" { return number(n.whole(n.floor(a.value))) }
			if name == "ceil" { return number(n.whole(n.ceil(a.value))) }
			return number(n.whole(n.round(a.value)))
		}
		if a.kind == .Symbol {
			switch engine().facts[a.name] {
			case "integer", "even", "odd":
				return a
			}
		}
	case "sin", "cos", "tan":
		if negative(a) { return unary(name, minus(a)) if name == "cos" else minus(unary(name, minus(a))) }
		if v := trig_value(name, a); v != nil {
			return v
		}
		if is_call(a, cat("a", name), 1) { return a.args[0] }
	case "atan":
		if is_int(a, 1) { return mul(rat(1, 4), sym("pi")) }
	case "acos":
		if is_int(a, 1) { return int_e(0) }
		if is_int(a, -1) { return sym("pi") }
	case "asin":
		if is_int(a, 1) { return mul(rat(1, 2), sym("pi")) }
		if is_int(a, -1) { return mul(rat(-1, 2), sym("pi")) }
	case "cosh", "sinh", "tanh":
		if negative(a) { return unary(name, minus(a)) if name == "cosh" else minus(unary(name, minus(a))) }
	case "gamma":
		if k := small(a, -1, work_limit(.factorial) + 1); k > 0 {
			return factorial(k - 1)
		}
		if a == rat(1, 2) { return sqrt_e(sym("pi")) }
	case "factorial":
		if a.kind == .Number && n.one(a.value.d) {
			k := small(a, work_limit(.factorial) + 1, work_limit(.factorial))
			if k < 0 { return engine().bad }
			if k > work_limit(.factorial) { exceeded(.factorial); return engine().bad }
			return factorial(k)
		}
	}
	return call(name, a)
}

// distribute multiplies terms pairwise, collecting before the next expansion.
//
// Mathematical definition:
//   (sum a_i)*(sum b_j) = sum over i,j of a_i*b_j.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
distribute :: proc(a, b: E) -> E {
	if engine().err != "" { return engine().bad }
	if a.kind != .Sum && b.kind != .Sum { return mul(a, b) }
	x, y := flatten(.Sum, {a}), flatten(.Sum, {b})
	if len(x) * len(y) > 20000 { return fail("expansion budget exceeded") }
	v := make([dynamic]E, 0, len(x) * len(y))
	for u in x {
		for w in y {
			append(&v, mul(u, w))
		}
	}
	return sum(v[:])
}

// expand distributes products and nonnegative integer powers by repeated squaring.
//
// Mathematical definition:
//   Positive powers and products of sums expand by distributivity.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
expand :: proc(a: E) -> E {
	if engine().err != "" { return engine().bad }
	#partial switch a.kind {
	case .Sum:
		v := make([]E, len(a.args))
		for t, i in a.args { v[i] = expand(t) }
		return sum(v)
	case .Product:
		r := int_e(1)
		for f in a.args { r = distribute(r, expand(f)) }
		return r
	case .Power:
		k := small(a.args[1], -1, 1024)
		if k > 0 && a.args[0].kind == .Sum {
			b, r := expand(a.args[0]), int_e(1)
			for ; k > 0; k /= 2 {
				if k % 2 != 0 { r = distribute(r, b) }
				if k > 1 { b = distribute(b, b) }
			}
			return r
		}
	}
	return a
}

// together_parts recursively forms a common denominator for rational expressions.
//
// Mathematical definition:
//   a/b+c/d = (a*d+b*c)/(b*d).
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The combined numerator and denominator.
together_parts :: proc(a: E) -> (E, E) {
	if a.kind == .Sum || a.kind == .Product {
		p, q := int_e(0 if a.kind == .Sum else 1), int_e(1)
		for t in a.args {
			u, v := together_parts(t)
			if a.kind == .Sum {
				if q == v {
					p = add(p, u)
					continue
				}
				p = add(mul(p, v), mul(q, u))
			} else { p = mul(p, u) }
			q = mul(q, v)
		}
		return p, q
	}
	if a.kind == .Power && small(a.args[1], 0) != 0 {
		u, v := together_parts(a.args[0])
		k := small(a.args[1], 0)
		if k < 0 { return powi(v, -k), powi(u, -k) }
		return powi(u, k), powi(v, k)
	}
	return fraction(a)
}

// identities combines matching trigonometric squares and products of exponentials.
//
// Mathematical definition:
//   Apply sin(x)^2+cos(x)^2 = 1 and related exact identities.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
identities :: proc(a: E) -> E {
	if len(a.args) == 0 || engine().err != "" { return a }
	v := make([]E, len(a.args))
	for e, i in a.args { v[i] = identities(e) }
	if a.kind == .Sum {
		for t, i in v {
			c, b := split_coeff(t)
			if b == nil || b.kind != .Power || !is_int(b.args[1], 2) || !is_call(b.args[0], "sin", 1) { continue }
			partner := mul(number(c), powi(unary("cos", b.args[0].args[0]), 2))
			for f, j in v {
				if f == partner {
					v[i], v[j] = number(c), int_e(0)
					break
				}
			}
		}
	}
	if a.kind == .Product {
		for f, i in v {
			if !is_call(f, "sin", 1) { continue }
			for g, j in v {
				if is_call(g, "cos", 1) && g.args[0] == f.args[0] {
					v[i] = unary("sin", mul(int_e(2), f.args[0]))
					v[j] = rat(1, 2)
					break
				}
			}
		}
		exps: [dynamic]E
		for e, i in v {
			if is_call(e, "exp", 1) {
				append(&exps, e.args[0])
				v[i] = int_e(1)
			}
			if e.kind == .Power && is_call(e.args[0], "exp", 1) && small(e.args[1], 0) != 0 {
				append(&exps, mul(e.args[1], e.args[0].args[0]))
				v[i] = int_e(1)
			}
		}
		if len(exps) > 0 { return mul(product(v), unary("exp", sum(exps[:]))) }
	}
	return rebuild(a, v)
}

// denest rewrites sqrt(a+b*sqrt(c)) when the auxiliary quadratic has nonnegative rational roots.
//
// Mathematical definition:
//   sqrt(a+b*sqrt(c)) = sqrt(p)+sign(b)*sqrt(q) when p+q=a and 4*p*q=b^2*c.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
denest :: proc(e: E) -> E {
	if e.kind != .Sum || len(e.args) != 2 { return nil }
	a, t := e.args[1], e.args[0]
	if a.kind != .Number || !positive(a) { return nil }
	b, r := split_coeff(t)
	if r == nil || r.kind != .Power || r.args[1] != rat(1, 2) || r.args[0].kind != .Number { return nil }
	d := n.minus(n.times(a.value, a.value), n.times(n.times(b, b), r.args[0].value))
	if d.n.negative { return nil }
	root := sqrt_e(number(d))
	if root.kind != .Number { return nil }
	p := n.times(n.plus(a.value, root.value), n.frac(1, 2))
	q := n.times(n.minus(a.value, root.value), n.frac(1, 2))
	if q.n.negative { return nil }
	y := sqrt_e(number(q))
	return add(sqrt_e(number(p)), minus(y) if b.n.negative else y)
}

// simplify compares equivalent forms by node count and stops when the cost no longer decreases.
//
// Mathematical definition:
//   Select a lower node count among the implemented equivalent forms.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
simplify :: proc(a: E) -> E {
	if a.kind == .List {
		v := make([]E, len(a.args))
		for x, i in a.args { v[i] = simplify(x) }
		return list(v)
	}
	if a == engine().bad || engine().err != "" { return engine().bad }
	best := identities(a)
	for _ in 0 ..< 3 {
		start := best
		x := variable(start)
		if x != nil && start.cost <= 500 {
			v := cancel(start, x)
			if v.cost < best.cost { best = v }
		}
		if start.cost <= 160 && expansion_bound(start) <= 2000 {
			// Treat calls and radicals as shared algebraic subexpressions.
			// Clearing denominators can expose cancellation even outside Q[x].
			if start.kind == .Sum {
				u, v := together_parts(start)
				if !is_int(v, 1) && expansion_bound(u) <= 500 {
					num := expand(u)
					if is_int(num, 0) { return num }
					combined := div_e(num, v)
					if combined.cost < best.cost { best = combined }
				}
			}
			e := identities(expand(start))
			if e.cost < best.cost { best = e }
			t := expand(reduce_trig_powers(start))
			if t.cost < best.cost { best = t }
		}
		if start == best { break }
	}
	return best
}

// expansion_bound estimates the distributed term count, saturating before integer overflow.
//
// Mathematical definition:
//   Add term counts across sums and multiply them across products, saturating at 2001.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
expansion_bound :: proc(e: E) -> int {
	if e.kind == .Sum || e.kind == .Product {
		k := int(e.kind == .Product)
		for a in e.args {
			d := expansion_bound(a)
			k = k * d if e.kind == .Product else k + d
			if k > 2000 { return 2001 }
		}
		return k
	}
	if e.kind == .Power && e.args[0].kind == .Sum {
		d := expansion_bound(e.args[0])
		v := 1
		for _ in 0 ..< max(0, small(e.args[1], 0, 1024)) {
			v *= d
			if v > 2000 {
				return 2001
			}
		}
		return v
	}
	return 1
}

// expand_log splits products only when every factor is provably positive.
//
// Mathematical definition:
//   ln(product x_i) = sum ln(x_i) for positive x_i.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
expand_log :: proc(a: E) -> E {
	if is_call(a, "ln", 1) && a.args[0].kind == .Product && positive(a.args[0]) {
		v: [dynamic]E
		for f in a.args[0].args { append(&v, unary("ln", f)) }
		return sum(v[:])
	}
	return a
}

// reduce_trig_powers converts trigonometric squares to double angles in a candidate form.
//
// Mathematical definition:
//   2*sin(x)^2 = 1-cos(2*x) and 2*cos(x)^2 = 1+cos(2*x).
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
reduce_trig_powers :: proc(e: E) -> E {
	if e.kind == .Power && is_int(e.args[1], 2) {
		f := e.args[0]
		if is_call(f, "sin", 1) || is_call(f, "cos", 1) {
			sign := 1 if f.name == "cos" else -1
			return add(rat(1, 2), mul(rat(sign, 2), unary("cos", mul(int_e(2), f.args[0]))))
		}
	}
	if e.kind != .Product && e.kind != .Sum { return e }
	v := make([]E, len(e.args))
	for f, i in e.args { v[i] = reduce_trig_powers(f) }
	return rebuild(e, v)
}
