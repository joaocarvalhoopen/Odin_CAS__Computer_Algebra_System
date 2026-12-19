package cas

import n "../num"

// implicit_root_derivative differentiates the defining equation of a local simple branch.
//
// Mathematical definition:
//   From H(x,y)=0 obtain D(y)=-H_x/H_y where H_y is nonzero.
//
// Input parameters:
//   - root: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
implicit_root_derivative :: proc(root, x: E) -> E {
	h := root.args[0]
	if h.kind != .List || len(h.args) < 2 { return call("diff", root, x) }
	num, den := int_e(0), int_e(0)
	for c, i in h.args {
		num = add(num, mul(derivative(c, x), powi(root, i)))
		if i > 0 { den = add(den, mul(int_e(i), c, powi(root, i - 1))) }
	}
	return div_e(minus(num), den)
}

// algebraic_coordinates reduces subexpressions immediately, keeping every product below the extension degree.
//
// Mathematical definition:
//   Represent every field element as a sum of powers below the degree of the relation.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
algebraic_coordinates :: proc(r: ^Tower, index: int, e: E) -> TPoly {
	if tower_done(r) { return nil }
	g := r.levels[index]
	if e == g.t { p := tp_zero(2); p[1] = int_e(1); return p }
	if free(e, g.t) { return tp_constant(tower_normal(r, e)) }
	if cached, ok := r.coordinates[e]; ok { return cached }
	p := TPoly(nil)
	switch e.kind {
	case .Sum, .Product:
		if e.kind == .Product { p = tp_constant(int_e(1)) }
		for a in e.args {
			v := algebraic_coordinates(r, index, a)
			if e.kind == .Sum { p = tp_add(r, p, v) } else { p = tp_mod(r, tp_mul(r, p, v), g.modulus) }
		}
	case .Power:
		k := small(e.args[1], 0, work_limit(.field_degree))
		if k == 0 { r.unsupported = true; return nil }
		q := algebraic_coordinates(r, index, e.args[0])
		if k < 0 {
			q = tp_inverse(r, q, g.modulus)
			k = -k
		}
		p = tp_constant(int_e(1))
		for ; k > 0 && !tower_done(r); k /= 2 {
			if k % 2 != 0 { p = tp_mod(r, tp_mul(r, p, q), g.modulus) }
			if k > 1 { q = tp_mod(r, tp_mul(r, q, q), g.modulus) }
		}
	case .Number, .Symbol, .Call, .List, .Relation, .Decimal:
		r.unsupported = true
	}
	r.coordinates[e] = p
	return p
}

// algebraic_normal reduces a quotient in the power basis and rejects noninvertible denominators.
//
// Mathematical definition:
//   Replace each power of the generator using its monic polynomial and invert unit denominators.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
algebraic_normal :: proc(r: ^Tower, index: int, e: E) -> E {
	return tp_expr(algebraic_coordinates(r, index, e), r.levels[index].t)
}

// algebraic_adjoin constructs a power basis for a monic separable relation over the lower field.
//
// Mathematical definition:
//   In the quotient by h the inverse of the formal derivative exists when h is separable.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - original: Expression used to decode this branch.
//   - h: Polynomial over the lower field.
//
// Output parameters:
//   The tower retains each newly constructed generator.
//
// Return values:
//   The resulting expression in the active arena.
algebraic_adjoin :: proc(r: ^Tower, original: E, h: TPoly) -> E {
	for level in r.levels {
		if level.original == original {
			return level.t
		}
	}
	if len(h) < 2 || !is_int(h[len(h) - 1], 1) || tower_done(r) { r.unsupported = true; return int_e(0) }
	degree := len(h) - 1
	if degree == 1 { return minus(h[0]) }
	if degree > work_limit(.field_degree) || len(r.levels) >= work_limit(.tower) {
		exceeded(.field_degree if degree > work_limit(.field_degree) else .tower)
		r.unsupported = true; return int_e(0)
	}
	g := Tower_Level {
		t        = fresh_generator(r),
		original = original,
		modulus  = h,
	}
	binomial := !is_int(h[0], 0)
	for c in h[1:degree] {
		if !is_int(c, 0) {
			binomial = false
			break
		}
	}
	if binomial {
		// D(t) = t*D(u)/(degree*u) for t^degree = u.
		g.exponential = true
		g.d = tower_normal(r, div_e(tower_derivative(r, h[0]), mul(int_e(degree), h[0])))
	} else {
		partial, coeff := tp_zero(degree), tp_zero(degree)
		for j in 0 ..< degree {
			partial[j] = tower_normal(r, mul(int_e(j + 1), h[j + 1]))
			coeff[j] = minus(tower_derivative(r, h[j]))
		}
		inv := tp_inverse(r, partial, h)
		if tower_done(r) { return int_e(0) }
		g.d = tp_expr(tp_mod(r, tp_mul(r, coeff, inv), h), g.t)
	}
	if tower_done(r) { return int_e(0) }
	r.algebraic = true
	append(&r.levels, g)
	return g.t
}

// encode_root adjoins a user-supplied polynomial branch after encoding its coefficient field.
//
// Mathematical definition:
//   Divide the supplied polynomial by its leading coefficient and retain the branch index.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   The tower retains each newly constructed generator.
//
// Return values:
//   The resulting expression in the active arena.
encode_root :: proc(r: ^Tower, e: E) -> E {
	coeffs := e.args[0]
	if coeffs.kind != .List || len(coeffs.args) < 2 || small(e.args[1], 0, len(coeffs.args) - 1) < 1 {
		r.unsupported = true; return int_e(0)
	}
	h := tp_zero(len(coeffs.args))
	for &c, i in h { c = tower_normal(r, tower_encode(r, coeffs.args[i])) }
	if is_int(h[len(h) - 1], 0) { r.unsupported = true; return int_e(0) }
	h = tp_scale(r, h, powi(h[len(h) - 1], -1))
	root := call("rootof", list(h), e.args[1])
	return algebraic_adjoin(r, root, h)
}

// encode_radical uses the least common exponent denominator for all powers of a given base.
//
// Mathematical definition:
//   For d divisible by every exponent denominator, put t^d = base.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   The tower retains each newly constructed generator.
//
// Return values:
//   The resulting expression in the active arena.
encode_radical :: proc(r: ^Tower, e: E) -> E {
	base, ex := e.args[0], e.args[1].value
	d := r.orders[base]
	if n.zero(d) { d = ex.d }
	degree := n.small(d, 0, work_limit(.field_degree))
	if degree < 2 { exceeded(.field_degree); r.unsupported = true; return int_e(0) }
	k := n.small(n.mul(ex.n, n.quo(d, ex.d)), 0, work_limit(.field_degree))
	if k == 0 { exceeded(.field_degree); r.unsupported = true; return int_e(0) }
	u := tower_normal(r, tower_encode(r, base))
	h := tp_zero(degree + 1)
	h[0], h[degree] = minus(u), int_e(1)
	root := algebraic_adjoin(r, pow(u, rat(1, degree)), h)
	return tower_normal(r, powi(root, k))
}

// algebraic_command constructs implicit roots or computes a normal form using the given differential variable.
//
// Mathematical definition:
//   Construct an indexed algebraic value, reduce it or compute its field derivative.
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
algebraic_command :: proc(name: string, args: []E) -> E {
	if name == "rootof" {
		if len(args) != 2 ||
		   args[0].kind != .List ||
		   len(args[0].args) < 2 { return fail("expected rootof([c0,...,cn],index)") }
		coeffs := args[0].args
		d := len(coeffs) - 1
		if small(args[1], 0, d) < 1 ||
		   is_int(
			   coeffs[d],
			   0,
		   ) { return fail("rootof needs a nonzero leading coefficient and an index from 1 through its degree") }
		h := tp_zero(len(coeffs))
		for c, i in coeffs {
			if c.kind == .List ||
			   c.kind == .Relation ||
			   c == engine().bad { return fail("expected scalar root coefficients") }
			h[i] = div_e(c, coeffs[d])
		}
		if d == 1 { return minus(h[0]) }
		return call("rootof", list(h), args[1])
	}
	if name != "algroot" && name != "alg_reduce" && name != "algdiff" { return nil }
	if (name == "algroot" && len(args) != 3) ||
	   (name != "algroot" && len(args) != 2) ||
	   args[1].kind != .Symbol ||
	   reserved(args[1].name) {
		return fail("expected algroot(polynomial,y,index), alg_reduce(expression,x) or algdiff(expression,x)")
	}
	e, x := args[0], args[1]
	r := Tower {
		source      = e,
		independent = true,
		symbolic    = name == "algroot",
	}
	append(&r.levels, Tower_Level{t = x, original = x, d = int_e(1)})
	if name == "algroot" {
		h := tp_parse(&r, equation_zero(e), x)
		if len(h) < 2 ||
		   tower_done(&r) { return fail("expected a nonconstant polynomial in the indicated root variable") }
		return algebraic_command("rootof", {list(h), args[2]})
	}
	form := exp_log_form(e, x)
	exponential_scales(&r, form)
	out := tower_normal(&r, tower_encode(&r, form))
	if name == "algdiff" { out = tower_derivative(&r, out) }
	if tower_done(
		&r,
	) { return fail("algebraic reduction requires a separable relation, invertible denominator and supported coefficients") }
	return tower_decode(&r, out)
}
