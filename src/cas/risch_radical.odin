package cas

import n "../num"

Power_Substitution :: struct {
	base:   E,
	powers: [dynamic]E,
	order:  n.Z,
}

// common_radical collects fractional powers of one polynomial base and their least common denominator.
//
// Mathematical definition:
//   Fractional exponents m/n become integers after adjoining a common radical of order lcm(n).
//
// Input parameters:
//   - e: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - s: Common base and exponent data.
//
// Output parameters:
//   s collects the common base, powers and substitution order.
//
// Return values:
//   True if the stated condition holds, false otherwise.
common_radical :: proc(e, x: E, s: ^Power_Substitution) -> bool {
	if free(e, x) { return true }
	if e.kind == .Power && e.args[1].kind == .Number && !integer_arg(e.args[1]) {
		if s.base != nil && s.base != e.args[0] { return false }
		s.base = e.args[0]
		s.order = n.lcm(s.order, e.args[1].value.d)
		append(&s.powers, e)
		return true
	}
	for a in e.args {
		if !common_radical(a, x, s) {
			return false
		}
	}
	return true
}

// quadratic_moments integrates polynomial multiples of a quadratic square root or its reciprocal.
//
// Mathematical definition:
//   For q=a*h^2+d, use D(h^(k-1)*sqrt(q)) to reduce the moment of degree k.
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - base: Symbolic expression.
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   A primitive for a recognized moment or nil.
quadratic_moments :: proc(f, x, base: E, p: Poly) -> E {
	root := sqrt_e(base)
	q, ok := polynomial(mul(f, root), x)
	if !ok || len(q) > 48 { return nil }
	a := p[2]
	offset := n.divide(p[1], n.times(n.q(2), a))
	d := n.minus(p[0], n.times(a, n.times(offset, offset)))
	if n.zero(d.n) { return nil }
	h := add(x, number(offset))
	i0: E
	if a.n.negative {
		if d.n.negative { return nil }
		k := number(n.opposite(a))
		i0 = div_e(unary("asin", mul(h, sqrt_e(div_e(k, number(d))))), sqrt_e(k))
	} else if !d.n.negative {
		i0 = div_e(unary("asinh", mul(h, sqrt_e(number(n.divide(a, d))))), sqrt_e(number(a)))
	} else {
		s := sqrt_e(number(a))
		i0 = div_e(log_abs(add(mul(s, h), root)), s)
	}
	if f == root { return mul(rat(1, 2), add(mul(h, root), mul(number(d), i0))) }
	// Re-expand q(x) in h = x+offset by Horner composition.
	shift := linear_factor(offset)
	v: Poly
	for j := len(q) - 1; j >= 0; j -= 1 { v = p_add(p_mul(v, shift), constant_poly(q[j])) }
	terms: [dynamic]E
	prev, cur := int_e(0), i0
	for c, j in v {
		if !n.zero(c.n) { append(&terms, mul(number(c), cur)) }
		if j + 1 == len(v) { break }
		next := div_e(sub(mul(powi(h, j), root), mul(int_e(j), number(d), prev)), mul(int_e(j + 1), number(a)))
		prev, cur = cur, next
	}
	return sum(terms[:])
}

// euler_parameter constructs a rational parametrization of y^2 = a*x^2+b*x+c.
//
// Mathematical definition:
//   Substitute a line meeting the conic y^2=p(x) at a known point.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - x: Symbolic argument or indeterminate.
//   - t: Symbolic expression.
//   - root: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   Rational x(t), y(t) and the inverse parameter, or three nil values.
euler_parameter :: proc(p: Poly, x, t, root: E) -> (E, E, E) {
	a, b, c := number(p[2]), number(p[1]), number(p[0])
	if positive(a) {
		s := sqrt_e(a)
		if s.kind == .Number {
			back := add(root, mul(s, x))
			u := div_e(sub(powi(t, 2), c), add(mul(int_e(2), s, t), b))
			return u, sub(t, mul(s, u)), back
		}
	}
	// A line through a rational point on the conic meets it in one further point.
	for j in 0 ..= 32 {
		k := j / 2 if j % 2 == 0 else -(j + 1) / 2
		y := p_eval(p, n.q(k))
		if y.n.negative { continue }
		s := sqrt_e(number(y))
		if s.kind != .Number { continue }
		h := int_e(k)
		slope := add(mul(int_e(2), a, h), b)
		dx := div_e(sub(slope, mul(int_e(2), s, t)), sub(powi(t, 2), a))
		back := div_e(add(mul(a, add(x, h)), b), add(root, s))
		return add(h, dx), add(s, mul(t, dx)), back
	}
	return nil, nil, nil
}

// radical_integral removes an algebraic generator before applying the transcendental decision procedure.
//
// Mathematical definition:
//   Use dx = x'(t)*dt after replacing the common algebraic generator.
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The back-substituted primitive, or nil when no parametrization applies.
radical_integral :: proc(f, x: E) -> E {
	s := Power_Substitution {
		order = n.integer(1),
	}
	if !common_radical(f, x, &s) || s.base == nil { return nil }
	order := n.small(s.order, 0, work_limit(.field_degree))
	if order < 2 { return nil }
	p, ok := polynomial(s.base, x)
	if !ok || len(p) < 2 || len(p) > 3 { return nil }
	t := sym("_parameter")
	for !free(f, t) { t = sym(cat(t.name, "_")) }
	u, y, back := E(nil), E(nil), pow(s.base, rat(1, order))
	if len(p) == 2 {
		u = div_e(sub(powi(t, order), number(p[0])), number(p[1]))
		y = t
	} else {
		if order != 2 { return nil }
		if v := quadratic_moments(f, x, s.base, p); v != nil { return v }
		if is_int(discriminant_quadratic(p), 0) { return nil }
		u, y, back = euler_parameter(p, x, t, back)
		if u == nil { return nil }
	}
	keys, values: [dynamic]E
	append(&keys, x)
	append(&values, u)
	for power in s.powers {
		ex := power.args[1].value
		k := n.small(n.mul(ex.n, n.quo(s.order, ex.d)), 0, work_limit(.field_degree))
		if k == 0 { return nil }
		append(&keys, power); append(&values, powi(y, k))
	}
	g := mul(substitute_many(f, keys[:], values[:]), derivative(u, t))
	rewritten := cancel(g, t)
	v, _ := risch_integrate(rewritten, t)
	if v == nil { return nil }
	return subst(v, t, back)
}

// discriminant_quadratic tests whether a conic parameterization would degenerate.
//
// Mathematical definition:
//   For a*x^2+b*x+c the discriminant is b^2-4*a*c.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
discriminant_quadratic :: proc(p: Poly) -> E {
	return sub(powi(number(p[1]), 2), mul(int_e(4), number(p[2]), number(p[0])))
}

// quadratic_endpoints permits simple square-root endpoint singularities on an otherwise positive interval.
//
// Mathematical definition:
//   A simple zero produces an integrable singularity of order -1/2 if the interior is positive.
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - lo: Lower endpoint or first index.
//   - hi: Upper endpoint or last index.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
quadratic_endpoints :: proc(f, x: E, lo, hi: n.Q) -> bool {
	if f.kind != .Power || f.args[1] != rat(1, 2) && f.args[1] != rat(-1, 2) || n.cmp(lo, hi) == 0 { return false }
	p, ok := polynomial(f.args[0], x)
	if !ok || len(p) != 3 || is_int(discriminant_quadratic(p), 0) { return false }
	left, right := p_eval(p, lo), p_eval(p, hi)
	if left.n.negative || right.n.negative { return false }
	endpoints := int(n.zero(left.n)) + int(n.zero(right.n))
	if endpoints == 0 || root_count(p, lo, hi) != endpoints { return false }
	mid := n.times(n.plus(lo, hi), n.frac(1, 2))
	return n.cmp(p_eval(p, mid), n.q(0)) > 0
}
