package cas

import n "../num"

// x_monomial separates a rational power of x from a constant coefficient.
//
// Mathematical definition:
//   Decompose a as c*x^p with c independent of x and p rational.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The coefficient, exponent and recognition flag.
x_monomial :: proc(a, x: E) -> (E, n.Q, bool) {
	c, p := int_e(1), n.q(0)
	for t in flatten(.Product, {a}) {
		if free(
			t,
			x,
		) { c = mul(c, t) } else if t == x { p = n.plus(p, n.q(1)) } else if t.kind == .Power && t.args[0] == x && t.args[1].kind == .Number {
			p = n.plus(p, t.args[1].value)
		} else { return nil, {}, false }
	}
	return c, p, true
}

// binomial_integral implements Chebyshev's test and both nonintegral-power substitutions.
//
// Mathematical definition:
//   For x^m*(a+b*x^n)^p test integrality of p, (m+1)/n and p+(m+1)/n.
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   A primitive or nil and a flag distinguishing a decision from an unresolved case.
binomial_integral :: proc(f, x: E) -> (E, bool) {
	for term in flatten(.Product, {f}) {
		if term.kind != .Power || term.args[1].kind != .Number || integer_arg(term.args[1]) { continue }
		base := term.args[0]
		if base.kind != .Sum || len(base.args) != 2 { continue }
		c, m, monomial := x_monomial(div_e(f, term), x)
		if !monomial { continue }
		a, u, ok := x_monomial(base.args[0], x)
		b, v, valid := x_monomial(base.args[1], x)
		if !ok || !valid || n.cmp(u, v) == 0 { continue }
		if n.zero(v.n) || !n.zero(u.n) && n.cmp(v, u) < 0 { a, b, u, v = b, a, v, u }
		p := term.args[1].value
		power := n.minus(v, u)
		k := n.divide(n.plus(n.plus(m, n.q(1)), n.times(u, p)), power)
		h := n.plus(k, p)
		if !n.one(k.d) && !n.one(h.d) {
			proved := a.kind == .Number && b.kind == .Number && c.kind == .Number && !is_int(c, 0)
			return nil, proved
		}
		d := n.small(p.d, 0, work_limit(.field_degree))
		if d == 0 { exceeded(.field_degree); return nil, false }
		if n.small(p.n, 0, work_limit(.field_degree)) == 0 { return nil, false }
		t := sym("_binomial")
		for !free(f, t) && engine().err == "" { t = sym(cat(t.name, "_")) }
		tod := powi(t, d)
		scale := div_e(mul(c, int_e(d)), number(power))
		e := n.add(p.n, n.integer(d - 1))
		common := mul(scale, pow(t, number(n.whole(e))))
		back := div_e(pow(base, rat(1, d)), pow(x, number(n.divide(u, n.q(d)))))
		g: E
		if n.one(k.d) {
			if n.one(k.n) &&
			   n.zero(
				   u.n,
			   ) { return div_e(mul(c, pow(base, number(n.plus(p, n.q(1))))), mul(number(power), b, number(n.plus(p, n.q(1))))), true }
			y := div_e(sub(tod, a), b)
			g = mul(div_e(common, b), pow(y, number(n.minus(k, n.q(1)))))
		} else {
			y := div_e(a, sub(tod, b))
			g = minus(mul(div_e(common, a), pow(y, number(n.plus(h, n.q(1))))))
			back = div_e(back, pow(x, number(n.divide(power, n.q(d)))))
		}
		out, _ := risch_integrate(g, t)
		if out == nil { return nil, false }
		return subst(out, t, back), true
	}
	return nil, false
}

// first_kind_obstruction recognizes nonzero holomorphic differentials on a superelliptic curve.
//
// Mathematical definition:
//   For square-free q, p(x)*q(x)^(-j/n) dx is regular at infinity when j*deg(q)/n > deg(p)+1.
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
first_kind_obstruction :: proc(f, x: E) -> bool {
	for term in flatten(.Product, {f}) {
		if term.kind != .Power || term.args[1].kind != .Number { continue }
		p := term.args[1].value
		if !p.n.negative || n.cmp(p, n.q(-1)) <= 0 { continue }
		q, ok := polynomial(term.args[0], x)
		if !ok || len(q) < 3 { continue }
		a, yes := polynomial(div_e(f, term), x)
		if !yes || len(a) == 0 || n.cmp(n.times(n.opposite(p), n.q(len(q) - 1)), n.q(len(a))) <= 0 { continue }
		if len(p_gcd(q, p_derivative(q))) == 1 { return true }
	}
	return false
}

// parameter_moment completes a symbolic quadratic square before integrating the zeroth moments.
//
// Mathematical definition:
//   Write A*x^2+B*x+C as A*(x+B/(2*A))^2 + C-B^2/(4*A).
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   A local primitive of a square root or its reciprocal, or nil.
parameter_moment :: proc(f, x: E) -> E {
	if f.kind != .Power || (f.args[1] != rat(1, 2) && f.args[1] != rat(-1, 2)) { return nil }
	v, ok := symbolic_coeffs(f.args[0], x)
	if !ok || is_int(v[2], 0) { return nil }
	offset := div_e(v[1], mul(int_e(2), v[2]))
	d := sub(v[0], mul(v[2], powi(offset, 2)))
	if is_int(d, 0) { return nil }
	u := add(x, offset)
	root := sqrt_e(f.args[0])
	primitive: E
	if negative(v[2]) {
		a := sqrt_e(minus(v[2]))
		primitive = div_e(unary("asin", div_e(mul(a, u), sqrt_e(d))), a)
	} else {
		a := sqrt_e(v[2])
		primitive = div_e(unary("ln", add(mul(a, u), root)), a)
	}
	if f.args[1] == rat(-1, 2) { return primitive }
	return mul(rat(1, 2), add(mul(u, root), mul(d, primitive)))
}
