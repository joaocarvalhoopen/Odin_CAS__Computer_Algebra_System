package cas

import n "../num"

// laplace computes unilateral transforms by linearity, frequency shifts and differentiation.
//
// Mathematical definition:
//   L(f)(s) is the integral from 0 to infinity of exp(-s*t)*f(t) where it converges.
//
// Input parameters:
//   - f: Symbolic expression.
//   - t: Symbolic expression.
//   - s: Symbolic expression.
//   - depth: Current recursion depth.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
laplace :: proc(f, t, s: E, depth: int) -> E {
	if depth > 20 || engine().err != "" { return nil }
	if free(f, t) { return div_e(f, s) }
	if f == t { return powi(s, -2) }
	if f.kind == .Sum {
		v := make([]E, len(f.args))
		for a, i in f.args {
			v[i] = laplace(a, t, s, depth + 1)
			if v[i] == nil { return nil }
		}
		return sum(v)
	}
	if f.kind == .Power && f.args[0] == t {
		k := small(f.args[1], -1, 1000)
		if k >= 0 { return div_e(factorial(k), powi(s, k + 1)) }
	}
	if f.kind == .Call && len(f.args) == 1 {
		u := f.args[0]
		b := linear_slope(u, t)
		if b == nil { return nil }
		offset := at(u, t, int_e(0))
		if f.name == "exp" { return div_e(unary("exp", offset), sub(s, b)) }
		if (f.name == "heaviside" || f.name == "delta") &&
		   is_int(b, 1) &&
		   offset.kind == .Number &&
		   !positive(offset) {
			v := unary("exp", mul(offset, s))
			return v if f.name == "delta" else div_e(v, s)
		}
		if !is_int(offset, 0) { return nil }
		switch f.name {
		case "sin", "cos":
			return div_e(b if f.name == "sin" else s, add(powi(s, 2), powi(b, 2)))
		case "sinh", "cosh":
			return div_e(b if f.name == "sinh" else s, sub(powi(s, 2), powi(b, 2)))
		}
	}
	if f.kind == .Product {
		for a in f.args {
			if free(a, t) {
				v := laplace(div_e(f, a), t, s, depth + 1)
				if v != nil { return mul(a, v) }
			}
			if is_call(a, "exp", 1) {
				b := linear_slope(a.args[0], t)
				if b == nil { continue }
				v := laplace(div_e(f, a), t, s, depth + 1)
				if v != nil { return mul(at(a, t, int_e(0)), at(v, s, sub(s, b))) }
			}
			if a == t || a.kind == .Power && a.args[0] == t {
				k := 1
				if a != t { k = small(a.args[1], -1, 12) }
				if k < 0 { continue }
				v := laplace(div_e(f, a), t, s, depth + 1)
				if v == nil { continue }
				for _ in 0 ..< k { v = minus(derivative(v, s)) }
				return v
			}
		}
	}
	return nil
}

// inverse_laplace maps partial fractions at linear and simple quadratic poles back to the time domain.
//
// Mathematical definition:
//   L^(-1)((s-a)^(-k)) = t^(k-1)*exp(a*t)/(k-1)! for k >= 1.
//
// Input parameters:
//   - f: Symbolic expression.
//   - s: Symbolic expression.
//   - t: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
inverse_laplace :: proc(f, s, t: E) -> E {
	p, q, ok := rational_parts(f, s)
	if !ok || len(p) > len(q) { return nil }
	g := apart(p, q, s)
	terms: [dynamic]E
	for term in flatten(.Sum, {g}) {
		top, bot, yes := rational_parts(term, s)
		if !yes { return nil }
		if len(bot) == 1 {
			append(&terms, mul(term, call("delta", t)))
			continue
		}
		fs := factors(bot)
		if len(fs) != 1 { return nil }
		base, k := fs[0].p, fs[0].power
		if len(base) == 2 && len(top) <= 1 {
			growth := unary("exp", mul(number(n.opposite(base[0])), t))
			append(&terms, div_e(mul(number(coeff(top, 0)), powi(t, k - 1), growth), factorial(k - 1)))
		} else if len(base) == 3 && k == 1 {
			h := n.times(base[1], n.frac(1, 2))
			d := n.minus(base[0], n.times(h, h))
			if n.zero(d.n) { return nil }
			sine, cosine := "sin", "cos"
			if d.n.negative {
				sine, cosine = "sinh", "cosh"
				d = n.opposite(d)
			}
			b := sqrt_e(number(d))
			a, c := coeff(top, 1), coeff(top, 0)
			part := add(
				mul(number(a), unary(cosine, mul(b, t))),
				div_e(mul(number(n.minus(c, n.times(a, h))), unary(sine, mul(b, t))), b),
			)
			append(&terms, mul(unary("exp", mul(number(n.opposite(h)), t)), part))
		} else { return nil }
	}
	return sum(terms[:])
}

// linear_ode solves y' = a*y+b using an integrating factor and optional initial data.
//
// Mathematical definition:
//   With m = exp(-integral(a,x)), (m*y)' = m*b.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - x0: Symbolic expression.
//   - y0: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
linear_ode :: proc(a, b, x, x0, y0: E) -> E {
	c := sym("C")
	if free(a, x) && free(b, x) && !is_int(a, 0) {
		offset := div_e(b, a)
		if x0 != nil { return sub(mul(add(y0, offset), unary("exp", mul(a, sub(x, x0)))), offset) }
		return sub(mul(c, unary("exp", mul(a, x))), offset)
	}
	primitive := antiderivative(a, x, 0)
	if primitive == nil { return nil }
	integrating := unary("exp", minus(primitive))
	part := antiderivative(identities(mul(integrating, b)), x, 0)
	if part == nil { return nil }
	if x0 != nil { c = sub(mul(at(integrating, x, x0), y0), at(part, x, x0)) }
	return identities(mul(unary("exp", primitive), add(part, c)))
}

// first_order solves linear and Bernoulli equations with a rational exponent in y.
//
// Mathematical definition:
//   For y' = a*y+b*y^p, the substitution z = y^(1-p) gives a linear equation.
//
// Input parameters:
//   - f: Symbolic expression.
//   - y: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - x0: Symbolic expression.
//   - y0: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
first_order :: proc(f, y, x, x0, y0: E) -> E {
	a, b := int_e(0), int_e(0)
	exponent: E
	for term in flatten(.Sum, {expand(f)}) {
		c, p := int_e(1), int_e(0)
		for v in flatten(.Product, {term}) {
			if v == y {
				p = int_e(1)
			} else if v.kind == .Power && v.args[0] == y && v.args[1].kind == .Number {
				p = v.args[1]
			} else if free(v, y) {
				c = mul(c, v)
			} else {
				return nil
			}
		}
		if is_int(p, 1) {
			a = add(a, c)
			continue
		}
		if exponent != nil && exponent != p { return nil }
		exponent = p
		b = add(b, c)
	}
	if exponent == nil || is_int(exponent, 0) { return linear_ode(a, b, x, x0, y0) }
	p := sub(int_e(1), exponent)
	start: E
	if x0 != nil {
		if is_int(y0, 0) { return nil }
		start = pow(y0, p)
	}
	v := linear_ode(mul(p, a), mul(p, b), x, x0, start)
	if v == nil { return nil }
	return pow(v, powi(p, -1))
}

// second_order solves a*y'' + b*y' + c*y = 0 for rational constant coefficients.
//
// Mathematical definition:
//   A trial solution exp(r*x) leads to a*r^2+b*r+c = 0.
//
// Input parameters:
//   - a: Symbolic expression.
//   - b: Symbolic expression.
//   - c: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
second_order :: proc(a, b, c, x: E) -> E {
	if a.kind != .Number || b.kind != .Number || c.kind != .Number || is_int(a, 0) { return nil }
	d := sub(powi(b, 2), mul(int_e(4), a, c))
	r := div_e(minus(b), mul(int_e(2), a))
	u, v := sym("C1"), sym("C2")
	base := unary("exp", mul(r, x))
	if is_int(d, 0) { return mul(base, add(u, mul(v, x))) }
	if negative(d) {
		w := div_e(sqrt_e(minus(d)), mul(int_e(2), a))
		return mul(base, add(mul(u, unary("cos", mul(w, x))), mul(v, unary("sin", mul(w, x)))))
	}
	roots := quadratic(a, b, c)
	return add(mul(u, unary("exp", mul(roots[0], x))), mul(v, unary("exp", mul(roots[1], x))))
}

// differential routes transforms and differential equations with explicit variable arguments.
//
// Mathematical definition:
//   Solve the selected equation or transform using the stated independent variables.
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
differential :: proc(name: string, a: []E) -> E {
	v: E
	switch name {
	case "laplace", "inverse_laplace", "ilaplace", "ode", "dsolve":
		if (len(a) != 3 && !(len(a) == 5 && (name == "ode" || name == "dsolve"))) ||
		   a[1].kind != .Symbol ||
		   a[2].kind != .Symbol ||
		   a[1] == a[2] { return fail("expected an expression and two distinct symbols") }
		if name == "laplace" { v = laplace(a[0], a[1], a[2], 0) } else if name == "ode" || name == "dsolve" {
			x0, y0: E
			if len(a) == 5 { x0, y0 = a[3], a[4] }
			v = first_order(a[0], a[1], a[2], x0, y0)
		} else { v = inverse_laplace(a[0], a[1], a[2]) }
	case "ode2":
		if len(a) != 4 || a[3].kind != .Symbol { return fail("expected ode2(a,b,c,x)") }
		v = second_order(a[0], a[1], a[2], a[3])
	case:
		return nil
	}
	if v == nil { return call(name, ..a) }
	return v
}
