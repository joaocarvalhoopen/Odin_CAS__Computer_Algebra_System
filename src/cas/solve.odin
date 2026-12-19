package cas

import n "../num"
import "core:slice"

// sturm builds the signed remainder chain of the square-free part of p.
//
// Mathematical definition:
//   Each entry after the first two is a positive multiple of a negated remainder.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed []Poly value.
sturm :: proc(p: Poly) -> []Poly {
	if len(p) < 2 { return nil }
	x := p_quo(p, p_gcd(p, p_derivative(p)))
	y := p_derivative(x)
	chain: [dynamic]Poly
	append(&chain, x, y)
	for len(y) > 1 {
		_, r := p_divmod(x, y)
		if len(r) == 0 { break }
		x, y = y, p_scale(r, n.q(-1))
		append(&chain, y)
	}
	for &f in chain { f = p_scale(f, n.divide(n.q(1), content(f))) }
	return chain[:]
}

// sign_at evaluates an integral polynomial at a rational using homogeneous Horner steps.
//
// Mathematical definition:
//   sign(p(x)) equals the sign after clearing positive denominators.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - x: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
sign_at :: proc(p: Poly, x: n.Q) -> int {
	v := p[len(p) - 1].n
	scale := n.integer(1)
	for i := len(p) - 2; i >= 0; i -= 1 {
		scale = n.mul(scale, x.d)
		v = n.add(n.mul(v, x.n), n.mul(p[i].n, scale))
	}
	return n.compare(v, n.Z{})
}

// variations counts sign changes, omitting vanishing members of a Sturm chain.
//
// Mathematical definition:
//   Count adjacent sign changes after dropping zeros.
//
// Input parameters:
//   - chain: Sequence of rational polynomials.
//   - x: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
variations :: proc(chain: []Poly, x: n.Q) -> int {
	count, prev := 0, 0
	for p in chain {
		s := sign_at(p, x)
		if s == 0 { continue }
		if prev != 0 && s != prev { count += 1 }
		prev = s
	}
	return count
}

// root_count counts distinct real zeros in the closed interval [a,b].
//
// Mathematical definition:
//   V(a)-V(b) counts roots in (a,b]. Include a when it is a root.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
root_count :: proc(p: Poly, a, b: n.Q) -> int {
	if len(p) < 2 { return 0 }
	if n.cmp(a, b) > 0 { return root_count(p, b, a) }
	chain := sturm(p)
	return variations(chain, a) - variations(chain, b) + int(sign_at(chain[0], a) == 0)
}

// root_bound gives a Cauchy bound strictly beyond all real roots.
//
// Mathematical definition:
//   Every root has magnitude below 1 + max(|p[i]/lc(p)|) or the chosen larger bound.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
root_bound :: proc(p: Poly) -> n.Q {
	b := n.integer(1)
	for c in p[:len(p) - 1] {
		d := n.ceil(n.ratio(n.mag(n.mul(c.n, p[len(p) - 1].d)), n.mag(n.mul(c.d, p[len(p) - 1].n))))
		if n.compare(d, b) > 0 { b = d }
	}
	return n.whole(n.add(b, n.integer(1)))
}


// isolate produces certified rational intervals of width at most 10^(-digits).
//
// Mathematical definition:
//   Each returned interval contains one distinct root and has width <= 10^(-digits).
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//   - digits: Requested decimal places.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
isolate :: proc(p: Poly, digits: int) -> E {
	if len(p) == 0 { return fail("zero polynomial has infinitely many roots") }
	if len(p) == 1 { return list(nil) }
	if digits < 0 ||
	   digits > work_limit(.root_digits) { return fail("expected decimal places within :limit root_digits") }
	scale := n.power(n.integer(10), digits)
	out: [dynamic]E
	for pair in root_intervals(p, scale) { append(&out, list({number(pair.lo), number(pair.hi)})) }
	return list(out[:])
}

// quadratic returns the distinct solutions of a*x^2 + b*x + c = 0.
//
// Mathematical definition:
//   x = (-b +/- sqrt(b^2-4*a*c))/(2*a) when a != 0.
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
quadratic :: proc(a, b, c: E) -> []E {
	roots := make([dynamic]E)
	if is_int(a, 0) {
		if !is_int(b, 0) { append(&roots, div_e(minus(c), b)) }
		return roots[:]
	}
	d := sqrt_e(sub(powi(b, 2), mul(int_e(4), a, c)))
	den := mul(int_e(2), a)
	append(&roots, div_e(sub(minus(b), d), den))
	if !is_int(d, 0) { append(&roots, div_e(add(minus(b), d), den)) }
	return roots[:]
}

// exact_roots represents every distinct root by a radical expression or an indexed algebraic value.
//
// Mathematical definition:
//   Solve each distinct supported factor of p separately.
//
// Input parameters:
//   - p: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   A root list and whether every factor was solved.
exact_roots :: proc(p: Poly) -> ([]E, bool) {
	v: [dynamic]E
	for f in factors(p) {
		if len(f.p) > 5 {
			append(&v, ..jordan_roots(f.p))
			continue
		}
		if len(f.p) == 4 {
			append(&v, ..cubic(number(f.p[2]), number(f.p[1]), number(f.p[0])))
			continue
		}
		if len(f.p) == 5 {
			append(&v, ..quartic(number(f.p[3]), number(f.p[2]), number(f.p[1]), number(f.p[0])))
			continue
		}
		append(&v, ..quadratic(number(coeff(f.p, 2)), number(f.p[1]), number(f.p[0])))
	}
	return v[:], true
}

// symbolic_coeffs recognizes a polynomial in x with expression coefficients up to degree two.
//
// Mathematical definition:
//   Recognize a = c[0]+c[1]*x+c[2]*x^2.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The three coefficients and recognition flag.
symbolic_coeffs :: proc(a, x: E) -> ([3]E, bool) {
	v := [3]E{int_e(0), int_e(0), int_e(0)}
	for term in flatten(.Sum, {expand(a)}) {
		c, d := int_e(1), 0
		for f in flatten(.Product, {term}) {
			if f == x {
				d += 1
			} else if f.kind == .Power && f.args[0] == x && is_int(f.args[1], 2) {
				d += 2
			} else if free(f, x) {
				c = mul(c, f)
			} else {
				return v, false
			}
		}
		if d > 2 { return v, false }
		v[d] = add(v[d], c)
	}
	return v, true
}

// radical_equation isolates one square root and checks rational candidates in the original equation.
//
// Mathematical definition:
//   sqrt(g) = h implies g = h^2. The converse also requires h >= 0 on the real domain.
//
// Input parameters:
//   - terms: Summands of the residual.
//   - f: Original equation residual.
//   - x: Variable to solve for.
//
// Output parameters:
//   None.
//
// Return values:
//   Verified rational solutions, or nil if the equation needs another method.
radical_equation :: proc(terms: []E, f, x: E) -> E {
	for term in terms {
		c, radical := split_coeff(term)
		if radical == nil || radical.kind != .Power || radical.args[1] != rat(1, 2) || free(radical, x) {
			continue
		}
		h := div_e(sub(term, f), number(c))
		p, ok := polynomial(sub(radical.args[0], powi(h, 2)), x)
		if !ok || len(p) == 0 { return nil }
		candidates, solved := exact_roots(p)
		if !solved { return nil }
		verified: [dynamic]E
		for r in candidates {
			if r.kind != .Number { return nil }
			if is_int(at(f, x, r), 0) { append(&verified, r) }
		}
		return list(verified[:])
	}
	return nil
}

// solve_scalar solves factorable equations, preserving unknown solution sets symbolically.
//
// Mathematical definition:
//   A solution makes the residual vanish where the equation is defined.
//
// Input parameters:
//   - eq: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
solve_scalar :: proc(eq, x: E) -> E {
	if eq.kind == .Relation && eq.name != "=" { return inequality(eq, x) }
	f := equation_zero(eq)
	if is_int(f, 0) { return sym("all") }
	if f == engine().bad { return engine().bad }
	p, q, ok := rational_parts(f, x)
	if ok {
		if len(p) == 0 { return sym("all") }
		if roots, complete := exact_roots(p); complete {
			out: [dynamic]E
			for r in roots {
				if r.kind == .Number && n.zero(p_eval(q, r.value).n) { continue }
				append(&out, r)
			}
			return list(out[:])
		}
	}
	if v, yes := symbolic_coeffs(f, x);
	   yes && (!is_int(v[1], 0) || !is_int(v[2], 0)) { return list(quadratic(v[2], v[1], v[0])) }
	terms := flatten(.Sum, {f})
	if v := radical_equation(terms, f, x); v != nil { return v }
	varpart, constant := int_e(0), int_e(0)
	for t in terms {
		if free(t, x) { constant = add(constant, t) } else { varpart = add(varpart, t) }
	}
	c, base := split_coeff(varpart)
	if base != nil {
		rhs := div_e(minus(constant), number(c))
		if base == mul(x, unary("exp", x)) { return list({unary("lambert_w", rhs)}) }
		if base.kind == .Call && len(base.args) == 1 && base.args[0] == x {
			switch base.name {
			case "exp":
				if rhs.kind == .Number && !positive(rhs) { return list(nil) }
				return list({unary("ln", rhs)})
			case "ln":
				return list({unary("exp", rhs)})
			case "sin", "cos", "tan":
				if base.name != "tan" &&
				   rhs.kind == .Number &&
				   n.compare(n.mag(rhs.value.n), rhs.value.d) > 0 { return list(nil) }
				t := unary(cat("a", base.name), rhs)
				pi := sym("pi")
				period := mul(int_e(2), pi, sym("k"))
				if base.name == "tan" { return list({add(t, mul(pi, sym("k")))}) }
				if base.name == "cos" { return list({add(period, t), sub(period, t)}) }
				return list({add(period, t), sub(add(period, pi), t)})
			}
		}
		if base == sqrt_e(x) && rhs.kind == .Number {
			if rhs.value.n.negative { return list(nil) }
			return list({powi(rhs, 2)})
		}
	}
	return call("solve", eq, x)
}

// rational_less orders breakpoint values on the real line.
//
// Mathematical definition:
//   Compare rational breakpoints by exact cross multiplication.
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
rational_less :: proc(a, b: n.Q) -> bool { return n.cmp(a, b) < 0 }

// inequality samples every open sign cell separated by rational roots and poles.
//
// Mathematical definition:
//   On each open interval between zeros and poles a rational function has constant sign.
//
// Input parameters:
//   - eq: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
inequality :: proc(eq, x: E) -> E {
	p, q, ok := rational_parts(sub(eq.args[0], eq.args[1]), x)
	if !ok { return call("solve", eq, x) }
	points: [dynamic]n.Q
	for f in ([]Poly{p, q}) {
		roots, done := exact_roots(f)
		if !done { return call("solve", eq, x) }
		for r in roots {
			if r.kind != .Number { return call("solve", eq, x) }
			append(&points, r.value)
		}
	}
	slice.sort_by(points[:], rational_less)
	parts: [dynamic]E
	for i in 0 ..= len(points) {
		l, r := signed_inf(-1), signed_inf(1)
		t := n.q(0)
		if i > 0 {
			l = number(points[i - 1])
			t = n.plus(l.value, n.q(1))
		}
		if i < len(points) {
			r = number(points[i])
			t = n.minus(r.value, n.q(1))
			if i > 0 { t = n.times(n.plus(l.value, r.value), n.frac(1, 2)) }
		}
		s := n.cmp(n.times(p_eval(p, t), p_eval(q, t)), n.q(0))
		if eq.name == "!=" && s != 0 ||
		   eq.name == "<" && s < 0 ||
		   eq.name == "<=" && s <= 0 ||
		   eq.name == ">" && s > 0 ||
		   eq.name == ">=" && s >= 0 {
			append(&parts, call("open", l, r))
		}
		if (eq.name == "<=" || eq.name == ">=") &&
		   i < len(points) &&
		   n.zero(p_eval(p, points[i]).n) { append(&parts, r) }
	}
	return list(parts[:])
}

// decimal_roots rounds distinct real roots with certified decimal-place accuracy.
//
// Mathematical definition:
//   Each bracket contains one root and spans at most one rounding boundary.
//   At a boundary, Sturm counts distinguish the two sides and exact substitution detects ties.
//
// Input parameters:
//   - p: A nonzero rational polynomial in ascending degree order.
//   - digits: Requested decimal places within the current root budget.
//
// Output parameters:
//   None.
//
// Return values:
//   An ordered list of rounded decimal roots.
decimal_roots :: proc(p: Poly, digits: int) -> E {
	if digits < 0 ||
	   digits > work_limit(.root_digits) { return fail("expected decimal places within :limit root_digits") }
	scale := n.power(n.integer(10), digits)
	brackets := root_intervals(p, n.mul(scale, n.integer(10)))
	if engine().err != "" || engine().exhausted != "" { return engine().bad }
	chain: []Poly
	out: [dynamic]E
	for pair in brackets {
		lo, hi := pair.lo, pair.hi
		l := n.directed(n.mul(lo.n, scale), lo.d, .Nearest)
		r := n.directed(n.mul(hi.n, scale), hi.d, .Nearest)
		if n.compare(l, r) != 0 {
			if chain == nil { chain = sturm(p) }
			boundary := n.ratio(n.add(l, r), n.shift(scale, 1))
			if sign_at(chain[0], boundary) == 0 {
				if !boundary.n.negative { l = r }
			} else if variations(chain, lo) == variations(chain, boundary) {
				l = r
			}
		}
		append(&out, intern(.Decimal, n.decimal(l, digits)))
	}
	return list(out[:])
}

// solver dispatches equation solving, closed-interval root counts, and real isolation.
//
// Mathematical definition:
//   Select equation solving or Sturm root analysis.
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
solver :: proc(name: string, a: []E) -> E {
	switch name {
	case "solve", "roots", "isolate", "nroots", "root_count", "sturm":
	case:
		return nil
	}
	if len(a) < 2 || a[1].kind != .Symbol { return fail("expected expression and variable") }
	f, x := a[0], a[1]
	if name == "solve" || name == "roots" {
		if len(a) != 2 { return fail("expected an equation and a variable") }
		return solve_scalar(f, x)
	}
	p, ok := polynomial(equation_zero(f), x)
	if !ok || len(p) == 0 { return fail("expected a nonzero polynomial") }
	if name == "root_count" {
		if len(a) != 4 ||
		   a[2].kind != .Number ||
		   a[3].kind != .Number { return fail("expected root_count(p,x,lo,hi)") }
		return int_e(root_count(p, a[2].value, a[3].value))
	}
	if name == "sturm" {
		if len(a) != 2 { return fail("expected a polynomial and a variable") }
		v: [dynamic]E
		for t in sturm(p) { append(&v, from_poly(t, x)) }
		return list(v[:])
	}
	digits := 6
	if name == "nroots" { digits = engine().precision }
	if len(a) > 3 { return fail("expected a polynomial, variable and optional decimal places") }
	if len(a) == 3 { digits = small(a[2], -1) }
	if name == "nroots" { return decimal_roots(p, digits) }
	return isolate(p, digits)
}
