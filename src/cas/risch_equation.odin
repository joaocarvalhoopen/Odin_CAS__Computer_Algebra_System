package cas

import n "../num"

// log_factors gathers distinct nonconstant irreducibles of an ordinary polynomial.
//
// Mathematical definition:
//   The logarithmic derivative of a product is the sum of those of its factors.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - v: Symbolic expression.
//   - out: Destination expression list.
//
// Output parameters:
//   out receives the extracted factors.
//
// Return values:
//   None.
log_factors :: proc(r: ^Tower, v: E, out: ^[dynamic]E) {
	if v.kind == .Number || tower_done(r) { return }
	if v.kind == .Product {
		for t in v.args { log_factors(r, t, out) }
		return
	}
	if v.kind == .Power && integer_arg(v.args[1]) { log_factors(r, v.args[0], out); return }
	if expansion_bound(v) > 1000 { r.unsupported = true; return }
	f := factor_multi(v)
	for t in flatten(.Product, {f}) {
		h := t
		if t.kind == .Power { h = t.args[0] }
		if h.kind == .Number { continue }
		found := false
		for u in out^ {
			if h == u {
				found = true
				break
			}
		}
		if !found { append(out, h) }
	}
}

// rational_span solves a linear combination of tower elements over the rational constants.
// A common denominator turns each monomial into one exact scalar equation.
//
// Mathematical definition:
//   Solve target = sum(c[j]*columns[j]) with rational constants c[j].
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - target: Field element to express in the column span.
//   - columns: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The coefficient vector and a consistency flag.
rational_span :: proc(r: ^Tower, target: E, columns: []E) -> ([]n.Q, bool) {
	k := len(columns)
	if r.symbolic || r.algebraic || len(r.levels) > len(Monomial{}) {
		c, ok := constant_span(r, target, columns)
		if !ok { return nil, false }
		out := zeros(k)
		for v, i in c {
			if v.kind != .Number { return nil, false }
			out[i] = v.value
		}
		return out, true
	}
	if is_int(target, 0) { return zeros(k), true }
	if k == 0 || tower_done(r) { return nil, false }
	nums, dens := make([]E, k + 1), make([]E, k + 1)
	common := int_e(1)
	for j in 0 ..= k {
		e := target if j == k else columns[j]
		nums[j], dens[j] = together_parts(e)
		known := false
		for d in dens[:j] {
			if d == dens[j] {
				known = true
				break
			}
		}
		if !known { common = mul(common, dens[j]) }
	}
	vars := make([]E, len(r.levels))
	for g, i in r.levels { vars[i] = g.t }
	ring := Ring {
		vars  = vars,
		order = "lex",
	}
	rows: map[Monomial]Poly
	for j in 0 ..= k {
		a := mul(nums[j], div_e(common, dens[j]))
		if expansion_bound(a) > 2000 { r.unsupported = true; return nil, false }
		for key, c in sparse_poly(&ring, a) {
			row, ok := rows[key]
			if !ok { row = zeros(k + 1); rows[key] = row }
			row[j] = c
		}
	}
	basis := make([]Poly, k)
	for _, row in rows {
		pivoted := false
		for j in 0 ..< k {
			if n.zero(row[j].n) { continue }
			c := row[j]
			if basis[j] == nil {
				for i in j ..= k { row[i] = n.divide(row[i], c) }
				basis[j] = row; pivoted = true; break
			}
			for i in j ..= k { row[i] = n.minus(row[i], n.times(c, basis[j][i])) }
		}
		if !pivoted && !n.zero(row[k].n) { return nil, false }
	}
	solution := zeros(k)
	for j := k - 1; j >= 0; j -= 1 {
		row := basis[j]
		if row == nil { continue }
		v := row[k]
		for i in j + 1 ..< k { v = n.minus(v, n.times(row[i], solution[i])) }
		solution[j] = v
	}
	return solution, true
}

// logarithmic_derivative seeks v and integer k with D(v)/v = b + k*a.
// Ordinary divisors of v must be poles of b, a or the coefficient derivations.
// Exponential generators are the additional special factors.
//
// Mathematical definition:
//   Solve b+k*a = D(v)/v over the indicated subfield.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - b: Symbolic expression.
//   - a: Symbolic expression.
//   - allow_rational: Test dependence with rational instead of integral weights.
//
// Output parameters:
//   None.
//
// Return values:
//   The rational factor, integer shift and success flag. Rational mode only tests dependence.
logarithmic_derivative :: proc(r: ^Tower, index: int, b, a: E, allow_rational := false) -> (E, int, bool) {
	if is_int(b, 0) { return int_e(1), 0, true }
	if index < 0 { return nil, 0, false }
	divisors: [dynamic]E
	for e in ([2]E{b, a}) {
		if e == nil { continue }
		_, q := together_parts(e)
		log_factors(r, q, &divisors)
	}
	for i in 1 ..= index {
		g := r.levels[i]
		_, q := together_parts(g.d)
		log_factors(r, q, &divisors)
		if g.exponential { log_factors(r, g.t, &divisors) }
	}
	columns: [dynamic]E
	if a != nil { append(&columns, minus(a)) }
	for p in divisors { append(&columns, tower_normal(r, div_e(tower_derivative(r, p), p))) }
	coefficients, ok := rational_span(r, b, columns[:])
	if !ok { return nil, 0, false }
	if allow_rational { return nil, 0, true }
	powers := make([]int, len(coefficients))
	for c, i in coefficients {
		if !n.one(c.d) { return nil, 0, false }
		powers[i] = n.small(c.n, work_limit(.field_degree) + 1, work_limit(.field_degree))
		if powers[i] >
		   work_limit(.field_degree) { exceeded(.field_degree); r.unsupported = true; return nil, 0, false }
	}
	shift := 0
	if a != nil { shift = powers[0]; powers = powers[1:] }
	v := int_e(1)
	for p, i in divisors { v = mul(v, powi(p, powers[i])) }
	return v, shift, true
}

// equation_denominator bounds all finite poles of a solution of D(y)+b*y=c.
// At a normal pole of order m, D(y) has order m+1. A simple pole in b
// can cancel that leading term only when its differential residue is m.
//
// Mathematical definition:
//   Bound ordinary poles from the forcing denominator and resonant integer residues.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - b: Reduced fraction in the current generator.
//   - c: Reduced fraction in the current generator.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
equation_denominator :: proc(r: ^Tower, index: int, b, c: TFrac) -> E {
	level := r.levels[index]
	t := level.t
	qc := c.q
	min_order := 0
	if level.exponential {
		for len(qc) > 1 && is_int(qc[0], 0) { qc = qc[1:]; min_order -= 1 }
		if len(b.q) > 0 && !is_int(b.q[0], 0) {
			b0 := tower_normal(r, div_e(tp_coeff(b.p, 0), b.q[0]))
			if _, shift, ok := logarithmic_derivative(r, index - 1, b0, level.d);
			   ok { min_order = min(min_order, shift) }
		}
	}
	den := tp_constant(int_e(1))
	for layer in tp_layers(r, qc) {
		den = tp_mul(r, den, tp_power(r, layer.p, layer.k - 1))
	}
	if len(b.q) > 1 {
		top, _ := together_parts(tp_expr(b.q, t))
		v: [dynamic]E
		log_factors(r, top, &v)
		for p in v {
			if free(p, t) || p == t && level.exponential { continue }
			h := tp_parse(r, p, t)
			if len(h) <= 1 || tower_done(r) { continue }
			h = tp_scale(r, h, powi(h[len(h) - 1], -1))
			cofactor, rem := tp_div(r, b.q, h)
			if len(rem) != 0 || len(tp_gcd(r, h, cofactor)) > 1 { continue }
			rhs := tp_mul(r, cofactor, tp_differential(r, h, index))
			res := tp_mod(r, tp_mul(r, b.p, tp_inverse(r, rhs, h)), h)
			if len(res) != 1 || !integer_arg(res[0]) || !positive(res[0]) { continue }
			k := small(res[0], work_limit(.field_degree) + 1, work_limit(.field_degree))
			if k > work_limit(.field_degree) { exceeded(.field_degree); r.unsupported = true; return int_e(1) }
			u := tp_power(r, h, k)
			den = tp_mul(r, den, tp_exact(r, u, tp_gcd(r, u, den)))
		}
	}
	return mul(tp_expr(den, t), powi(t, -min_order))
}

// polynomial_equation solves D(y)+b*y=c when b and c are polynomials in the top generator.
//
// Mathematical definition:
//   Solve D(y)+b*y=c with polynomial coefficients in the top generator.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - b: Polynomial over the lower field.
//   - c: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   A polynomial solution and success flag.
polynomial_equation :: proc(r: ^Tower, index: int, b, c: TPoly) -> (E, bool) {
	if tower_done(r) { return nil, false }
	if len(c) == 0 { return int_e(0), true }
	level := r.levels[index]
	t := level.t
	if len(b) > 1 {
		part := c
		out := int_e(0)
		for len(part) > 0 && !tower_done(r) {
			k := len(part) - len(b)
			if k < 0 { return nil, false }
			v := tp_zero(k + 1)
			v[k] = tower_normal(r, div_e(part[len(part) - 1], b[len(b) - 1]))
			out = add(out, tp_expr(v, t))
			reduced := tp_add(r, part, tp_add(r, tp_differential(r, v, index), tp_mul(r, b, v)), true)
			if len(reduced) >= len(part) { r.unsupported = true; return nil, false }
			part = reduced
		}
		return out, true
	}
	b0 := tp_coeff(b, 0)
	if !level.exponential {
		if v, _, exists := logarithmic_derivative(r, index - 1, b0, nil); exists {
			p := tp_scale(r, c, v)
			s, rem, ok := integrate_polynomial(r, index, p, false)
			if !ok || !is_int(rem, 0) { return nil, false }
			return tower_normal(r, div_e(s, v)), true
		}
	}
	y := tp_zero(len(c))
	for j := len(c) - 1; j >= 0; j -= 1 {
		f, g := b0, c[j]
		if level.exponential { f = tower_normal(r, add(f, mul(int_e(j), level.d))) } else if j + 1 < len(c) {
			g = tower_normal(r, sub(g, mul(int_e(j + 1), level.d, y[j + 1])))
		}
		u, ok := solve_rde(r, index - 1, f, g)
		if !ok { return nil, false }
		y[j] = u
	}
	return tp_expr(y, t), true
}

// equation_degree bounds the polynomial unknown at infinity, allowing a homogeneous leading coefficient.
//
// Mathematical definition:
//   Compare the highest powers in a*D(y)+b*y=c and include exceptional cancellations.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//   - c: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
equation_degree :: proc(r: ^Tower, index: int, a, b, c: TPoly) -> int {
	if len(a) == 0 || tower_done(r) { return -1 }
	if len(b) > len(a) { return len(c) - len(b) }
	level := r.levels[index]
	b0 := tower_normal(r, div_e(tp_coeff(b, len(a) - 1), a[len(a) - 1]))
	bound := len(c) - len(a)
	if level.exponential {
		if _, k, ok := logarithmic_derivative(r, index - 1, b0, level.d); ok { bound = max(bound, k) }
		return bound
	}
	if _, _, ok := logarithmic_derivative(r, index - 1, b0, nil); !ok { return bound }
	// After removing the leading logarithmic derivative, a degree above
	// deg(c/a)+1 requires D(v) = -(next + degree*D(t)) in the lower field.
	bound = max(0, bound + 1)
	next := tower_normal(r, div_e(sub(tp_coeff(b, len(a) - 2), mul(b0, tp_coeff(a, len(a) - 2))), a[len(a) - 1]))
	if is_int(next, 0) { return bound }
	coefficient := next
	if index > 0 {
		_, rem, ok := tower_integrate(r, index - 1, next, false)
		if !ok || is_int(rem, 0) { return bound }
		_, b1, possible := absorb_log_derivatives(r, index, rem)
		if !possible { return bound }
		coefficient = b1
	}
	if integer_arg(coefficient) && negative(coefficient) {
		n0 := small(coefficient, -work_limit(.field_degree) - 1, work_limit(.field_degree))
		if n0 < -work_limit(.field_degree) { exceeded(.field_degree); r.unsupported = true }
		bound = max(bound, -n0)
	}
	return bound
}

// special_polynomial_equation eliminates the denominator of the leading derivative by modular substitution.
//
// Mathematical definition:
//   Substitute y=a*z+v where b*v=c mod a, reducing the polynomial degree bound.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//   - c: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   A solution and success flag.
special_polynomial_equation :: proc(r: ^Tower, index: int, a, b, c: TPoly) -> (E, bool) {
	t := r.levels[index].t
	multiplier, offset := int_e(1), int_e(0)
	lhs, coef, rhs := a, b, c
	bound := equation_degree(r, index, a, b, c)
	for iteration := 0; iteration <= work_limit(.field_degree) && !tower_done(r); iteration += 1 {
		if len(rhs) == 0 { return offset, true }
		if bound < 0 { return nil, false }
		d := tp_gcd(r, lhs, coef)
		if len(d) > 1 {
			quotient, rem := tp_div(r, rhs, d)
			if len(rem) > 0 { return nil, false }
			lhs, coef, rhs = tp_exact(r, lhs, d), tp_exact(r, coef, d), quotient
		}
		if len(lhs) == 0 { r.unsupported = true; return nil, false }
		if len(lhs) == 1 {
			inv := powi(lhs[0], -1)
			u, ok := polynomial_equation(r, index, tp_scale(r, coef, inv), tp_scale(r, rhs, inv))
			if !ok { return nil, false }
			return tower_normal(r, add(offset, mul(multiplier, u))), true
		}
		v := tp_mod(r, tp_mul(r, rhs, tp_inverse(r, coef, lhs)), lhs)
		if len(v) - 1 > bound { return nil, false }
		bound -= len(lhs) - 1
		rhs = tp_add(
			r,
			tp_exact(r, tp_add(r, rhs, tp_mul(r, coef, v), true), lhs),
			tp_differential(r, v, index),
			true,
		)
		coef = tp_add(r, coef, tp_differential(r, lhs, index))
		offset = add(offset, mul(multiplier, tp_expr(v, t)))
		multiplier = mul(multiplier, tp_expr(lhs, t))
	}
	r.unsupported = true
	return nil, false
}

// solve_rde solves and verifies a first-order Risch differential equation over the indicated subfield.
//
// Mathematical definition:
//   D(y)+b*y=c over the current rational function field.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - b: Symbolic expression.
//   - c: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A checked field solution and success flag.
solve_rde :: proc(r: ^Tower, index: int, b, c: E) -> (E, bool) {
	if tower_done(r) { return nil, false }
	if is_int(c, 0) { return int_e(0), true }
	if index < 0 {
		if is_int(b, 0) { return nil, false }
		return div_e(c, b), true
	}
	if is_int(b, 0) {
		v, rem, ok := tower_integrate(r, index, c, false)
		if !ok || !is_int(rem, 0) { return nil, false }
		return v, true
	}
	if len(r.levels[index].modulus) > 0 {
		ratio := tower_normal(r, div_e(c, b))
		if tower_index(r, ratio) < 0 && !tower_done(r) { return ratio, true }
		if u, ok := algebraic_equation(r, index, b, c); ok { return u, true }
		if u, ok := simple_algebraic_part(r, index, c, false, b); ok { return u, true }
		return exact_algebraic_part(r, index, c, b)
	}
	bf, cf := tower_fraction(r, b, index), tower_fraction(r, c, index)
	den := equation_denominator(r, index, bf, cf)
	if tower_done(r) { return nil, false }
	f := tower_fraction(r, tower_normal(r, sub(b, div_e(tower_derivative(r, den), den))), index)
	g := tower_fraction(r, tower_normal(r, mul(c, den)), index)
	lhs := tp_mul(r, f.q, g.q)
	coef := tp_mul(r, f.p, g.q)
	rhs := tp_mul(r, g.p, f.q)
	y, ok := special_polynomial_equation(r, index, lhs, coef, rhs)
	if !ok || tower_done(r) { return nil, false }
	u := tower_normal(r, div_e(y, den))
	residual := tower_normal(r, sub(add(tower_derivative(r, u), mul(b, u)), c))
	if !is_int(residual, 0) { r.unsupported = true; return nil, false }
	return u, true
}
