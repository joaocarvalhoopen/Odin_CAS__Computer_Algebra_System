package cas

// constant_normal reduces arithmetic in the field of expressions independent of x.
// Non-rational atoms retain their exact identities. All divisions assume the
// denominator is nonzero on the branch under consideration.
//
// Mathematical definition:
//   Each coefficient is constant under D and rational expressions are reduced on their common domain.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
constant_normal :: proc(r: ^Tower, e: E) -> E {
	if e == nil || e == engine().bad { r.unsupported = true; return int_e(0) }
	if e.kind != .Sum && e.kind != .Product && e.kind != .Power { return e }
	if v, ok := r.constants[e]; ok { return v }
	if e.kind == .Power && !integer_arg(e.args[1]) { return e }
	num, den := together_parts(e)
	if !r.constant_field && contains_algebraic_atom(den) {
		if v := reduce_constant_quotient(e); v != nil {
			r.constants[e] = v
			return v
		}
		r.unsupported = true
		return int_e(0)
	}
	if expansion_bound(num) > 2000 || expansion_bound(den) > 2000 { r.unsupported = true; return int_e(0) }
	u, v := expand(num), expand(den)
	if is_int(v, 0) || v == engine().bad { r.unsupported = true; return int_e(0) }
	out := div_e(u, v)
	// Retain a smaller factored representation when expansion adds no cancellation.
	if !is_int(out, 0) && out.cost > e.cost { out = e }
	r.constants[e] = out
	return out
}

// insert_constant_row eliminates one equation in a linear system over the constant field.
//
// Mathematical definition:
//   Normalize the first available nonzero pivot and eliminate earlier pivots.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - basis: Ordered generator list.
//   - row: Polynomial over the lower field.
//
// Output parameters:
//   Independent rows extend the echelon basis.
//
// Return values:
//   True if the augmented system remains consistent.
insert_constant_row :: proc(r: ^Tower, basis: []TPoly, row: TPoly) -> bool {
	k := len(basis)
	for j in 0 ..< k {
		c := constant_normal(r, row[j])
		if is_int(c, 0) { continue }
		if basis[j] == nil {
			for i in j ..= k { row[i] = constant_normal(r, div_e(row[i], c)) }
			basis[j] = row
			return !tower_done(r)
		}
		for i in j ..= k { row[i] = constant_normal(r, sub(row[i], mul(c, basis[j][i]))) }
	}
	return is_int(constant_normal(r, row[k]), 0) && !tower_done(r)
}

// span_equations clears one generator's denominators at a time and compares polynomial coefficients.
//
// Mathematical definition:
//   After clearing the common denominator an identity holds if each coefficient vanishes.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - basis: Ordered generator list.
//   - row: Polynomial over the lower field.
//
// Output parameters:
//   Independent rows extend the echelon basis.
//
// Return values:
//   True when all coefficient constraints are consistent.
span_equations :: proc(r: ^Tower, index: int, basis: []TPoly, row: TPoly) -> bool {
	if tower_done(r) { return false }
	if index < 0 { return insert_constant_row(r, basis, row) }
	polys := make([]TPoly, len(row))
	denoms := make([]TPoly, len(row))
	common := tp_constant(int_e(1))
	for c, i in row {
		f := tower_fraction(r, c, index)
		if tower_done(r) { return false }
		polys[i], denoms[i] = f.p, f.q
		if len(f.q) > 1 {
			g := tp_gcd(r, common, f.q)
			common = tp_mul(r, common, tp_exact(r, f.q, g))
		}
	}
	width := 0
	for &p, i in polys {
		if len(p) == 0 { continue }
		if len(common) > 1 { p = tp_mul(r, p, tp_exact(r, common, denoms[i])) }
		width = max(width, len(p))
	}
	for i in 0 ..< width {
		next := tp_zero(len(row))
		for p, j in polys { next[j] = tp_coeff(p, i) }
		if !span_equations(r, index - 1, basis, next) { return false }
	}
	return !tower_done(r)
}

// constant_span solves a field identity for coefficients independent of every active generator.
//
// Mathematical definition:
//   Solve target = sum(c[j]*columns[j]) for c[j] independent of the generators.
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
constant_span :: proc(r: ^Tower, target: E, columns: []E) -> (TPoly, bool) {
	k := len(columns)
	basis := make([]TPoly, k)
	row := tp_zero(k + 1)
	copy(row, columns)
	row[k] = target
	if !span_equations(r, len(r.levels) - 1, basis, row) { return nil, false }
	v := tp_zero(k)
	for j := k - 1; j >= 0; j -= 1 {
		if basis[j] == nil { continue }
		c := basis[j][k]
		for i in j + 1 ..< k { c = sub(c, mul(basis[j][i], v[i])) }
		v[j] = constant_normal(r, c)
	}
	return v, !tower_done(r)
}

// constant_quadratic integrates a linear numerator over a monic quadratic with fixed coefficients.
//
// Mathematical definition:
//   Complete the square in t and integrate the log derivative and residual reciprocal.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - h: Polynomial over the lower field.
//   - p: Polynomial over the lower field.
//   - t: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   A primitive or nil for a repeated quadratic root.
constant_quadratic :: proc(r: ^Tower, h, p: TPoly, t: E) -> E {
	offset := constant_normal(r, mul(rat(1, 2), h[1]))
	d := constant_normal(r, sub(h[0], powi(offset, 2)))
	if is_int(d, 0) { return nil }
	x := add(t, offset)
	b := tp_coeff(p, 1)
	c := constant_normal(r, sub(tp_coeff(p, 0), mul(b, offset)))
	q := tp_expr(h, t)
	log := log_abs(q)
	if !real_expr(q) || positive(d) { log = unary("ln", q) }
	first := mul(rat(1, 2), b, log)
	if is_int(c, 0) { return first }
	if negative(d) {
		magnitude := minus(d)
		s := sqrt_e(magnitude)
		if magnitude.kind == .Power && is_int(magnitude.args[1], 2) { s = magnitude.args[0] }
		ratio := div_e(sub(x, s), add(x, s))
		part := log_abs(ratio)
		if !real_expr(ratio) { part = unary("ln", ratio) }
		return add(first, div_e(mul(c, part), mul(int_e(2), s)))
	}
	s := sqrt_e(d)
	if d.kind == .Power && is_int(d.args[1], 2) { s = d.args[0] }
	return add(first, div_e(mul(c, unary("atan", div_e(x, s))), s))
}

// constant_residue_logs handles parametric residues by exact traces, retaining conjugates in a finite sum.
//
// Mathematical definition:
//   Constant weights on the roots of h yield a finite sum of logarithms.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - h: Polynomial over the lower field.
//   - w: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The log part, polynomial correction and a success flag.
constant_residue_logs :: proc(r: ^Tower, index: int, h, w: TPoly) -> (E, E, bool) {
	g := r.levels[index]
	correction := int_e(0)
	if g.exponential { correction = minus(mul(g.d, tp_trace(r, h, w))) }
	if len(w) == 1 && tower_index(r, w[0]) < 0 {
		arg := tp_expr(h, g.t)
		log := log_abs(arg)
		if !real_expr(arg) { log = unary("ln", arg) }
		return mul(w[0], log), correction, true
	}
	fixed := true
	for c in h {
		if tower_index(r, c) >= 0 {
			fixed = false
			break
		}
	}
	for c in w {
		if tower_index(r, c) >= 0 {
			fixed = false
			break
		}
	}
	if fixed && len(h) == 3 {
		p := tp_mod(r, tp_mul(r, w, TPoly{h[1], int_e(2)}), h)
		if v := constant_quadratic(r, h, p, g.t); v != nil { return v, correction, true }
	}
	if !fixed {
		v := w
		for j in 1 ..< len(h) {
			if tower_index(r, tp_trace(r, h, v)) >= 0 || tower_done(r) { return nil, nil, false }
			if j < len(h) - 1 { v = tp_mod(r, tp_mul(r, v, w), h) }
		}
	}
	return call("logsum", list(h), list(w), g.t), correction, true
}

// contains_algebraic_atom detects a generator inside a constant denominator.
//
// Mathematical definition:
//   A fractional power, i or an indexed root supplies an explicit relation.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
contains_algebraic_atom :: proc(e: E) -> bool {
	if e == sym("i") || is_call(e, "rootof", 2) { return true }
	if e.kind == .Power && e.args[1].kind == .Number && !integer_arg(e.args[1]) { return true }
	if e.kind == .Product || e.kind == .Sum || e.kind == .Power {
		for t in e.args {
			if contains_algebraic_atom(t) {
				return true
			}
		}
	}
	return false
}

// reduce_constant_quotient inverts a denominator modulo all explicit constant relations.
//
// Mathematical definition:
//   Each inverse satisfies a*v = 1 modulo the constant's defining polynomial.
//
// Input parameters:
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced constant or nil if inversion fails.
reduce_constant_quotient :: proc(e: E) -> E {
	x := sym("_constant_base")
	for !free(e, x) && engine().err == "" { x = sym(cat(x.name, "_")) }
	r := Tower {
		source         = e,
		constant_field = true,
		symbolic       = true,
	}
	append(&r.levels, Tower_Level{t = x, original = x, d = int_e(0)})
	exponential_scales(&r, e)
	v := tower_normal(&r, tower_encode(&r, e))
	if tower_done(&r) { return nil }
	return tower_decode(&r, v)
}
