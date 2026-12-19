package cas

// absorb_log_derivatives resolves the rational remainder modulo all primitive generators.
// The coefficient of the current logarithm is returned separately for the next polynomial degree.
//
// Mathematical definition:
//   A coefficient in the span of earlier log derivatives has a primitive in the enlarged field.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - rem: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The lower primitive, coefficient of the current generator and success flag.
absorb_log_derivatives :: proc(r: ^Tower, index: int, rem: E) -> (E, E, bool) {
	zero := int_e(0)
	if is_int(rem, 0) { return zero, zero, true }
	columns, primitives: [dynamic]E
	current := -1
	for j in 1 ..= index {
		g := r.levels[j]
		if g.exponential || len(g.modulus) > 0 { continue }
		v, s, ok := tower_integrate(r, j - 1, g.d, false)
		if !ok || tower_done(r) { return nil, nil, false }
		if is_int(s, 0) { r.independent = false; continue }
		if j == index { current = len(columns) }
		append(&columns, s)
		append(&primitives, minus(v) if j == index else sub(g.t, v))
	}
	cs, ok := constant_span(r, rem, columns[:])
	if !ok { return nil, nil, false }
	out, b := zero, zero
	for c, i in cs {
		out = add(out, mul(c, primitives[i]))
		if i == current { b = c }
	}
	return tower_normal(r, out), b, true
}

// integrate_polynomial solves the polynomial part from highest degree down.
// For t = log(u), the coefficient at t^j is D(b_j)+(j+1)*b_(j+1)*D(t).
//
// Mathematical definition:
//   In an exponential extension solve D(b[j])+j*D(u)*b[j]=p[j] for each nonzero j.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - p: Polynomial over the lower field.
//   - elementary: Allow logarithmic primitives in addition to rational ones.
//
// Output parameters:
//   None.
//
// Return values:
//   The primitive, lower-field remainder and success flag.
integrate_polynomial :: proc(r: ^Tower, index: int, p: TPoly, elementary: bool) -> (E, E, bool) {
	zero := int_e(0)
	if len(p) == 0 { return zero, zero, true }
	level := r.levels[index]
	t := level.t
	out := zero
	if index == 0 {
		for c, j in p { out = add(out, mul(c, rat(1, j + 1), powi(t, j + 1))) }
		return out, zero, true
	}
	work := tp_zero(len(p)); copy(work, p)
	for j := len(work) - 1; j >= 1; j -= 1 {
		if is_int(work[j], 0) { continue }
		if level.exponential {
			y, ok := solve_rde(r, index - 1, mul(int_e(j), level.d), work[j])
			if !ok { return nil, nil, false }
			out = add(out, mul(y, powi(t, j)))
			continue
		}
		y, rem, ok := tower_integrate(r, index - 1, work[j], false)
		if !ok { return nil, nil, false }
		u, b, resolved := absorb_log_derivatives(r, index, rem)
		if !resolved { return nil, nil, false }
		y = tower_normal(r, add(y, u))
		out = add(out, mul(y, powi(t, j)), mul(b, rat(1, j + 1), powi(t, j + 1)))
		work[j - 1] = tower_normal(r, sub(work[j - 1], mul(int_e(j), level.d, y)))
	}
	y, rem, ok := tower_integrate(r, index - 1, work[0], elementary)
	if !ok { return nil, nil, false }
	out = add(out, y)
	if !elementary && !level.exponential && !is_int(rem, 0) {
		if u, b, resolved := absorb_log_derivatives(r, index, rem); resolved {
			out = add(out, u, mul(b, t)); rem = zero
		}
	}
	return out, rem, !tower_done(r)
}

// tower_integrate performs Hermite reduction, residue extraction and polynomial descent.
// In rational mode the returned remainder is the obstruction to a primitive in the field itself.
//
// Mathematical definition:
//   Write the input as a total derivative plus the unreduced remainder.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - e: Symbolic expression.
//   - elementary: Allow logarithmic primitives in addition to rational ones.
//
// Output parameters:
//   None.
//
// Return values:
//   The primitive, remaining obstruction and success flag.
tower_integrate :: proc(r: ^Tower, index: int, e: E, elementary: bool) -> (E, E, bool) {
	if tower_done(r) { return nil, nil, false }
	z := int_e(0)
	if is_int(e, 0) { return z, z, true }
	if index < 0 { return z, e, true }
	level := r.levels[index]
	t := level.t
	if tower_index(r, e) < index && elementary && index > 0 { return tower_integrate(r, index - 1, e, true) }
	if len(level.modulus) > 0 { return algebraic_integrate(r, index, e, elementary) }
	if index == 0 && elementary && !r.symbolic {
		p, q, ok := rational_parts(e, t)
		if !ok { r.unsupported = true; return nil, nil, false }
		if primitive := rational_integral(p, q, t); primitive != nil { return primitive, z, true }
	}
	f := tower_fraction(r, e, index)
	if tower_done(r) { return nil, nil, false }
	whole, rest := tp_div(r, f.p, f.q)
	out, rem := z, z
	q := f.q
	if level.exponential && len(q) > 1 && is_int(q[0], 0) {
		k := 0
		for k < len(q) && is_int(q[k], 0) { k += 1 }
		q = q[k:]
		unit := tp_zero(k + 1); unit[k] = int_e(1)
		piece := tp_mod(r, tp_mul(r, rest, tp_inverse(r, q, unit)), unit)
		rest = tp_exact(r, tp_add(r, rest, tp_mul(r, piece, q), true), unit)
		for c, i in piece {
			if is_int(c, 0) { continue }
			y, ok := solve_rde(r, index - 1, mul(int_e(i - k), level.d), c)
			if !ok { return nil, nil, false }
			out = add(out, mul(y, powi(t, i - k)))
		}
	}
	for layer in tp_layers(r, q) {
		h := layer.p
		m := tp_power(r, h, layer.k)
		inv := tp_inverse(r, tp_exact(r, q, m), m)
		local := tp_mod(r, tp_mul(r, rest, inv), m)
		ratpart, simple := hermite_layer(r, index, h, layer.k, local)
		if tower_done(r) { return nil, nil, false }
		out = add(out, ratpart)
		if len(simple) == 0 { continue }
		if elementary {
			logs, correction, ok := residue_logs(r, index, h, simple)
			if !ok { return nil, nil, false }
			out = add(out, logs)
			whole = tp_add(r, whole, tp_constant(correction))
		} else {
			rem = add(rem, div_e(tp_expr(simple, t), tp_expr(h, t)))
		}
	}
	v, s, ok := integrate_polynomial(r, index, whole, elementary)
	if !ok { return nil, nil, false }
	return add(out, v), tower_normal(r, add(rem, s)), !tower_done(r)
}

// risch_integrate constructs the tower from inside out and checks the derivative of a successful primitive.
//
// Mathematical definition:
//   An elementary primitive is a field element plus a constant linear combination of logarithms.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The primitive if found and a decision flag that excludes unsupported cases.
risch_integrate :: proc(a, x: E) -> (primitive: E, decided: bool) {
	if a == engine().bad || x.kind != .Symbol || engine().err != "" { return nil, false }
	r := Tower {
		source      = a,
		independent = true,
	}
	append(&r.levels, Tower_Level{t = x, original = x, d = int_e(1)})
	form := exp_log_form(a, x)
	exponential_scales(&r, form)
	f := tower_normal(&r, tower_encode(&r, form))
	if tower_done(&r) { return nil, false }
	v, rest, ok := tower_integrate(&r, len(r.levels) - 1, f, true)
	if tower_done(&r) { return nil, false }
	if !ok || !is_int(rest, 0) { return nil, independent_tower(&r) }
	// The differential identity is checked in the rational function field,
	// before exponentials or nested logs are substituted back.
	answer := tower_decode(&r, v)
	check := tower_normal(&r, sub(tower_derivative(&r, v), f))
	if tower_done(&r) || !is_int(check, 0) { return nil, false }
	return answer, true
}

// independent_tower excludes algebraic or constant extensions before a negative decision.
//
// Mathematical definition:
//   Exclude primitive generators already integrable in the lower field and algebraically dependent exponentials.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
independent_tower :: proc(r: ^Tower) -> bool {
	if !r.independent || r.symbolic || r.algebraic { return false }
	for i in 1 ..< len(r.levels) {
		g := r.levels[i]
		if g.exponential {
			if _, _, dependent := logarithmic_derivative(r, i - 1, g.d, nil, true); dependent { return false }
		} else {
			_, rem, ok := tower_integrate(r, i - 1, g.d, false)
			if !ok || is_int(rem, 0) { return false }
		}
		if tower_done(r) || !r.independent { return false }
	}
	return true
}
