package cas

// algebraic_equation descends a diagonal radical extension one basis coefficient at a time.
//
// Mathematical definition:
//   For D(t)=d*t solve D(y[j])+(b+j*d)*y[j]=c[j] in the lower field.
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
//   The candidate field element and a success flag.
algebraic_equation :: proc(r: ^Tower, index: int, b, c: E) -> (E, bool) {
	level := r.levels[index]
	if !level.exponential || !free(b, level.t) { return nil, false }
	p := tp_parse(r, tower_normal(r, c), level.t)
	out := tp_zero(len(p))
	for f, j in p {
		if is_int(f, 0) { continue }
		w := tower_normal(r, add(b, mul(int_e(j), level.d)))
		y, ok := solve_rde(r, index - 1, w, f)
		if !ok || tower_done(r) { return nil, false }
		out[j] = y
	}
	return tp_expr(out, level.t), true
}

// algebraic_integrate separates the trace component from the remaining algebraic powers.
//
// Mathematical definition:
//   A primitive must satisfy D(v)+remainder=e in the extended differential field.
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
//   A primitive, the remaining obstruction and a success flag.
algebraic_integrate :: proc(r: ^Tower, index: int, e: E, elementary: bool) -> (E, E, bool) {
	g := r.levels[index]
	if free(e, g.t) { return tower_integrate(r, index - 1, e, elementary) }
	z := int_e(0)
	if !g.exponential && index == 1 && elementary {
		if v := rational_parameter(r, g, e); v != nil { return v, z, true }
	}
	if g.exponential {
		p := tp_parse(r, tower_normal(r, e), g.t)
		if tower_done(r) { return nil, nil, false }
		c := tp_coeff(p, 0)
		if len(p) > 0 { p[0] = int_e(0) }
		v, ok := algebraic_equation(r, index, int_e(0), tp_expr(p, g.t))
		if ok {
			u, rem, success := tower_integrate(r, index - 1, c, elementary)
			if success { return add(u, v), rem, true }
		}
	}
	if tower_done(r) { return nil, nil, false }
	if v, ok := simple_algebraic_part(r, index, e, elementary); ok { return v, z, true }
	if v, ok := exact_algebraic_part(r, index, e); ok { return v, z, true }
	return nil, nil, false
}

// rational_parameter uses the algebraic branch itself as parameter when the relation is linear in x.
//
// Mathematical definition:
//   A relation linear in x gives x=R(t), so dx=D_t(R)*dt.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - g: Extension and its monic relation.
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The back-substituted primitive or nil when the method is inapplicable.
rational_parameter :: proc(r: ^Tower, g: Tower_Level, e: E) -> E {
	x := r.levels[0].t
	p := tp_expr(g.modulus, g.t)
	u, _ := together_parts(p)
	slope := derivative(u, x)
	if is_int(slope, 0) || !free(slope, x) { return nil }
	back := div_e(minus(at(u, x, int_e(0))), slope)
	if !free(back, x) || !is_int(simplify(subst(u, x, back)), 0) { return nil }
	f := mul(at(e, x, back), derivative(back, g.t))
	if !r.symbolic { f = cancel(f, g.t) }
	v, _ := risch_integrate(f, g.t)
	return v
}
