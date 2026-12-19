package cas

import n "../num"

// tp_trace adds the diagonal of multiplication by w in the quotient by a monic polynomial h.
//
// Mathematical definition:
//   The sum of w(alpha) over roots of h equals the trace of multiplication by w.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - h: Polynomial over the lower field.
//   - w: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
tp_trace :: proc(r: ^Tower, h, w: TPoly) -> E {
	v := w
	trace := int_e(0)
	for i in 0 ..< len(h) - 1 {
		trace = add(trace, tp_coeff(v, i))
		next := tp_zero(len(v) + 1)
		copy(next[1:], v)
		v = tp_mod(r, next, h)
	}
	return tower_normal(r, trace)
}

// residue_polynomial computes the monic Rothstein-Trager resultant through Newton sums.
// The roots are the values w(alpha) at the distinct zeros alpha of h.
//
// Mathematical definition:
//   Newton identities reconstruct the monic polynomial whose roots are the differential residues.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - h: Polynomial over the lower field.
//   - w: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The rational residue polynomial and whether its coefficients are constant.
residue_polynomial :: proc(r: ^Tower, h, w: TPoly) -> (Poly, bool) {
	d := len(h) - 1
	sums := zeros(d + 1)
	p := zeros(d + 1)
	p[d] = n.q(1)
	v := tp_constant(int_e(1))
	for k in 1 ..= d {
		v = tp_mod(r, tp_mul(r, v, w), h)
		tr := tp_trace(r, h, v)
		if tower_done(r) || tr.kind != .Number { return nil, false }
		sums[k] = tr.value
		s := n.q(0)
		for j in 1 ..= k { s = n.plus(s, n.times(sums[j], p[d - k + j])) }
		p[d - k] = n.divide(n.opposite(s), n.q(k))
	}
	return p, true
}

// residue_logs integrates a simple normal fraction and reports its polynomial correction.
//
// Mathematical definition:
//   A logarithmic derivative has constant differential residues.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - h: Polynomial over the lower field.
//   - p: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The logarithmic primitive, polynomial correction and success flag.
residue_logs :: proc(r: ^Tower, index: int, h, p: TPoly) -> (E, E, bool) {
	g := r.levels[index]
	z := int_e(0)
	if len(p) == 0 { return z, z, true }
	if r.symbolic && index == 0 && len(h) == 3 {
		if v := constant_quadratic(r, h, p, g.t); v != nil { return v, z, true }
	}
	dh := tp_differential(r, h, index)
	w := tp_mod(r, tp_mul(r, p, tp_inverse(r, dh, h)), h)
	if tower_done(r) { return nil, nil, false }
	if r.symbolic { return constant_residue_logs(r, index, h, w) }
	// A residue at a simple pole must be constant in an elementary integral.
	res, ok := residue_polynomial(r, h, w)
	if !ok { return nil, nil, false }
	correction := z
	if g.exponential { correction = mul(g.d, number(res[len(res) - 2])) }
	out := z
	for f in factors(res) {
		if len(f.p) == 2 {
			weight := number(n.opposite(f.p[0]))
			a := tp_gcd(r, h, tp_add(r, w, tp_constant(weight), true))
			if len(a) != f.power + 1 { r.unsupported = true; return nil, nil, false }
			out = add(out, mul(weight, log_abs(tp_expr(a, g.t))))
			continue
		}
		// Isolate this conjugacy class with gcd(h, f(w)). Preserve a finite
		// logarithmic sum instead of choosing approximate algebraic branches.
		v := TPoly(nil)
		for i := len(f.p) - 1; i >= 0; i -= 1 {
			v = tp_add(r, tp_mod(r, tp_mul(r, v, w), h), tp_constant(number(f.p[i])))
		}
		a := tp_gcd(r, h, v)
		if len(a) - 1 != f.power * (len(f.p) - 1) { r.unsupported = true; return nil, nil, false }
		u := tp_mod(r, w, a)
		if len(a) == 3 && a[0].kind == .Number && a[1].kind == .Number && len(u) <= 2 {
			// A conjugate pair with rational coefficients admits the usual
			// real arctangent or logarithm expression in the generator.
			hp := Poly{a[0].value, a[1].value, n.q(1)}
			der := tp_mod(r, tp_mul(r, u, TPoly{a[1], int_e(2)}), a)
			if tp_coeff(der, 0).kind == .Number && tp_coeff(der, 1).kind == .Number {
				num := Poly{tp_coeff(der, 0).value, tp_coeff(der, 1).value}
				if vq := quadratic_integral(num, hp, 1, g.t); vq != nil { out = add(out, vq); continue }
			}
		}
		out = add(out, call("logsum", list(a), list(u), g.t))
	}
	return out, correction, !tower_done(r)
}

// hermite_layer removes each repeated normal pole by subtracting an exact derivative.
//
// Mathematical definition:
//   Cancel the highest pole by subtracting D(u/h^(k-1)).
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - index: Current level in the differential tower.
//   - h: Polynomial over the lower field.
//   - k: Integer parameter.
//   - numerator: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The extracted rational primitive and remaining simple numerator.
hermite_layer :: proc(r: ^Tower, index: int, h: TPoly, k: int, numerator: TPoly) -> (E, TPoly) {
	t := r.levels[index].t
	v := int_e(0)
	p := numerator
	if k < 2 { return v, p }
	dh := tp_differential(r, h, index)
	inv := tp_inverse(r, dh, h)
	for j := k - 1; j >= 1 && !tower_done(r); j -= 1 {
		u := tp_scale(r, tp_mod(r, tp_mul(r, p, inv), h), rat(-1, j))
		v = add(v, div_e(tp_expr(u, t), powi(tp_expr(h, t), j)))
		p = tp_add(r, p, tp_scale(r, tp_mul(r, u, dh), int_e(j)))
		p = tp_add(r, tp_exact(r, p, h), tp_differential(r, u, index), true)
	}
	return v, p
}

// logsum_derivative differentiates a finite trace of logarithms with constant residues.
// The poles can move with x. Differentiating h(alpha)=0 accounts for that motion.
//
// Mathematical definition:
//   At a moving root alpha, D(alpha) = -D_coeff(h)(alpha)/h'(alpha).
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
logsum_derivative :: proc(a, x: E) -> E {
	h, w, t := a.args[0], a.args[1], a.args[2]
	if h.kind != .List ||
	   w.kind != .List ||
	   len(h.args) < 2 ||
	   len(w.args) >= len(h.args) ||
	   !is_int(h.args[len(h.args) - 1], 1) { return call("diff", a, x) }
	d := len(h.args) - 1
	u := tp_zero(d)
	for j in 0 ..< d { u[j] = add(derivative(h.args[j], x), mul(int_e(j + 1), h.args[j + 1], derivative(t, x))) }
	v := tp_zero(d + len(w.args))
	for c, i in w.args {
		for b, j in u {
			v[i + j] = add(v[i + j], mul(c, b))
		}
	}
	for j := len(v) - 1; j >= d; j -= 1 {
		for i in 0 ..< d { v[i + j - d] = sub(v[i + j - d], mul(v[j], h.args[i])) }
	}
	return div_e(tp_expr(v[:d], t), tp_expr(h.args, t))
}
