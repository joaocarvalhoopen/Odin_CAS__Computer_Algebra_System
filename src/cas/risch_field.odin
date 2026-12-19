package cas

import n "../num"
import "core:fmt"

// Variables are ordered from x upwards. A generator has derivative d for a
// logarithm and d*t for an exponential. Coefficients use only earlier variables.
Tower_Level :: struct {
	t, original, d: E,
	exponential:    bool,
	modulus:        TPoly,
}
Tower :: struct {
	log_candidates: [dynamic]E,
	coordinates:    map[E]TPoly,
	constant_field: bool,
	orders:         map[E]n.Z,
	algebraic:      bool,
	source:         E,
	constants:      map[E]E,
	symbolic:       bool,
	levels:         [dynamic]Tower_Level,
	normal:         map[E]E,
	derivs:         map[E]E,
	scales:         map[E]n.Z,
	independent:    bool,
	unsupported:    bool,
	steps:          int,
}
TPoly :: []E
TFrac :: struct {
	p, q: TPoly,
}
TLayer :: struct {
	p: TPoly,
	k: int,
}

// tower_done bounds work and separates unsupported inputs from negative decisions.
//
// Mathematical definition:
//   Stop if the field or expression work counter exceeds its budget.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//
// Output parameters:
//   The tower work count and unsupported flag may change.
//
// Return values:
//   True if the stated condition holds, false otherwise.
tower_done :: proc(r: ^Tower) -> bool {
	if r.unsupported || engine().err != "" { return true }
	r.steps += 1
	if r.steps > work_limit(.field_steps) { exceeded(.field_steps); r.unsupported = true }
	if engine().steps > work_limit(.steps) * 9 / 10 { exceeded(.steps); r.unsupported = true }
	return r.unsupported
}

// tower_index finds the highest generator occurring in a rational expression.
//
// Mathematical definition:
//   The level is the maximum index of a generator present in e.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The highest level, or -1 for a constant.
tower_index :: proc(r: ^Tower, e: E) -> int {
	for j := len(r.levels) - 1; j >= 0; j -= 1 {
		if !free(e, r.levels[j].t) {
			return j
		}
	}
	return -1
}

// tp_zero creates a dense vector of additive identities.
//
// Mathematical definition:
//   The zero vector of coefficients with all entries initialized.
//
// Input parameters:
//   - size: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_zero :: proc(size: int) -> TPoly {
	p := make(TPoly, size)
	z := int_e(0)
	for &e in p { e = z }
	return p
}

// tp_trim canonicalizes the degree of a coefficient vector.
//
// Mathematical definition:
//   Delete trailing zero coefficients to maintain degree = length-1.
//
// Input parameters:
//   - p: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_trim :: proc(p: TPoly) -> TPoly {
	k := len(p)
	for k > 0 && is_int(p[k - 1], 0) { k -= 1 }
	return p[:k]
}

// tp_constant embeds a coefficient as a polynomial of degree at most zero.
//
// Mathematical definition:
//   A constant polynomial containing only the degree-zero coefficient.
//
// Input parameters:
//   - c: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_constant :: proc(c: E) -> TPoly {
	if is_int(c, 0) { return nil }
	v := make(TPoly, 1); v[0] = c
	return v
}

// tp_coeff returns zero outside the stored coefficient range.
//
// Mathematical definition:
//   The coefficient of t^j with missing terms interpreted as zero.
//
// Input parameters:
//   - p: Polynomial over the lower field.
//   - j: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
tp_coeff :: proc(p: TPoly, j: int) -> E {
	if j < 0 || j >= len(p) { return int_e(0) }
	return p[j]
}

// tp_expr reconstructs the symbolic polynomial in t.
//
// Mathematical definition:
//   Sum p[j]*t^j over the stored degrees.
//
// Input parameters:
//   - p: Polynomial over the lower field.
//   - t: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
tp_expr :: proc(p: TPoly, t: E) -> E {
	v: [dynamic]E
	for c, i in p {
		if is_int(c, 0) { continue }
		if i == 0 { append(&v, c) } else { append(&v, mul(c, powi(t, i))) }
	}
	return sum(v[:])
}

// tp_parse separates the powers of t after clearing the rational denominator.
//
// Mathematical definition:
//   Convolution collects powers of the current generator without expanding lower coefficients.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Symbolic expression.
//   - t: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_parse :: proc(r: ^Tower, a, t: E) -> TPoly {
	if tower_done(r) { return nil }
	if a == t {
		p := tp_zero(2)
		p[1] = int_e(1)
		return p
	}
	if free(a, t) { return tp_constant(tower_normal(r, a)) }
	if a.kind == .Power {
		k := small(a.args[1], -1, work_limit(.field_degree))
		p := tp_parse(r, a.args[0], t)
		if k < 0 || k * (len(p) - 1) > work_limit(.field_degree) {
			if integer_arg(a.args[1]) && positive(a.args[1]) { exceeded(.field_degree) }
			r.unsupported = true
			return nil
		}
		return tp_power(r, p, k)
	}
	if a.kind != .Sum && a.kind != .Product {
		r.unsupported = true
		return nil
	}
	out: TPoly
	if a.kind == .Product { out = tp_constant(int_e(1)) }
	for term in a.args {
		p := tp_parse(r, term, t)
		if a.kind == .Sum {
			out = tp_add(r, out, p)
		} else {
			out = tp_mul(r, out, p)
		}
		if len(out) > work_limit(.field_degree) + 1 { exceeded(.field_degree); r.unsupported = true; return nil }
	}
	return out
}

// tp_add combines coefficients over the lower differential field.
//
// Mathematical definition:
//   Add or subtract matching coefficients in the lower field.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//   - subtract: Subtract the second operand when true.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_add :: proc(r: ^Tower, a, b: TPoly, subtract := false) -> TPoly {
	v := tp_zero(max(len(a), len(b)))
	for &c, i in v {
		x, y := tp_coeff(a, i), tp_coeff(b, i)
		c = tower_normal(r, sub(x, y) if subtract else add(x, y))
	}
	return tp_trim(v)
}

// tp_scale multiplies polynomial coefficients by one lower-field scalar.
//
// Mathematical definition:
//   Multiply each coefficient by the scalar c.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - c: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_scale :: proc(r: ^Tower, a: TPoly, c: E) -> TPoly {
	if is_int(c, 0) { return nil }
	if is_int(c, 1) { return a }
	v := tp_zero(len(a))
	for &b, i in v { b = tower_normal(r, mul(a[i], c)) }
	return tp_trim(v)
}

// tp_mul convolves two polynomials in the same tower generator.
//
// Mathematical definition:
//   Convolve a and b and normalize in the field below their common generator.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_mul :: proc(r: ^Tower, a, b: TPoly) -> TPoly {
	if len(a) == 0 || len(b) == 0 || tower_done(r) { return nil }
	if len(a) + len(b) >
	   2 * work_limit(.field_degree) + 4 { exceeded(.field_degree); r.unsupported = true; return nil }
	v := tp_zero(len(a) + len(b) - 1)
	for x, i in a {
		if is_int(x, 0) { continue }
		for y, j in b {
			if !is_int(y, 0) {
				v[i + j] = add(v[i + j], mul(x, y))
			}
		}
	}
	for &c in v { c = tower_normal(r, c) }
	return tp_trim(v)
}

// tp_power raises a tower polynomial to a nonnegative integer power.
//
// Mathematical definition:
//   f^k for integral k >= 0.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - f: Polynomial over the lower field.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_power :: proc(r: ^Tower, f: TPoly, k: int) -> TPoly {
	v, t := tp_constant(int_e(1)), f
	for j := k; j > 0; j /= 2 {
		if j % 2 == 1 { v = tp_mul(r, v, t) }
		if j > 1 { t = tp_mul(r, t, t) }
	}
	return v
}

// tp_div performs Euclidean division over the lower field.
//
// Mathematical definition:
//   a = b*q+r, with deg(r) < deg(b).
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The quotient and remainder over the lower field.
tp_div :: proc(r: ^Tower, a, b: TPoly) -> (TPoly, TPoly) {
	if len(b) == 0 || tower_done(r) { r.unsupported = true; return nil, nil }
	if len(a) < len(b) { return nil, a }
	q, v := tp_zero(len(a) - len(b) + 1), tp_zero(len(a))
	copy(v, a)
	for k := len(q) - 1; k >= 0; k -= 1 {
		if tower_done(r) { return nil, nil }
		c := tower_normal(r, div_e(v[k + len(b) - 1], b[len(b) - 1]))
		q[k] = c
		for d, j in b[:len(b) - 1] { v[k + j] = tower_normal(r, sub(v[k + j], mul(c, d))) }
		v[k + len(b) - 1] = int_e(0)
	}
	return tp_trim(q), tp_trim(v)
}

// tp_exact requires divisibility and stops the method on a failed invariant.
//
// Mathematical definition:
//   The polynomial v with a = b*v, assuming exact divisibility.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_exact :: proc(r: ^Tower, a, b: TPoly) -> TPoly {
	q, rem := tp_div(r, a, b)
	if len(rem) != 0 { r.unsupported = true }
	return q
}

// tp_mod returns the polynomial remainder modulo h.
//
// Mathematical definition:
//   The unique remainder of a of degree lower than h.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - h: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_mod :: proc(r: ^Tower, a, h: TPoly) -> TPoly {
	_, v := tp_div(r, a, h)
	return v
}

// tp_gcd returns a monic greatest common divisor by polynomial Euclid.
//
// Mathematical definition:
//   The common monic divisor of greatest degree.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - b: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_gcd :: proc(r: ^Tower, a, b: TPoly) -> TPoly {
	x, y := a, b
	for len(y) > 0 && !tower_done(r) { x, y = y, tp_mod(r, x, y) }
	if len(x) == 0 { return nil }
	return tp_scale(r, x, powi(x[len(x) - 1], -1))
}

// tp_inverse uses extended Euclid to invert a in the quotient by h.
//
// Mathematical definition:
//   a*v = 1 mod h, assuming coprime inputs.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - h: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_inverse :: proc(r: ^Tower, a, h: TPoly) -> TPoly {
	x, y, u, v := a, h, tp_constant(int_e(1)), TPoly(nil)
	for len(y) > 0 && !tower_done(r) {
		q, t := tp_div(r, x, y)
		x, y = y, t
		u, v = v, tp_add(r, u, tp_mul(r, q, v), true)
	}
	if len(x) != 1 { r.unsupported = true; return nil }
	return tp_mod(r, tp_scale(r, u, powi(x[0], -1)), h)
}

// tower_fraction produces coprime numerator and monic denominator in one generator.
//
// Mathematical definition:
//   Represent e by p/q with q monic and gcd(p,q) = 1.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//   - index: Current level in the differential tower.
//
// Output parameters:
//   None.
//
// Return values:
//   Coprime coefficients of the numerator and monic denominator.
tower_fraction :: proc(r: ^Tower, e: E, index: int) -> TFrac {
	one := tp_constant(int_e(1))
	if tower_done(r) { return {nil, one} }
	t := r.levels[index].t
	a, b := together_parts(e)
	p, q := tp_parse(r, a, t), tp_parse(r, b, t)
	if len(q) == 0 { r.unsupported = true; return {nil, one} }
	if len(p) == 0 || tower_done(r) { return {nil, one} }
	if len(q) > 1 && len(p) > 1 {
		g := tp_gcd(r, p, q)
		if len(g) > 1 { p, q = tp_exact(r, p, g), tp_exact(r, q, g) }
	}
	if len(q) == 0 || tower_done(r) { return {nil, one} }
	scale := powi(q[len(q) - 1], -1)
	return {tp_scale(r, p, scale), tp_scale(r, q, scale)}
}

// tower_normal computes a unique reduced field representation recursively, memoizing common coefficients.
//
// Mathematical definition:
//   Recursively reduce coefficient fractions in each extension.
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
tower_normal :: proc(r: ^Tower, e: E) -> E {
	if e == nil || e == engine().bad || tower_done(r) { r.unsupported = true; return int_e(0) }
	if e.kind == .Number || e.kind == .Symbol { return e }
	if a, ok := r.normal[e]; ok { return a }
	index := tower_index(r, e)
	if index < 0 { return constant_normal(r, e) }
	if len(r.levels[index].modulus) > 0 {
		v := algebraic_normal(r, index, e)
		if !r.unsupported { r.normal[e] = v; r.normal[v] = v }
		return v
	}
	if e.kind == .Power && e.args[0].kind == .Symbol { return e }
	if e.kind == .Product {
		simple := true
		for c in e.args {
			if c.kind == .Number || c.kind == .Symbol || c.kind == .Power && c.args[0].kind == .Symbol { continue }
			simple = false; break
		}
		if simple { return e }
	}
	t := r.levels[index].t
	v: E
	if index == 0 && !r.symbolic {
		p, q, ok := rational_parts(e, t)
		if !ok { r.unsupported = true; return int_e(0) }
		v = div_e(from_poly(p, t), from_poly(q, t))
	} else {
		f := tower_fraction(r, e, index)
		if tower_done(r) { return int_e(0) }
		v = div_e(tp_expr(f.p, t), tp_expr(f.q, t))
	}
	r.normal[e] = v
	r.normal[v] = v
	return v
}

// tower_derivative applies the derivation of the field to a rational element.
//
// Mathematical definition:
//   D(e) = sum(partial(e,t[j])*D(t[j])).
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
tower_derivative :: proc(r: ^Tower, e: E) -> E {
	if e.kind == .Number { return int_e(0) }
	if d, ok := r.derivs[e]; ok { return d }
	v := int_e(0)
	for g in r.levels {
		if free(e, g.t) { continue }
		d := g.d
		if g.exponential { d = mul(d, g.t) }
		v = add(v, mul(derivative(e, g.t), d))
	}
	v = tower_normal(r, v)
	r.derivs[e] = v
	return v
}

// tp_differential differentiates both coefficients and the generator represented by the indices.
//
// Mathematical definition:
//   D(c*t^j) = D(c)*t^j+j*c*t^(j-1)*D(t).
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - a: Polynomial over the lower field.
//   - index: Current level in the differential tower.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting polynomial over the lower field.
tp_differential :: proc(r: ^Tower, a: TPoly, index: int) -> TPoly {
	g := r.levels[index]
	v := tp_zero(len(a))
	for c, i in a {
		v[i] = add(v[i], tower_derivative(r, c))
		if i == 0 { continue }
		j := i - 1 + int(g.exponential)
		v[j] = add(v[j], mul(int_e(i), c, g.d))
	}
	for &c in v { c = tower_normal(r, c) }
	return tp_trim(v)
}

// tp_layers separates multiplicity layers by ordinary partial differentiation in the generator.
//
// Mathematical definition:
//   Factor a monic polynomial into coprime square-free layers with their multiplicities.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - p: Polynomial over the lower field.
//
// Output parameters:
//   None.
//
// Return values:
//   The square-free factors with their multiplicities.
tp_layers :: proc(r: ^Tower, p: TPoly) -> []TLayer {
	if len(p) < 2 { return nil }
	d := tp_zero(len(p) - 1)
	for &c, i in d { c = mul(int_e(i + 1), p[i + 1]) }
	common := tp_gcd(r, p, d)
	w := tp_exact(r, p, common)
	out: [dynamic]TLayer
	for k := 1; len(w) > 1 && !tower_done(r); k += 1 {
		h := tp_gcd(r, w, common)
		v := tp_exact(r, w, h)
		if len(v) > 1 { append(&out, TLayer{v, k}) }
		w, common = h, tp_exact(r, common, h)
	}
	return out[:]
}

// tower_adjoin records an exponential or logarithmic monomial with a lower-field derivative.
//
// Mathematical definition:
//   For t=exp(u) store D(u). For t=ln(u) store D(u)/u.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - u: Symbolic expression.
//   - exp_mode: Select an exponential generator instead of a logarithm.
//
// Output parameters:
//   r records newly encountered generators.
//
// Return values:
//   The resulting expression in the active arena.
tower_adjoin :: proc(r: ^Tower, u: E, exp_mode: bool) -> E {
	if tower_done(r) { return int_e(0) }
	d := tower_derivative(r, u)
	if !exp_mode { d = tower_normal(r, div_e(d, u)) }
	if is_int(d, 0) { r.unsupported = true; return int_e(0) }
	name := "exp" if exp_mode else "ln"
	orig := unary(name, u)
	for g, i in r.levels {
		if i == 0 || len(g.modulus) > 0 || g.exponential != exp_mode { continue }
		if orig == g.original { return g.t }
		if exp_mode {
			ratio := tower_normal(r, div_e(d, g.d))
			if k := small(ratio, 0, work_limit(.field_degree));
			   k != 0 &&
			   is_call(g.original, "exp", 1) &&
			   is_int(tower_normal(r, sub(u, mul(int_e(k), g.original.args[0]))), 0) { return powi(g.t, k) }
		}
	}
	if len(r.levels) >= work_limit(.tower) { exceeded(.tower); r.unsupported = true; return int_e(0) }
	t := fresh_generator(r)
	if len(r.levels) > 1 && !r.symbolic && !r.algebraic {
		ds := make([]E, len(r.levels) - 1)
		for v, j in r.levels[1:] { ds[j] = v.d }
		if _, dependent := rational_span(r, d, ds); dependent { r.independent = false }
	}
	append(&r.levels, Tower_Level{t = t, original = orig, d = d, exponential = exp_mode})
	return t
}

// fresh_generator avoids capture of parameter names that resemble internal tower variables.
//
// Mathematical definition:
//   A new indeterminate must be absent from the source expression and all earlier levels.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
fresh_generator :: proc(r: ^Tower) -> E {
	t := sym(fmt.aprintf("_risch%d", len(r.levels)))
	for engine().err == "" &&
	    (t == r.levels[0].t || r.source != nil && !free(r.source, t)) { t = sym(cat(t.name, "_")) }
	return t
}

// exponential_scales chooses one generator for all rational multiples of an exponential argument.
//
// Mathematical definition:
//   The common denominator of rational exponent multipliers supplies an integral power basis.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   r.scales records the denominator for each exponent.
//
// Return values:
//   None.
exponential_scales :: proc(r: ^Tower, e: E) {
	if e.kind == .Power && e.args[1].kind == .Number && !integer_arg(e.args[1]) {
		base, d := e.args[0], e.args[1].value.d
		if old, ok := r.orders[base]; ok { d = n.lcm(d, old) }
		r.orders[base] = d
	}
	if is_call(e, "exp", 1) {
		for term in flatten(.Sum, {e.args[0]}) {
			c, b := split_coeff(term)
			if b == nil { continue }
			d := c.d
			if old, ok := r.scales[b]; ok { d = n.lcm(d, old) }
			r.scales[b] = d
		}
	}
	for t in e.args { exponential_scales(r, t) }
}

// encode_exponential factors exponential sums and clears commensurate argument denominators.
//
// Mathematical definition:
//   exp(u+v)=exp(u)*exp(v) and exp(k*u)=exp(u)^k.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - u: Symbolic expression.
//
// Output parameters:
//   r records newly encountered generators.
//
// Return values:
//   The resulting expression in the active arena.
encode_exponential :: proc(r: ^Tower, u: E) -> E {
	parts := flatten(.Sum, {u})
	for term in parts {
		if free(term, r.levels[0].t) { return tower_adjoin(r, tower_normal(r, tower_encode(r, u)), true) }
	}
	v := int_e(1)
	for term in parts {
		c, b := split_coeff(term)
		d, ok := r.scales[b]
		if !ok || b == nil { r.unsupported = true; return int_e(0) }
		k := n.small(n.mul(c.n, n.quo(d, c.d)), 0, work_limit(.field_degree))
		if k == 0 { r.unsupported = true; return int_e(0) }
		if is_call(b, "ln", 1) && n.one(d) {
			v = mul(v, powi(tower_encode(r, b.args[0]), k))
			continue
		}
		base := tower_normal(r, div_e(tower_encode(r, b), number(n.whole(d))))
		v = mul(v, powi(tower_adjoin(r, base, true), k))
	}
	return v
}

// tower_encode translates rational operations and nested exp and log applications into formal indeterminates.
//
// Mathematical definition:
//   Each generator depends only on earlier generators and rational constants.
//
// Input parameters:
//   - r: Differential field, caches and work counters.
//   - e: Symbolic expression.
//
// Output parameters:
//   r records newly encountered generators.
//
// Return values:
//   The resulting expression in the active arena.
tower_encode :: proc(r: ^Tower, e: E) -> E {
	if tower_done(r) { return int_e(0) }
	if e == r.levels[0].t || e.kind == .Number { return e }
	if r.constant_field {
		if e == sym("i") { return algebraic_adjoin(r, e, TPoly{int_e(1), int_e(0), int_e(1)}) }
		if e.kind == .Symbol ||
		   e.kind == .Call && !is_call(e, "rootof", 2) ||
		   e.kind == .Power && e.args[1].kind != .Number { return e }
	} else if free(e, r.levels[0].t) {
		if e == engine().bad ||
		   inf_sign(e) != 0 ||
		   e.kind == .List ||
		   e.kind == .Relation { r.unsupported = true; return int_e(0) }
		r.symbolic = true
		return constant_normal(r, e)
	}
	#partial switch e.kind {
	case .Sum, .Product:
		v := make([]E, len(e.args))
		for t, i in e.args { v[i] = tower_encode(r, t) }
		return rebuild(e, v)
	case .Power:
		if e.args[0] == sym("e") { return tower_adjoin(r, tower_encode(r, e.args[1]), true) }
		if e.args[1].kind == .Number && !integer_arg(e.args[1]) { return encode_radical(r, e) }
		if small(e.args[1], 0, work_limit(.field_degree)) != 0 {
			base := tower_encode(r, e.args[0])
			if r.algebraic && negative(e.args[1]) && tower_index(r, base) > 0 {
				append(&r.log_candidates, base)
			}
			return pow(base, e.args[1])
		}
		if integer_arg(e.args[1]) { exceeded(.field_degree) }
	case .Call:
		if is_call(e, "rootof", 2) { return encode_root(r, e) }
		if is_call(e, "exp", 1) { return encode_exponential(r, e.args[0]) }
		if is_call(e, "ln", 1) {
			u := tower_normal(r, tower_encode(r, e.args[0]))
			return tower_adjoin(r, u, false)
		}
	}
	r.unsupported = true
	return int_e(0)
}

// tower_decode restores the original functions in reverse dependency order.
//
// Mathematical definition:
//   Replace generators from the highest level down to the original variable.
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
tower_decode :: proc(r: ^Tower, e: E) -> E {
	v := e
	for j := len(r.levels) - 1; j >= 1; j -= 1 {
		g := r.levels[j]
		v = subst(v, g.t, g.original)
	}
	return v
}
