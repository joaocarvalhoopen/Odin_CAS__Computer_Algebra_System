package cas

import n "../num"
import "core:mem"
import "core:slice"

ZPoly :: []n.Z

// integer_coefficients clears denominators and removes integer content in one scaling.
//
// Mathematical definition:
//   Divide by the rational gcd of all coefficients to get primitive integer content.
//
// Input parameters:
//   - f: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   The integral coefficient vector.
integer_coefficients :: proc(f: Poly) -> ZPoly {
	scale := content(f)
	v := make(ZPoly, len(f))
	for c, i in f { v[i] = n.divide(c, scale).n }
	return v
}

// good_reduction preserves degree and separability. A small factor count reduces recombination work.
//
// Mathematical definition:
//   A good prime preserves the leading term and gcd(f,f') = 1.
//
// Input parameters:
//   - f: Integral polynomial in ascending degree order.
//
// Output parameters:
//   None.
//
// Return values:
//   A prime and the monic irreducible factors, or zero and nil on exhaustion.
good_reduction :: proc(f: ZPoly) -> (int, []Fp) {
	best := 0
	variants := 0
	chosen: []Fp
	for p := 2; p <= work_limit(.prime); p += 1 {
		if !small_prime(p) || fp_coeff(f[len(f) - 1], p) == 0 { continue }
		a := make(Fp, len(f))
		for c, i in f { a[i] = fp_coeff(c, p) }
		if len(fp_gcd(a, fp_derivative(a, p), p)) != 1 { continue }
		parts := berlekamp(fp_normalize(a, p), p)
		if len(parts) == 0 || engine().err != "" { return 0, nil }
		if best == 0 || len(parts) < len(chosen) { best, chosen = p, parts }
		variants += 1
		if len(parts) == 1 || variants >= 4 { break }
	}
	return best, chosen
}

// zpoly_product multiplies integral polynomials with coefficients reduced modulo m.
//
// Mathematical definition:
//   Coefficients of a*b modulo the positive lifting modulus m.
//
// Input parameters:
//   - a: Integral polynomial in ascending degree order.
//   - b: Integral polynomial in ascending degree order.
//   - m: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The integral coefficient vector.
zpoly_product :: proc(a, b: ZPoly, m: n.Z) -> ZPoly {
	v := make(ZPoly, len(a) + len(b) - 1)
	for x, i in a {
		if n.zero(x) { continue }
		for y, j in b {
			if !n.zero(y) {
				v[i + j] = n.add(v[i + j], n.mul(x, y))
			}
		}
	}
	for &x in v {
		if n.compare(x, m) >= 0 || x.negative {
			x = n.residue(x, m)
		}
	}
	return v
}

// lift_digit solves the simultaneous linear correction equations modulo p in temporary storage.
//
// Mathematical definition:
//   The error (f-lc(f)*product(g))/m determines the corrections modulo p.
//
// Input parameters:
//   - f: Integral polynomial in ascending degree order.
//   - g: Lifted polynomials modulo the current prime power.
//   - parts: Polynomials over the prime field.
//   - inverses: Polynomials over the prime field.
//   - p: Prime characteristic.
//   - m: Signed arbitrary-precision integer.
//   - next: Signed arbitrary-precision integer.
//   - digits: Corrections to the lifted factors.
//   - scratch: Workspace allocator for this panel.
//
// Output parameters:
//   digits receives the next coefficient corrections.
//
// Return values:
//   None.
lift_digit :: proc(
	f: ZPoly,
	g: []ZPoly,
	parts, inverses: []Fp,
	p: int,
	m, next: n.Z,
	digits: []Fp,
	scratch: mem.Allocator,
) {
	context.allocator = scratch
	prod := ZPoly{f[len(f) - 1]}
	for h in g { prod = zpoly_product(prod, h, next) }
	error := make(Fp, len(f) - 1)
	for &c, i in error {
		q, r := n.divmod(n.sub(f[i], prod[i]), m)
		assert(n.zero(r))
		c = fp_coeff(q, p)
	}
	for h, i in parts {
		_, correction := fp_div(fp_mul(error, inverses[i], p), h, p)
		for &c, j in digits[i] { c = correction[j] if j < len(correction) else 0 }
	}
}

// hensel_lift lifts the product congruence until centered reconstruction is unique for every divisor.
//
// Mathematical definition:
//   The final modulus exceeds twice the bound for factors scaled by lc(f).
//
// Input parameters:
//   - f: Integral polynomial in ascending degree order.
//   - p: Prime characteristic.
//   - parts: Polynomials over the prime field.
//
// Output parameters:
//   None.
//
// Return values:
//   The lifted monic factors and their common modulus.
hensel_lift :: proc(f: ZPoly, p: int, parts: []Fp) -> ([]ZPoly, n.Z) {
	lc := f[len(f) - 1]
	bound: n.Z
	for c in f { bound = n.add(bound, n.mag(c)) }
	bound = n.shift(n.mul(bound, n.mag(lc)), len(f))
	prime := n.integer(p)
	modulus := prime
	g := make([]ZPoly, len(parts))
	inverses := make([]Fp, len(parts))
	digits := make([]Fp, len(parts))
	for h, i in parts {
		g[i] = make(ZPoly, len(h))
		for c, j in h { g[i][j] = n.integer(c) }
		digits[i] = make(Fp, len(h) - 1)
		cofactor := Fp{fp_coeff(lc, p)}
		for other, j in parts {
			if j == i { continue }
			_, cofactor = fp_div(fp_mul(cofactor, other, p), h, p)
		}
		inverses[i] = fp_inverse(cofactor, h, p)
	}
	scratch: mem.Dynamic_Arena
	mem.dynamic_arena_init(&scratch, engine().backing, engine().backing)
	defer mem.dynamic_arena_destroy(&scratch)
	for n.compare(modulus, bound) <= 0 {
		next := n.mul(modulus, prime)
		lift_digit(f, g, parts, inverses, p, modulus, next, digits, mem.dynamic_arena_allocator(&scratch))
		mem.dynamic_arena_reset(&scratch)
		for d, i in digits {
			for c, j in d {
				if c != 0 {
					g[i][j] = n.add(g[i][j], n.mul(modulus, n.integer(c)))
				}
			}
		}
		modulus = next
	}
	return g, modulus
}

// zpoly_divides verifies an integral candidate by exact long division over Z.
//
// Mathematical definition:
//   Test f = g*q with q in Z[x] and g a proper nonconstant divisor.
//
// Input parameters:
//   - f: Integral polynomial in ascending degree order.
//   - g: Integral polynomial in ascending degree order.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
zpoly_divides :: proc(f, g: ZPoly) -> bool {
	if len(g) < 2 || len(g) >= len(f) || n.zero(g[len(g) - 1]) { return false }
	if !n.zero(g[0]) {
		_, r := n.divmod(f[0], g[0])
		if !n.zero(r) { return false }
	}
	v := slice.clone(f)
	for i := len(v) - len(g); i >= 0; i -= 1 {
		c, r := n.divmod(v[i + len(g) - 1], g[len(g) - 1])
		if !n.zero(r) { return false }
		for d, j in g { v[i + j] = n.sub(v[i + j], n.mul(d, c)) }
	}
	for d in v {
		if !n.zero(d) {
			return false
		}
	}
	return true
}

// trial_product centers a lifted subset times the leading coefficient and tests its primitive part.
//
// Mathematical definition:
//   Center coefficients of lc(f)*product(g[i]) modulo m, then divide out their content.
//
// Input parameters:
//   - f: Integral polynomial in ascending degree order.
//   - g: Lifted polynomials modulo the current prime power.
//   - subset: Indices of the lifted factors included in the trial divisor.
//   - m: Signed arbitrary-precision integer.
//   - scratch: Workspace allocator for this panel.
//
// Output parameters:
//   None.
//
// Return values:
//   A verified primitive divisor or nil.
trial_product :: proc(f: ZPoly, g: []ZPoly, subset: []int, m: n.Z, scratch: mem.Allocator) -> ZPoly {
	output := context.allocator
	context.allocator = scratch
	v := ZPoly{f[len(f) - 1]}
	for i in subset { v = zpoly_product(v, g[i], m) }
	common: n.Z
	for &c in v {
		if n.compare(n.shift(c, 1), m) > 0 { c = n.sub(c, m) }
		common = n.gcd(common, c)
	}
	if n.zero(common) { return nil }
	for &c in v { c = n.quo(c, common) }
	if !zpoly_divides(f, v) { return nil }
	r := make(ZPoly, len(v), output)
	for c, i in v { r[i] = n.Z{slice.clone(c.limbs, output), c.negative} }
	return r
}

// modular_split enumerates subsets up to complementation. Exhaustion certifies irreducibility over Q.
//
// Mathematical definition:
//   Every rational factor is a product of lifted local factors up to a scalar.
//
// Input parameters:
//   - poly: Polynomial in ascending coefficient order.
//
// Output parameters:
//   None.
//
// Return values:
//   A proper monic divisor or nil when no split is found. Budget failure records an error.
modular_split :: proc(poly: Poly) -> Poly {
	if len(poly) < 3 { return nil }
	f := integer_coefficients(poly)
	p, parts := good_reduction(f)
	if p == 0 { fail("no square-free reduction in the supported prime range"); return nil }
	if len(parts) == 1 { return nil }
	g, m := hensel_lift(f, p, parts)
	scratch: mem.Dynamic_Arena
	mem.dynamic_arena_init(&scratch, engine().backing, engine().backing)
	defer mem.dynamic_arena_destroy(&scratch)
	trials := 0
	for k in 1 ..= len(g) / 2 {
		set := make([]int, k)
		for &i, j in set { i = j }
		for {
			if 2 * k == len(g) && set[0] != 0 { break }
			trials += 1
			if trials > work_limit(.recombine) { exceeded(.recombine); fail(engine().exhausted); return nil }
			divisor := trial_product(f, g, set, m, mem.dynamic_arena_allocator(&scratch))
			mem.dynamic_arena_reset(&scratch)
			if len(divisor) != 0 {
				r := zeros(len(divisor))
				for c, j in divisor { r[j] = n.whole(c) }
				return monic(r)
			}
			j := k - 1
			for j >= 0 && set[j] == len(g) - k + j { j -= 1 }
			if j < 0 { break }
			set[j] += 1
			for l in j + 1 ..< k { set[l] = set[l - 1] + 1 }
		}
	}
	return nil
}

// split_layer recurses on both exact factors until every leaf is irreducible.
//
// Mathematical definition:
//   Each output factor has the multiplicity of the corresponding square-free layer.
//
// Input parameters:
//   - f: Polynomial in ascending coefficient order.
//   - power: Integer parameter.
//   - out: Destination list of irreducible factors.
//
// Output parameters:
//   out receives the extracted factors.
//
// Return values:
//   None.
split_layer :: proc(f: Poly, power: int, out: ^[dynamic]Factor) {
	if len(f) < 2 || engine().err != "" { return }
	if len(f) > 2 && n.one(f[0].d) && n.one(n.mag(f[0].n)) {
		binomial := true
		for c in f[1:len(f) - 1] { if !n.zero(c.n) { binomial = false; break } }
		if binomial {
			d := len(f) - 1
			orders := divisors(d if f[0].n.negative else 2 * d)
			slice.sort(orders)
			for order in orders {
				if f[0].n.negative || d % order != 0 { append(out, Factor{cyclotomic_polynomial(order), power}) }
			}
			return
		}
	}
	g: Poly
	if len(f) > 2 {
		if r, ok := rational_root(f); ok { g = linear_factor(r) } else { g = modular_split(f) }
	}
	if len(g) == 0 { append(out, Factor{f, power}); return }
	q, r := p_divmod(f, g)
	assert(len(r) == 0)
	split_layer(g, power, out)
	split_layer(q, power, out)
}

// cyclotomic_polynomial applies the prime-index recurrence for the monic cyclotomic polynomial.
//
// Mathematical definition:
//   For k=p*m, substitute x^p into Phi_m and divide by Phi_m(x) when p does not divide m.
//
// Input parameters:
//   - order: Requested expansion order.
//
// Output parameters:
//   None.
//
// Return values:
//   Ascending coefficients of the result.
cyclotomic_polynomial :: proc(order: int) -> Poly {
	if order == 1 { return linear_factor(n.q(1)) }
	p := 2
	for p * p <= order && order % p != 0 { p += 1 }
	if order % p != 0 { p = order }
	f := cyclotomic_polynomial(order / p)
	v := zeros((len(f) - 1) * p + 1)
	for c, i in f { v[i * p] = c }
	if (order / p) % p == 0 { return v }
	return p_quo(v, f)
}
