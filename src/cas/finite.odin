package cas

import n "../num"

// Fp stores residues in ascending order. The caller supplies the same small prime
// for every operation on a polynomial. The empty slice represents zero.
Fp :: []int

// fp_trim removes high zero coefficients without copying the input.
//
// Mathematical definition:
//   Remove coefficients equal to zero above the true degree.
//
// Input parameters:
//   - f: Ascending coefficients modulo p.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_trim :: proc(f: Fp) -> Fp {
	d := len(f)
	for d > 0 && f[d - 1] == 0 { d -= 1 }
	return f[:d]
}

// fp_inv computes the multiplicative inverse of a nonzero residue in a prime field.
//
// Mathematical definition:
//   a^(p-2) mod p for prime p and a nonzero residue a.
//
// Input parameters:
//   - a: Integer parameter.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
fp_inv :: proc(a, p: int) -> int {
	x, v := a, 1
	for k := p - 2; k > 0; k /= 2 {
		if k % 2 == 1 { v = v * x % p }
		x = x * x % p
	}
	return v
}

// fp_coeff reduces an integer independently of its sign and limb count.
//
// Mathematical definition:
//   a mod p in the range from 0 to p-1.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
fp_coeff :: proc(a: n.Z, p: int) -> int {
	v := 0
	for i := len(a.limbs) - 1; i >= 0; i -= 1 { v = int(((u128(v) << 64) + u128(a.limbs[i])) % u128(p)) }
	return (p - v) % p if a.negative else v
}

// fp_normalize makes the input monic in place and preserves zero.
//
// Mathematical definition:
//   Divide the nonzero polynomial by its leading coefficient.
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   a is normalized in place.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_normalize :: proc(a: Fp, p: int) -> Fp {
	if len(a) > 0 {
		c := fp_inv(a[len(a) - 1], p)
		for &x in a { x = x * c % p }
	}
	return a
}

// fp_mul convolves two residue vectors with reduction at every addition.
//
// Mathematical definition:
//   Sum a[i]*b[j] modulo p for each fixed i+j.
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - b: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_mul :: proc(a, b: Fp, p: int) -> Fp {
	if len(a) == 0 || len(b) == 0 { return nil }
	v := make(Fp, len(a) + len(b) - 1)
	for x, i in a {
		if x != 0 {
			for y, j in b {
				v[i + j] = (v[i + j] + x * y) % p
			}
		}
	}
	return v
}

// fp_div returns quotient and remainder for division by a nonzero polynomial.
//
// Mathematical definition:
//   a = b*q+r, with b nonzero and deg(r) < deg(b).
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - b: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The quotient and remainder in the prime field.
fp_div :: proc(a, b: Fp, p: int) -> (Fp, Fp) {
	assert(len(b) > 0)
	if len(a) < len(b) { return nil, a }
	r := make(Fp, len(a)); copy(r, a)
	q := make(Fp, len(a) - len(b) + 1)
	inv := fp_inv(b[len(b) - 1], p)
	for j := len(q) - 1; j >= 0; j -= 1 {
		c := r[j + len(b) - 1] * inv % p
		q[j] = c
		if c == 0 { continue }
		for d, i in b { r[i + j] = (r[i + j] - c * d) %% p }
	}
	return fp_trim(q), fp_trim(r)
}

// fp_gcd runs Euclid and returns a fresh monic gcd.
//
// Mathematical definition:
//   gcd(a,b) = gcd(b,a mod b), normalized to leading coefficient one.
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - b: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_gcd :: proc(a, b: Fp, p: int) -> Fp {
	x, y := a, b
	for len(y) > 0 { _, r := fp_div(x, y, p); x, y = y, r }
	v := make(Fp, len(x)); copy(v, x)
	return fp_normalize(v, p)
}

// fp_derivative differentiates formally in characteristic p.
//
// Mathematical definition:
//   The coefficient at degree j is (j+1)*f[j+1] mod p.
//
// Input parameters:
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_derivative :: proc(f: Fp, p: int) -> Fp {
	v := make(Fp, max(0, len(f) - 1))
	for &c, i in v { c = (i + 1) * f[i + 1] % p }
	return fp_trim(v)
}

// fp_power reduces the power a^k modulo f by repeated squaring.
//
// Mathematical definition:
//   The remainder of a^k upon division by monic f.
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - k: Integer parameter.
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_power :: proc(a: Fp, k: int, f: Fp, p: int) -> Fp {
	r, b := Fp{1}, a
	for j := k; j > 0; j /= 2 {
		if j % 2 == 1 { _, r = fp_div(fp_mul(r, b, p), f, p) }
		if j > 1 { _, b = fp_div(fp_mul(b, b, p), f, p) }
	}
	return r
}

// fp_inverse uses extended polynomial Euclid to invert a modulo coprime f.
//
// Mathematical definition:
//   a*v = 1 modulo f for coprime a and f.
//
// Input parameters:
//   - a: Ascending coefficients modulo p.
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The reduced coefficient vector over the prime field.
fp_inverse :: proc(a, f: Fp, p: int) -> Fp {
	x, y, u, v := a, f, Fp{1}, Fp(nil)
	for len(y) > 0 {
		q, r := fp_div(x, y, p)
		t := fp_mul(q, v, p)
		w := make(Fp, max(len(u), len(t)))
		copy(w, u)
		for c, i in t { w[i] = (w[i] - c) %% p }
		x, y, u, v = y, r, v, fp_trim(w)
	}
	assert(len(x) == 1)
	c := fp_inv(x[0], p)
	res := make(Fp, len(u))
	for d, i in u { res[i] = d * c % p }
	return res
}

// frobenius_kernel computes a basis of g with g^p = g modulo a square-free f.
//
// Mathematical definition:
//   The kernel of the linear map u -> u^p-u on the quotient by f.
//
// Input parameters:
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting prime-field polynomial vectors.
frobenius_kernel :: proc(f: Fp, p: int) -> []Fp {
	d := len(f) - 1
	mat := make([]Fp, d)
	for &row in mat { row = make(Fp, d) }
	step := fp_power({0, 1}, p, f, p)
	u := Fp{1}
	for j in 0 ..< d {
		for c, i in u { mat[i][j] = c }
		mat[j][j] = (mat[j][j] - 1) %% p
		_, u = fp_div(fp_mul(u, step, p), f, p)
	}
	pivots := make([]int, d)
	k := 0
	for j in 0 ..< d {
		r := k
		for r < d && mat[r][j] == 0 { r += 1 }
		if r == d { continue }
		mat[k], mat[r] = mat[r], mat[k]
		scale := fp_inv(mat[k][j], p)
		for i in j ..< d { mat[k][i] = mat[k][i] * scale % p }
		for row, i in mat {
			if i == k || row[j] == 0 { continue }
			v := row[j]
			for l in j ..< d { row[l] = (row[l] - v * mat[k][l]) %% p }
		}
		k += 1
		pivots[j] = k
	}
	basis: [dynamic]Fp
	for r, j in pivots {
		if r != 0 { continue }
		g := make(Fp, d); g[j] = 1
		for t, l in pivots {
			if t > 0 {
				g[l] = (p - mat[t - 1][j]) % p
			}
		}
		append(&basis, fp_trim(g))
	}
	return basis[:]
}

// character_split separates a nonconstant Frobenius-fixed vector over a large odd prime field.
//
// Mathematical definition:
//   A translated fixed residue raised to (p-1)/2 takes only the values 0, 1 or -1 modulo p.
//
// Input parameters:
//   - g: Ascending coefficients modulo p.
//   - h: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   A proper factor or nil when the search is inconclusive.
character_split :: proc(g, h: Fp, p: int) -> Fp {
	b := make(Fp, len(h))
	copy(b, h)
	// Successive translations partition the distinct residues by quadratic character.
	for j in 0 ..< min(p, 128) {
		b[0] = (h[0] + j) % p
		v := fp_gcd(g, b, p)
		if len(v) > 1 && len(v) < len(g) { return v }
		test := fp_power(b, (p - 1) / 2, g, p)
		if len(test) == 0 { continue }
		test[0] = (test[0] - 1) %% p
		v = fp_gcd(g, fp_trim(test), p)
		if len(v) > 1 && len(v) < len(g) { return v }
	}
	return nil
}

// berlekamp separates the irreducible components by the values of Frobenius-fixed polynomials.
//
// Mathematical definition:
//   For a fixed vector b, gcd(f,b-c) selects the components taking value c.
//
// Input parameters:
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting prime-field polynomial vectors.
berlekamp :: proc(f: Fp, p: int) -> []Fp {
	parts: [dynamic]Fp
	append(&parts, f)
	if len(f) <= 2 { return parts[:] }
	basis := frobenius_kernel(f, p)
	for b in basis {
		if len(parts) == len(basis) { break }
		if len(b) < 2 { continue }
		for i := 0; i < len(parts); i += 1 {
			if len(parts) == len(basis) { break }
			g := parts[i]
			if len(g) < 3 { continue }
			_, h := fp_div(b, g, p)
			if len(h) < 2 { continue }
			if p > 127 {
				v := character_split(g, h, p)
				if len(v) == 0 {
					fail("finite-field split inconclusive after 128 translations")
					return nil
				}
				parts[i], _ = fp_div(g, v, p)
				append(&parts, v)
				i -= 1
				continue
			}
			c0 := h[0]
			for c in 0 ..< p {
				h[0] = (c0 - c) %% p
				v := fp_gcd(g, h, p)
				if len(v) <= 1 { continue }
				if len(v) == len(g) { break }
				g, _ = fp_div(g, v, p)
				parts[i] = g
				append(&parts, v)
				if len(g) <= 2 { break }
			}
			h[0] = c0
		}
	}
	if len(parts) != len(basis) { fail("finite-field factor count mismatch"); return nil }
	return parts[:]
}

// finite_factors separates repeated factors, extracting p-th roots when the derivative vanishes.
//
// Mathematical definition:
//   If the derivative is zero, f(x) = g(x)^p in characteristic p.
//
// Input parameters:
//   - f: Ascending coefficients modulo p.
//   - p: Prime characteristic.
//   - multiplicity: Algebraic multiplicity.
//   - out: Destination expression list.
//   - x: Symbolic argument or indeterminate.
//
// Output parameters:
//   out receives the extracted factors.
//
// Return values:
//   None.
finite_factors :: proc(f: Fp, p, multiplicity: int, out: ^[dynamic]E, x: E) {
	if len(f) < 2 { return }
	d := fp_derivative(f, p)
	if len(d) == 0 {
		g := make(Fp, (len(f) - 1) / p + 1)
		for &c, i in g { c = f[i * p] }
		finite_factors(g, p, multiplicity * p, out, x)
		return
	}
	common := fp_gcd(f, d, p)
	layer, _ := fp_div(f, common, p)
	for g in berlekamp(layer, p) {
		v := zeros(len(g))
		for c, i in g { v[i] = n.q(c) }
		append(out, powi(from_poly(v, x), multiplicity))
	}
	finite_factors(common, p, multiplicity, out, x)
}

// small_prime checks the prime characteristic used by the polynomial field operations.
//
// Mathematical definition:
//   Test for divisors between 2 and floor(sqrt(p)).
//
// Input parameters:
//   - p: Prime characteristic.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
small_prime :: proc(p: int) -> bool {
	if p < 2 { return false }
	for i := 2; i * i <= p; i += 1 {
		if p % i == 0 {
			return false
		}
	}
	return true
}

// factor_mod converts rational coefficients to residues and returns the factored representative.
//
// Mathematical definition:
//   Factor the coefficientwise reduction of a modulo a prime with invertible denominators.
//
// Input parameters:
//   - a: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - modulus: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
factor_mod :: proc(a, x, modulus: E) -> E {
	p := small(modulus, -1, work_limit(.prime))
	if !small_prime(p) { return fail("factor_mod expects a prime within :limit prime") }
	f, ok := polynomial(a, x)
	if !ok { return fail("expected a rational polynomial") }
	g := make(Fp, len(f))
	for c, i in f {
		d := fp_coeff(c.d, p)
		if d == 0 { return fail("coefficient denominator vanishes modulo this prime") }
		g[i] = fp_coeff(c.n, p) * fp_inv(d, p) % p
	}
	g = fp_trim(g)
	if len(g) == 0 { return int_e(0) }
	v: [dynamic]E
	append(&v, int_e(g[len(g) - 1]))
	finite_factors(fp_normalize(g, p), p, 1, &v, x)
	return product(v[:])
}
