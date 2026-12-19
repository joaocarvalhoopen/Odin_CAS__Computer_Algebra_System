package num

// residue returns the canonical nonnegative representative modulo a positive integer.
//
// Mathematical definition:
//   r = a mod m with 0 <= r < m.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - m: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
residue :: proc(a, m: Z) -> Z {
	assert(!m.negative && !zero(m))
	_, r := divmod(a, m)
	if r.negative { r = add(r, m) }
	return r
}

// inverse_mod returns a multiplicative inverse exactly when gcd(a,m) = 1.
//
// Mathematical definition:
//   a*u = 1 mod m.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - m: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The inverse and whether it exists.
inverse_mod :: proc(a, m: Z) -> (Z, bool) {
	if m.negative || zero(m) { return {}, false }
	g, u, _ := egcd(a, m)
	if !one(g) { return {}, false }
	return residue(u, m), true
}

// pow_mod reduces after every multiplication and accepts invertible negative powers.
//
// Mathematical definition:
//   r = a^k mod m.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - k: Signed arbitrary-precision integer.
//   - m: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The residue and whether the operation is defined.
pow_mod :: proc(a, k, m: Z) -> (Z, bool) {
	if m.negative || zero(m) { return {}, false }
	b := residue(a, m)
	if k.negative {
		v, ok := inverse_mod(b, m)
		if !ok { return {}, false }
		b = v
	}
	r := residue(integer(1), m)
	for i := bit_length(k) - 1; i >= 0; i -= 1 {
		r = residue(mul(r, r), m)
		if (k.limbs[i / 64] >> uint(i % 64)) & 1 != 0 { r = residue(mul(r, b), m) }
	}
	return r, true
}

// crt_pair merges compatible congruences, including non-coprime positive moduli.
//
// Mathematical definition:
//   x = a mod m and x = b mod n.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - m: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//   - n: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The common residue, combined modulus and compatibility flag.
crt_pair :: proc(a, m, b, n: Z) -> (Z, Z, bool) {
	if zero(m) || m.negative || zero(n) || n.negative { return {}, {}, false }
	g, u, _ := egcd(m, n)
	q, r := divmod(sub(b, a), g)
	if !zero(r) { return {}, {}, false }
	combined := mul(m, quo(n, g))
	return residue(add(a, mul(m, mul(u, q))), combined), combined, true
}

// complement flips fixed-width limbs and adds one for two's complement conversion.
//
// Mathematical definition:
//   d becomes -d modulo 2^(64*len(d)).
//
// Input parameters:
//   - d: Little-endian magnitude limbs.
//
// Output parameters:
//   d is modified in place.
//
// Return values:
//   None.
complement :: proc(d: []u64) {
	c := u128(1)
	for &x in d {
		c += u128(~x)
		x = u64(c)
		c >>= 64
	}
}

// bitwise applies infinite signed bit operations using one extra sign limb.
//
// Mathematical definition:
//   Sign-extend both operands, then combine corresponding bits.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//   - op: Plain text.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
bitwise :: proc(a, b: Z, op: string) -> Z {
	size := max(len(a.limbs), len(b.limbs)) + 1
	x, y := make([]u64, size), make([]u64, size)
	copy(x, a.limbs)
	copy(y, b.limbs)
	if a.negative { complement(x) }
	if b.negative { complement(y) }
	for &v, i in x {
		switch op {
		case "bitand":
			v &= y[i]
		case "bitor":
			v |= y[i]
		case "bitxor":
			v ~= y[i]
		case "bitnot":
			v = ~v
		}
	}
	negative := x[size - 1] >> 63 != 0
	if negative { complement(x) }
	return trim(x, negative)
}
