package num

import "core:math/bits"
import "core:strconv"

// BigInt owns a canonical little-endian magnitude in the active arena.
// Published limbs are read-only. The empty magnitude is positive zero.
BigInt :: struct {
	limbs:    []u64,
	negative: bool,
}
Z :: BigInt
BASE :: u128(1) << 64

// trim discards high zero limbs and the sign of zero.
//
// Mathematical definition:
//   |a| = sum(d[i]*2^(64*i)), with the sign cleared for zero.
//
// Input parameters:
//   - d: Little-endian magnitude limbs.
//   - negative: Sign flag for the input magnitude.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
trim :: proc(d: []u64, negative := false) -> Z {
	n := len(d)
	for n > 0 && d[n - 1] == 0 { n -= 1 }
	return Z{d[:n], negative && n != 0}
}

// integer converts the entire signed machine range, including the minimum value.
//
// Mathematical definition:
//   Z(v) = v.
//
// Input parameters:
//   - v: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
integer :: proc(v: int) -> Z {
	if v == 0 { return {} }
	d := make([]u64, 1)
	d[0] = u64(-i128(v)) if v < 0 else u64(v)
	return Z{d, v < 0}
}

// zero tests the empty magnitude invariant.
//
// Mathematical definition:
//   a = 0 iff len(a.limbs) = 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
zero :: proc(a: Z) -> bool { return len(a.limbs) == 0 }

// one recognizes positive unity.
//
// Mathematical definition:
//   a = 1 iff its only limb is 1 and its sign is positive.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
one :: proc(a: Z) -> bool { return !a.negative && len(a.limbs) == 1 && a.limbs[0] == 1 }

// mag returns the unsigned magnitude, sharing the limbs.
//
// Mathematical definition:
//   |a| = max(a,-a).
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
mag :: proc(a: Z) -> Z { return Z{limbs = a.limbs} }

// neg reverses the sign of a nonzero integer.
//
// Mathematical definition:
//   a + neg(a) = 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
neg :: proc(a: Z) -> Z { return Z{a.limbs, !a.negative && !zero(a)} }

// small converts to a bounded machine integer or returns the supplied fallback.
//
// Mathematical definition:
//   Return a when |a| <= bound, otherwise fallback.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - fallback: Value for an unrepresentable result.
//   - bound: Inclusive magnitude limit.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
small :: proc(a: Z, fallback, bound: int) -> int {
	if zero(a) { return 0 }
	if len(a.limbs) > 1 || a.limbs[0] > u64(bound) { return fallback }
	return -int(a.limbs[0]) if a.negative else int(a.limbs[0])
}

// bit_length counts significant magnitude bits.
//
// Mathematical definition:
//   The least k >= 0 with |a| < 2^k.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
bit_length :: proc(a: Z) -> int {
	n := len(a.limbs)
	if n == 0 { return 0 }
	return n * 64 - int(bits.leading_zeros(a.limbs[n - 1]))
}

// compare orders signed values lexicographically from the most significant limb.
//
// Mathematical definition:
//   sign(a-b) in {-1,0,1}.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
compare :: proc(a, b: Z) -> int {
	if a.negative != b.negative { return -1 if a.negative else 1 }
	sign := -1 if a.negative else 1
	n, m := len(a.limbs), len(b.limbs)
	if n != m { return sign if n > m else -sign }
	for i := n - 1; i >= 0; i -= 1 {
		if a.limbs[i] != b.limbs[i] { return sign if a.limbs[i] > b.limbs[i] else -sign }
	}
	return 0
}

// add combines equal signs with a carry or subtracts the smaller magnitude.
//
// Mathematical definition:
//   a + b.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
add :: proc(a, b: Z) -> Z {
	if zero(a) { return b }
	if zero(b) { return a }
	if len(a.limbs) < len(b.limbs) ||
	   (a.negative != b.negative && compare(mag(a), mag(b)) < 0) { return add(b, a) }
	n := len(a.limbs)
	d := make([]u64, n + 1)
	c: u128
	for x, i in a.limbs {
		y := u128(b.limbs[i]) if i < len(b.limbs) else 0
		if a.negative == b.negative { c += u128(x) + y } else { c = BASE + u128(x) - y - c }
		d[i] = u64(c)
		c >>= 64
		if a.negative != b.negative { c = 1 - c }
	}
	d[n] = u64(c)
	return trim(d, a.negative)
}

// sub computes a - b.
//
// Mathematical definition:
//   a - b.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
sub :: proc(a, b: Z) -> Z { return add(a, neg(b)) }

// shift moves magnitude bits left for positive counts and truncates right for negative counts.
//
// Mathematical definition:
//   For count < 0 truncate a*2^count toward zero, otherwise multiply exactly.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - count: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
shift :: proc(a: Z, count: int) -> Z {
	if count == 0 || zero(a) { return a }
	if count <= -64 * len(a.limbs) { return {} }
	k := abs(count) / 64
	r := uint(abs(count) % 64)
	if count < 0 {
		d := make([]u64, len(a.limbs) - k)
		for _, i in d {
			d[i] = a.limbs[i + k] >> r
			if r > 0 && i + k + 1 < len(a.limbs) { d[i] |= a.limbs[i + k + 1] << (64 - r) }
		}
		return trim(d, a.negative)
	}
	d := make([]u64, len(a.limbs) + k + 1)
	for x, i in a.limbs {
		d[i + k] |= x << r
		if r > 0 { d[i + k + 1] = x >> (64 - r) }
	}
	return trim(d, a.negative)
}

// mul uses schoolbook products below 32 limbs and Karatsuba on balanced inputs.
//
// Mathematical definition:
//   a*b, using (u+v)*(x+y)-u*x-v*y = u*y+v*x in the split case.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
mul :: proc(a, b: Z) -> Z {
	if zero(a) || zero(b) { return {} }
	if one(a) { return b }
	if one(b) { return a }
	m, n := len(a.limbs), len(b.limbs)
	if min(m, n) >= 32 && max(m, n) < 2 * min(m, n) {
		k := max(m, n) / 2
		al, ah := trim(a.limbs[:k]), trim(a.limbs[k:])
		bl, bh := trim(b.limbs[:k]), trim(b.limbs[k:])
		lo, hi := mul(al, bl), mul(ah, bh)
		mid := sub(mul(add(al, ah), add(bl, bh)), add(lo, hi))
		v := add(lo, shift(add(mid, shift(hi, 64 * k)), 64 * k))
		v.negative = a.negative != b.negative
		return v
	}
	d := make([]u64, m + n)
	for x, i in a.limbs {
		c: u128
		for y, j in b.limbs {
			c += u128(x) * u128(y) + u128(d[i + j])
			d[i + j] = u64(c)
			c >>= 64
		}
		d[i + n] = u64(c)
	}
	return trim(d, a.negative != b.negative)
}

// divmod implements normalized long division (Knuth D). Requires b != 0.
// a = q*b + r with |r| < |b| and nonzero r having the sign of a.
//
// Mathematical definition:
//   a = q*b+r and |r| < |b|. Requires b != 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   q and r, the truncated quotient and signed remainder.
divmod :: proc(a, b: Z) -> (q, r: Z) {
	assert(!zero(b))
	if compare(mag(a), mag(b)) < 0 { return {}, a }
	if one(mag(b)) { return Z{a.limbs, a.negative != b.negative}, {} }
	n, m := len(b.limbs), len(a.limbs) - len(b.limbs)
	d := make([]u64, m + 1)
	if n == 1 {
		c: u128
		for i := m; i >= 0; i -= 1 {
			c = (c << 64) | u128(a.limbs[i])
			d[i] = u64(c / u128(b.limbs[0]))
			c %= u128(b.limbs[0])
		}
		if c != 0 {
			r.limbs = make([]u64, 1)
			r.limbs[0] = u64(c)
			r.negative = a.negative
		}
	} else {
		s := int(bits.leading_zeros(b.limbs[n - 1]))
		v := shift(mag(b), s).limbs
		u := make([]u64, n + m + 1)
		copy(u, shift(mag(a), s).limbs)
		top := u128(v[n - 1])
		for j := m; j >= 0; j -= 1 {
			head := (u128(u[j + n]) << 64) | u128(u[j + n - 1])
			guess := min(head / top, BASE - 1)
			rem := head - guess * top
			for rem < BASE && guess * u128(v[n - 2]) > (rem << 64) + u128(u[j + n - 2]) {
				guess -= 1
				rem += top
			}
			borrow: u128
			for x, i in v {
				prod := guess * u128(x) + borrow
				borrow = prod >> 64
				if u[j + i] < u64(prod) { borrow += 1 }
				u[j + i] -= u64(prod)
			}
			over := u128(u[j + n]) < borrow
			u[j + n] -= u64(borrow)
			if over {
				guess -= 1
				c: u128
				for x, i in v {
					c += u128(x) + u128(u[j + i])
					u[j + i] = u64(c)
					c >>= 64
				}
				u[j + n] += u64(c)
			}
			d[j] = u64(guess)
		}
		r = shift(trim(u[:n], a.negative), -s)
	}
	return trim(d, a.negative != b.negative), r
}

// quo divides toward zero, requiring a nonzero divisor.
//
// Mathematical definition:
//   trunc(a/b) for b != 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
quo :: proc(a, b: Z) -> Z {
	q, _ := divmod(a, b)
	return q
}

// gcd returns the nonnegative Euclidean greatest common divisor.
//
// Mathematical definition:
//   gcd(a,b) = gcd(b,a mod b), with gcd(a,0) = |a|.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
gcd :: proc(a, b: Z) -> Z {
	x, y := mag(a), mag(b)
	for !zero(y) {
		if one(y) { return y }
		if len(x.limbs) == 1 && len(y.limbs) == 1 {
			u, v := x.limbs[0], y.limbs[0]
			for v != 0 { u, v = v, u % v }
			d := make([]u64, 1)
			d[0] = u
			return Z{limbs = d}
		}
		_, r := divmod(x, y)
		x, y = y, r
	}
	return x
}

// lcm returns the least nonnegative common multiple, with lcm(0,0) = 0.
//
// Mathematical definition:
//   lcm(a,b) = |a*b|/gcd(a,b) except lcm(0,0) = 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
lcm :: proc(a, b: Z) -> Z {
	if zero(a) || zero(b) { return {} }
	return mag(mul(quo(a, gcd(a, b)), b))
}

// egcd maintains Bezout coefficients for consecutive remainders.
//
// Mathematical definition:
//   a*u+b*v = g >= 0.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   g, u and v, the gcd and a pair of Bezout coefficients.
egcd :: proc(a, b: Z) -> (g, u, v: Z) {
	g, u = a, integer(1)
	h, w, t := b, Z{}, integer(1)
	for !zero(h) {
		q, r := divmod(g, h)
		g, h = h, r
		u, w = w, sub(u, mul(q, w))
		v, t = t, sub(v, mul(q, t))
	}
	if g.negative { return neg(g), neg(u), neg(v) }
	return
}

// power uses repeated squaring for n >= 0.
//
// Mathematical definition:
//   a^n for integral n >= 0, including the empty product.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - n: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
power :: proc(a: Z, n: int) -> Z {
	assert(n >= 0)
	v, x := integer(1), a
	for k := n; k > 0; k /= 2 {
		if k % 2 != 0 { v = mul(v, x) }
		if k > 1 { x = mul(x, x) }
	}
	return v
}

// root computes floor(a^(1/k)) by monotone integer Newton iteration for a >= 0, k > 0.
//
// Mathematical definition:
//   The unique r with r^k <= a < (r+1)^k for nonnegative a and positive k.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
root :: proc(a: Z, k: int) -> Z {
	assert(k > 0 && !a.negative)
	if k == 1 || zero(a) || one(a) { return a }
	if k >= bit_length(a) { return integer(1) }
	x := shift(integer(1), (bit_length(a) + k - 1) / k)
	for {
		next := quo(add(mul(integer(k - 1), x), quo(a, power(x, k - 1))), integer(k))
		if compare(next, x) >= 0 { return x }
		x = next
	}
}

// parse_integer accepts optional signs and a hexadecimal 0x prefix.
//
// Mathematical definition:
//   Horner recurrence v = v*base + digit.
//
// Input parameters:
//   - s: Plain text.
//
// Output parameters:
//   None.
//
// Return values:
//   The integer and a flag indicating valid syntax.
parse_integer :: proc(s: string) -> (Z, bool) {
	i, base := 0, 10
	if i < len(s) && (s[i] == '-' || s[i] == '+') { i += 1 }
	if i + 2 <= len(s) && (s[i:i + 2] == "0x" || s[i:i + 2] == "0X") {
		base = 16
		i += 2
	}
	if i >= len(s) { return {}, false }
	d := make([]u64, 1 + (len(s) - i) / 16)
	n := 0
	for ; i < len(s); i += 1 {
		c := s[i]
		x := int(c) - 48
		if c >= 'a' &&
		   c <=
			   'f' { x = int(c) - 87 } else if c >= 'A' && c <= 'F' { x = int(c) - 55 } else if c < '0' || c > '9' { return {}, false }
		if x >= base { return {}, false }
		carry := u128(x)
		for j in 0 ..< n {
			carry += u128(d[j]) * u128(base)
			d[j] = u64(carry)
			carry >>= 64
		}
		if carry > 0 {
			d[n] = u64(carry)
			n += 1
		}
	}
	return trim(d[:n], s[0] == '-'), true
}

// format renders an integer in decimal or hexadecimal using chunks of machine digits.
//
// Mathematical definition:
//   The sign and positional digits of a in base 10 or 16.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - base: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
format :: proc(a: Z, base := 10) -> string {
	assert(base == 10 || base == 16)
	if zero(a) { return "0" }
	d := make([]u64, len(a.limbs))
	copy(d, a.limbs)
	buf := make([]byte, len(d) * 20 + 4)
	at := len(buf)
	n := len(d)
	for n > 0 {
		part: u128
		if base == 10 {
			for j := n - 1; j >= 0; j -= 1 {
				part = (part << 64) + u128(d[j])
				d[j] = u64(part / 1_000_000_000_000_000_000)
				part %= 1_000_000_000_000_000_000
			}
			if d[n - 1] == 0 { n -= 1 }
		} else {
			part = u128(d[len(d) - n])
			n -= 1
		}
		tmp: [24]byte
		s := strconv.write_uint(tmp[:], u64(part), base)
		width := len(s) if n == 0 else (18 if base == 10 else 16)
		at -= width
		for j in 0 ..< width - len(s) { buf[at + j] = '0' }
		copy(buf[at + width - len(s):], transmute([]byte)s)
	}
	if base == 16 {
		at -= 2
		buf[at] = '0'
		buf[at + 1] = 'x'
	}
	if a.negative {
		at -= 1
		buf[at] = '-'
	}
	return string(buf[at:])
}
