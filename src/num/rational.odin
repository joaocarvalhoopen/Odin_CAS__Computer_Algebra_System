package num

import "core:strconv"
import "core:strings"

BigRat :: struct {
	n, d: Z,
}
Q :: BigRat
ExactComplex :: struct {
	re, im: Q,
}

// whole embeds an integer in the rationals with denominator one.
//
// Mathematical definition:
//   a maps to a/1.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
whole :: proc(a: Z) -> Q { return {a, integer(1)} }

// q embeds a machine integer.
//
// Mathematical definition:
//   a maps to a/1.
//
// Input parameters:
//   - a: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
q :: proc(a: int) -> Q { return whole(integer(a)) }

// ratio normalizes a fraction of integers with a nonzero denominator.
//
// Mathematical definition:
//   n/d = (n/g)/(d/g) with g chosen to make the denominator positive.
//
// Input parameters:
//   - n: Signed arbitrary-precision integer.
//   - d: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
ratio :: proc(n, d: Z) -> Q {
	assert(!zero(d))
	if zero(n) { return q(0) }
	if one(d) { return whole(n) }
	g := gcd(n, d)
	return {quo(neg(n) if d.negative else n, g), quo(mag(d), g)}
}

// frac creates a rational from two machine integers, requiring b != 0.
//
// Mathematical definition:
//   a/b with b != 0, reduced to lowest terms.
//
// Input parameters:
//   - a: Integer parameter.
//   - b: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
frac :: proc(a, b: int) -> Q { return ratio(integer(a), integer(b)) }

// opposite changes only the numerator sign.
//
// Mathematical definition:
//   -(a.n/a.d) = -a.n/a.d.
//
// Input parameters:
//   - a: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
opposite :: proc(a: Q) -> Q { return {neg(a.n), a.d} }

// plus adds rationals and reduces their sum.
//
// Mathematical definition:
//   a/b+c/d = (a*d+b*c)/(b*d).
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
plus :: proc(a, b: Q) -> Q {
	if zero(a.n) { return b }
	if zero(b.n) { return a }
	if one(a.d) && one(b.d) { return {add(a.n, b.n), a.d} }
	return ratio(add(mul(a.n, b.d), mul(b.n, a.d)), mul(a.d, b.d))
}

// minus subtracts two reduced rationals.
//
// Mathematical definition:
//   a-b = a+(-b).
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
minus :: proc(a, b: Q) -> Q { return plus(a, opposite(b)) }

// times multiplies two reduced rationals.
//
// Mathematical definition:
//   (a/b)*(c/d) = (a*c)/(b*d).
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
times :: proc(a, b: Q) -> Q {
	if one(a.d) && one(b.d) { return {mul(a.n, b.n), a.d} }
	return ratio(mul(a.n, b.n), mul(a.d, b.d))
}

// divide forms a quotient for a nonzero b.
//
// Mathematical definition:
//   (a/b)/(c/d) = a*d/(b*c), requiring c != 0.
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
divide :: proc(a, b: Q) -> Q { return ratio(mul(a.n, b.d), mul(a.d, b.n)) }

// raise takes an integral power, requiring nonzero a for negative exponents.
//
// Mathematical definition:
//   (u/v)^n = u^n/v^n with reciprocal for negative n.
//
// Input parameters:
//   - a: Reduced rational number.
//   - n: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
raise :: proc(a: Q, n: int) -> Q {
	if n < 0 { return ratio(power(a.d, -n), power(a.n, -n)) }
	return {power(a.n, n), power(a.d, n)}
}

// cmp compares exact cross products.
//
// Mathematical definition:
//   sign(a.n*b.d-b.n*a.d).
//
// Input parameters:
//   - a: Reduced rational number.
//   - b: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The specified integer value.
cmp :: proc(a, b: Q) -> int { return compare(mul(a.n, b.d), mul(b.n, a.d)) }

// floor rounds toward negative infinity.
//
// Mathematical definition:
//   Largest integer k with k <= a.
//
// Input parameters:
//   - a: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
floor :: proc(a: Q) -> Z {
	v, r := divmod(a.n, a.d)
	if r.negative { return sub(v, integer(1)) }
	return v
}

// ceil rounds toward positive infinity.
//
// Mathematical definition:
//   Smallest integer k with k >= a.
//
// Input parameters:
//   - a: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
ceil :: proc(a: Q) -> Z { return neg(floor(opposite(a))) }

// round rounds ties away from zero.
//
// Mathematical definition:
//   sign(a)*floor(|a|+1/2).
//
// Input parameters:
//   - a: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
round :: proc(a: Q) -> Z {
	if a.n.negative { return neg(round(opposite(a))) }
	return floor(plus(a, frac(1, 2)))
}

// parse converts decimal literals exactly by applying a signed power of ten.
//
// Mathematical definition:
//   Decimal value = signed significand * 10^scale.
//
// Input parameters:
//   - s: Plain text.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact rational and a flag indicating valid syntax.
parse :: proc(s: string) -> (Q, bool) {
	if strings.has_prefix(s, "0x") || strings.has_prefix(s, "0X") {
		v, ok := parse_integer(s)
		return whole(v), ok
	}
	scale := 0
	t := s
	if i := strings.index_any(s, "eE"); i >= 0 {
		e, ok := strconv.parse_int(s[i + 1:], 10)
		if !ok || e < -10000 || e > 10000 { return {}, false }
		scale = e
		t = s[:i]
	}
	if i := strings.index_byte(t, '.'); i >= 0 {
		scale -= len(t) - i - 1
		t = strings.concatenate({t[:i], t[i + 1:]})
	}
	v, ok := parse_integer(t)
	if !ok { return {}, false }
	if scale < 0 { return ratio(v, power(integer(10), -scale)), true }
	return whole(mul(v, power(integer(10), scale))), true
}

// show prints a reduced fraction or a single integer.
//
// Mathematical definition:
//   a.n/a.d, omitting a unit denominator.
//
// Input parameters:
//   - a: Reduced rational number.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
show :: proc(a: Q) -> string {
	if one(a.d) { return format(a.n) }
	return strings.concatenate({format(a.n), "/", format(a.d)})
}

// complex_add performs componentwise addition over Q.
//
// Mathematical definition:
//   (a+b*i)+(c+d*i) = (a+c)+(b+d)*i.
//
// Input parameters:
//   - a: Pair of rational components.
//   - b: Pair of rational components.
//
// Output parameters:
//   None.
//
// Return values:
//   Exact real and imaginary components.
complex_add :: proc(a, b: ExactComplex) -> ExactComplex {return {plus(a.re, b.re), plus(a.im, b.im)}}

// complex_mul expands a product using i^2 = -1.
//
// Mathematical definition:
//   (a+b*i)*(c+d*i) = (a*c-b*d)+(a*d+b*c)*i.
//
// Input parameters:
//   - a: Pair of rational components.
//   - b: Pair of rational components.
//
// Output parameters:
//   None.
//
// Return values:
//   Exact real and imaginary components.
complex_mul :: proc(a, b: ExactComplex) -> ExactComplex {
	return {minus(times(a.re, b.re), times(a.im, b.im)), plus(times(a.im, b.re), times(a.re, b.im))}
}

// complex_inv uses the conjugate over the squared modulus of a nonzero value.
//
// Mathematical definition:
//   1/(a+b*i) = (a-b*i)/(a^2+b^2) for a nonzero argument.
//
// Input parameters:
//   - a: Pair of rational components.
//
// Output parameters:
//   None.
//
// Return values:
//   Exact real and imaginary components.
complex_inv :: proc(a: ExactComplex) -> ExactComplex {
	n := plus(times(a.re, a.re), times(a.im, a.im))
	return {divide(a.re, n), divide(opposite(a.im), n)}
}
