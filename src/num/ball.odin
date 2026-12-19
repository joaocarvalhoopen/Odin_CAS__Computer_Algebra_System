package num

import "core:strings"

// A Ball stores enclosing endpoints in integer units of 1/scale.
// All operands of an operation share a positive scale. Invalid intervals propagate.
Ball :: struct {
	lo, hi: Z,
	valid:  bool,
}
Rounding :: enum {
	Down,
	Up,
	Nearest,
}
BigFloat :: struct {
	mantissa: Z,
	exponent: int,
	bits:     int,
}

// directed divides signed integers with directed rounding, requiring b != 0.
//
// Mathematical definition:
//   a/b rounded to an integer in the selected direction.
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - b: Signed arbitrary-precision integer.
//   - mode: Selected direction for rounding.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
directed :: proc(a, b: Z, mode: Rounding) -> Z {
	q0, r := divmod(a, b)
	if zero(r) { return q0 }
	negative := a.negative != b.negative
	if mode == .Nearest {
		if compare(shift(mag(r), 1), mag(b)) < 0 { return q0 }
		return add(q0, integer(-1 if negative else 1))
	}
	if mode == .Down && negative { return sub(q0, integer(1)) }
	if mode == .Up && !negative { return add(q0, integer(1)) }
	return q0
}

// binary rounds a rational to a signed mantissa times 2^exponent.
//
// Mathematical definition:
//   Approximate a as mantissa * 2^exponent with at most precision significant bits.
//
// Input parameters:
//   - a: Reduced rational number.
//   - precision: Number of significant binary bits.
//   - mode: Selected direction for rounding.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed BigFloat value.
binary :: proc(a: Q, precision: int, mode: Rounding) -> BigFloat {
	assert(precision >= 1)
	if zero(a.n) { return BigFloat{bits = precision} }
	e := bit_length(a.n) - bit_length(a.d)
	if compare(shift(mag(a.n), max(0, -e)), shift(a.d, max(0, e))) < 0 { e -= 1 }
	e -= precision - 1
	m := directed(shift(a.n, max(0, -e)), shift(a.d, max(0, e)), mode)
	if bit_length(m) > precision {
		m = shift(m, -1)
		e += 1
	}
	return {m, e, precision}
}

// exact recovers the dyadic rational represented by a BigFloat.
//
// Mathematical definition:
//   a.mantissa * 2^a.exponent.
//
// Input parameters:
//   - a: Binary mantissa and exponent.
//
// Output parameters:
//   None.
//
// Return values:
//   The result in reduced form.
exact :: proc(a: BigFloat) -> Q {return ratio(
		shift(a.mantissa, max(0, a.exponent)),
		shift(integer(1), max(0, -a.exponent)),
	)}

// point constructs a degenerate interval on a scaled integer grid.
//
// Mathematical definition:
//   [x,x] in grid units.
//
// Input parameters:
//   - x: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
point :: proc(x: Z) -> Ball { return {x, x, true} }

// enclosure rounds a rational outward to the given grid.
//
// Mathematical definition:
//   floor(a*scale) <= a*scale <= ceil(a*scale).
//
// Input parameters:
//   - a: Reduced rational number.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
enclosure :: proc(a: Q, scale: Z) -> Ball {
	v := mul(a.n, scale)
	return {directed(v, a.d, .Down), directed(v, a.d, .Up), true}
}

// contains_zero tests whether an interval crosses or touches zero.
//
// Mathematical definition:
//   An invalid interval or lo <= 0 <= hi requires rejection as a divisor.
//
// Input parameters:
//   - a: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
contains_zero :: proc(a: Ball) -> bool {
	return !a.valid || (zero(a.lo) || a.lo.negative) && !a.hi.negative}

// b_neg negates both endpoints and reverses their order.
//
// Mathematical definition:
//   -[l,h] = [-h,-l].
//
// Input parameters:
//   - a: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_neg :: proc(a: Ball) -> Ball { return {neg(a.hi), neg(a.lo), a.valid} }

// b_add adds enclosing intervals.
//
// Mathematical definition:
//   [a,b]+[c,d] = [a+c,b+d].
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - b: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_add :: proc(a, b: Ball) -> Ball { return {add(a.lo, b.lo), add(a.hi, b.hi), a.valid && b.valid} }

// b_sub subtracts enclosing intervals.
//
// Mathematical definition:
//   [a,b]-[c,d] = [a-d,b-c].
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - b: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_sub :: proc(a, b: Ball) -> Ball { return b_add(a, b_neg(b)) }

// b_max gives an upper bound on the absolute magnitude in grid units.
//
// Mathematical definition:
//   max(|lo|,|hi|).
//
// Input parameters:
//   - a: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
b_max :: proc(a: Ball) -> Z { return mag(a.lo) if compare(mag(a.lo), mag(a.hi)) > 0 else mag(a.hi) }

// b_widen expands an interval by a symmetric error bound in grid units.
//
// Mathematical definition:
//   [lo-r,hi+r] in grid units.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - r: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_widen :: proc(a: Ball, r: Z) -> Ball { return {sub(a.lo, r), add(a.hi, r), a.valid} }

// b_mul takes the extreme endpoint products before rounding outward.
//
// Mathematical definition:
//   Hull of the four endpoint products divided by scale, rounded outward.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - b: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_mul :: proc(a, b: Ball, scale: Z) -> Ball {
	if !a.valid || !b.valid { return {} }
	lo := mul(a.lo, b.lo)
	hi := lo
	for p in ([3]Z{mul(a.lo, b.hi), mul(a.hi, b.lo), mul(a.hi, b.hi)}) {
		if compare(p, lo) < 0 { lo = p }
		if compare(p, hi) > 0 { hi = p }
	}
	return {directed(lo, scale, .Down), directed(hi, scale, .Up), true}
}

// b_scale multiplies by a signed integer without grid rounding.
//
// Mathematical definition:
//   k*[l,h] has endpoints k*l and k*h in sorted order.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - k: Signed arbitrary-precision integer.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_scale :: proc(a: Ball, k: Z) -> Ball {
	if k.negative { return b_neg(b_scale(a, mag(k))) }
	return {mul(a.lo, k), mul(a.hi, k), a.valid}
}

// b_div_int divides an interval by a positive machine integer.
//
// Mathematical definition:
//   [floor(lo/k),ceil(hi/k)] for k > 0.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_div_int :: proc(a: Ball, k: int) -> Ball {
	assert(k > 0)
	d := integer(k)
	return {directed(a.lo, d, .Down), directed(a.hi, d, .Up), a.valid}
}

// b_div bounds a quotient using all four endpoint pairs, rejecting poles.
//
// Mathematical definition:
//   Enclose all x/y with x in a and y in b, requiring 0 outside b.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - b: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_div :: proc(a, b: Ball, scale: Z) -> Ball {
	if !a.valid || contains_zero(b) { return {} }
	lo, hi := Z{}, Z{}
	first := true
	for x in ([2]Z{a.lo, a.hi}) {
		v := mul(x, scale)
		for y in ([2]Z{b.lo, b.hi}) {
			u, w := directed(v, y, .Down), directed(v, y, .Up)
			if first || compare(u, lo) < 0 { lo = u }
			if first || compare(w, hi) > 0 { hi = w }
			first = false
		}
	}
	return {lo, hi, true}
}

// b_sqrt bounds a real square root by integer roots of scaled endpoints.
//
// Mathematical definition:
//   sqrt(x/scale)*scale = sqrt(x*scale) for x >= 0.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_sqrt :: proc(a: Ball, scale: Z) -> Ball {
	if !a.valid || a.lo.negative { return {} }
	u := root(mul(a.lo, scale), 2)
	v := mul(a.hi, scale)
	w := root(v, 2)
	if compare(mul(w, w), v) < 0 { w = add(w, integer(1)) }
	return {u, w, true}
}

// b_power applies interval exponentiation by repeated squaring.
//
// Mathematical definition:
//   Enclose x^k for x in a, rejecting division across zero.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - k: Integer parameter.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_power :: proc(a: Ball, k: int, scale: Z) -> Ball {
	if k < 0 { return b_div(point(scale), b_power(a, -k, scale), scale) }
	v, t := point(scale), a
	for j := k; j > 0; j /= 2 {
		if j % 2 != 0 { v = b_mul(v, t, scale) }
		if j > 1 { t = b_mul(t, t, scale) }
		if bit_length(b_max(t)) + bit_length(b_max(v)) > 50000 { return {} }
	}
	return v
}

// tiny checks whether a term is at most four units in magnitude.
//
// Mathematical definition:
//   max(|lo|,|hi|) <= 4 in grid units.
//
// Input parameters:
//   - a: Outward-rounded interval.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
tiny :: proc(a: Ball) -> bool { return compare(b_max(a), integer(4)) <= 0 }

// b_exp halves the argument to at most one, sums exp, then undoes the halvings.
//
// Mathematical definition:
//   exp(2*x) = exp(x)^2. The reduced Taylor tail is bounded by twice the last term.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_exp :: proc(a: Ball, scale: Z) -> Ball {
	if !a.valid { return {} }
	if a.hi.negative { return b_div(point(scale), b_exp(b_neg(a), scale), scale) }
	x := a
	k := 0
	for compare(b_max(x), scale) > 0 {
		k += 1
		if k > 13 { return {} }
		x = b_div_int(x, 2)
	}
	s, t := point(scale), point(scale)
	for j in 1 ..= max(2500, bit_length(scale)) {
		t = b_div_int(b_mul(t, x, scale), j)
		s = b_add(s, t)
		if tiny(t) {
			s = b_widen(s, shift(b_max(t), 1))
			for _ in 0 ..< k { s = b_mul(s, s, scale) }
			return s
		}
	}
	return {}
}

// odd_series evaluates atan or atanh for |x| <= 1/2. Remaining powers decay at least geometrically.
//
// Mathematical definition:
//   Sum of x^(2*k+1)/(2*k+1) with alternating or positive signs.
//
// Input parameters:
//   - x: Outward-rounded interval.
//   - alternating: Alternate signs for atan, or use positive signs for atanh.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
odd_series :: proc(x: Ball, alternating: bool, scale: Z) -> Ball {
	if !x.valid || compare(shift(b_max(x), 1), scale) > 0 { return {} }
	step := b_mul(x, x, scale)
	if alternating { step = b_neg(step) }
	s, p := x, x
	for j in 1 ..= max(4000, bit_length(scale)) {
		p = b_mul(p, step, scale)
		t := b_div_int(p, 2 * j + 1)
		s = b_add(s, t)
		if tiny(t) { return b_widen(s, shift(b_max(t), 1)) }
	}
	return {}
}

// b_pi bounds pi using Machin's identity 16*atan(1/5) - 4*atan(1/239).
//
// Mathematical definition:
//   pi = 16*atan(1/5)-4*atan(1/239).
//
// Input parameters:
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_pi :: proc(scale: Z) -> Ball {
	u := odd_series(enclosure(frac(1, 5), scale), true, scale)
	v := odd_series(enclosure(frac(1, 239), scale), true, scale)
	return b_sub(b_scale(u, integer(16)), b_scale(v, integer(4)))
}

// b_ln reduces by a power of two, then uses ln(y) = 2*atanh((y-1)/(y+1)).
//
// Mathematical definition:
//   ln(2^k*y) = k*ln(2)+2*atanh((y-1)/(y+1)).
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_ln :: proc(a: Ball, scale: Z) -> Ball {
	if !a.valid || a.lo.negative || zero(a.lo) { return {} }
	e := bit_length(a.lo) - bit_length(scale)
	if compare(shift(a.lo, max(0, -e)), shift(scale, max(0, e))) < 0 { e -= 1 }
	if abs(e) > 50000 { return {} }
	x := b_scale(a, shift(integer(1), max(0, -e)))
	if e > 0 {
		divisor := shift(integer(1), e)
		x = {directed(x.lo, divisor, .Down), directed(x.hi, divisor, .Up), true}
	}
	one_b := point(scale)
	y := b_div(b_sub(x, one_b), b_add(x, one_b), scale)
	r := odd_series(y, false, scale)
	if e != 0 { r = b_add(r, b_scale(odd_series(enclosure(frac(1, 3), scale), false, scale), integer(e))) }
	return b_scale(r, integer(2))
}

// b_atan uses reciprocal symmetry and the half-angle formula before the small series.
//
// Mathematical definition:
//   atan(x) = 2*atan(x/(1+sqrt(1+x^2))).
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_atan :: proc(a: Ball, scale: Z) -> Ball {
	if !a.valid { return {} }
	if a.hi.negative { return b_neg(b_atan(b_neg(a), scale)) }
	o := point(scale)
	x := a
	reciprocal := compare(a.lo, scale) > 0
	if reciprocal { x = b_div(o, x, scale) }
	y := b_div(x, b_add(o, b_sqrt(b_add(o, b_mul(x, x, scale)), scale)), scale)
	r := b_scale(odd_series(y, true, scale), integer(2))
	if reciprocal { return b_sub(b_div_int(b_pi(scale), 2), r) }
	return r
}

// b_trig uses integer period reduction followed by a Taylor sum with a geometric tail bound.
//
// Mathematical definition:
//   sin and cos are periodic with period 2*pi. The tail uses a bound on successive term ratios.
//
// Input parameters:
//   - a: Outward-rounded interval.
//   - cosine: Select cosine when true and sine otherwise.
//   - scale: Positive grid units per unit of real value.
//
// Output parameters:
//   None.
//
// Return values:
//   The enclosing interval, marked invalid if evaluation fails.
b_trig :: proc(a: Ball, cosine: bool, scale: Z) -> Ball {
	if !a.valid { return {} }
	x := a
	if compare(b_max(a), mul(scale, integer(7))) > 0 {
		period := b_scale(b_pi(scale), integer(2))
		x = b_sub(a, b_scale(period, quo(a.lo, period.lo)))
	}
	if compare(b_max(x), mul(scale, integer(8))) > 0 { return {} }
	step := b_neg(b_mul(x, x, scale))
	s := point(scale) if cosine else x
	t := s
	for i in 1 ..= max(2500, bit_length(scale)) {
		k := 2 * i + int(!cosine)
		t = b_div_int(b_mul(t, step, scale), k * (k - 1))
		s = b_add(s, t)
		if k >= 12 && tiny(t) { return b_widen(s, shift(b_max(t), 1)) }
	}
	return {}
}

// decimal places the decimal point in an integer measured in units of 10^(-places).
//
// Mathematical definition:
//   The text represents a*10^(-places).
//
// Input parameters:
//   - a: Signed arbitrary-precision integer.
//   - places: Requested decimal places.
//
// Output parameters:
//   None.
//
// Return values:
//   Plain-text result.
decimal :: proc(a: Z, places: int) -> string {
	s := format(mag(a))
	if len(s) <= places { s = strings.concatenate({strings.repeat("0", places + 1 - len(s)), s}) }
	if places > 0 { s = strings.concatenate({s[:len(s) - places], ".", s[len(s) - places:]}) }
	if a.negative { return strings.concatenate({"-", s}) }
	return s
}
