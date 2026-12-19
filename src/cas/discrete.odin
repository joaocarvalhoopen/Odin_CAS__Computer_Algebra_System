package cas

import n "../num"

// range_product uses a balanced tree to multiply the integers lo through hi.
//
// Mathematical definition:
//   Product of j over lo <= j <= hi, equal to 1 for an empty range.
//
// Input parameters:
//   - lo: Lower endpoint or first index.
//   - hi: Upper endpoint or last index.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
range_product :: proc(lo, hi: int) -> n.Z {
	if hi < lo { return n.integer(1) }
	if hi == lo { return n.integer(lo) }
	m := (lo + hi) / 2
	return n.mul(range_product(lo, m), range_product(m + 1, hi))
}

// factorial returns k! including 0! = 1.
//
// Mathematical definition:
//   k! = product of j from 1 through k.
//
// Input parameters:
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
factorial :: proc(k: int) -> E { return number(n.whole(range_product(1, k))) }

// choose computes the binomial coefficient by exact successive divisions.
//
// Mathematical definition:
//   C(a,b) = a!/(b!*(a-b)!) when 0 <= b <= a, otherwise zero.
//
// Input parameters:
//   - a: Integer parameter.
//   - b: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The exact signed integer.
choose :: proc(a, b: int) -> n.Z {
	if b < 0 || b > a { return {} }
	v := n.integer(1)
	for i in 1 ..= min(b, a - b) { v = n.quo(n.mul(v, n.integer(a - i + 1)), n.integer(i)) }
	return v
}

// fibonacci returns F(k) and F(k+1) by fast doubling for k >= 0.
//
// Mathematical definition:
//   F(0)=0, F(1)=1 and F(k+2)=F(k+1)+F(k).
//
// Input parameters:
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   Consecutive values F(k) and F(k+1).
fibonacci :: proc(k: int) -> (n.Z, n.Z) {
	if k == 0 { return {}, n.integer(1) }
	a, b := fibonacci(k / 2)
	c := n.mul(a, n.sub(n.add(b, b), a))
	d := n.add(n.mul(a, a), n.mul(b, b))
	if k % 2 == 0 { return c, d }
	return d, n.add(c, d)
}

// counting evaluates triangular recurrences for partitions, Bell and Stirling numbers.
//
// Mathematical definition:
//   Stirling rows use S(k,j)=S(k-1,j-1)+j*S(k-1,j) for the second kind.
//
// Input parameters:
//   - name: Operation or function name.
//   - k: Integer parameter.
//   - r: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
counting :: proc(name: string, k, r: int) -> E {
	if k > 500 { return fail("counting argument exceeds 500") }
	v := make([]n.Z, k + 1)
	v[0] = n.integer(1)
	for i in 1 ..= k {
		if name == "partitions" {
			for j in i ..= k { v[j] = n.add(v[j], v[j - i]) }
		} else {
			for j := i; j > 0; j -= 1 {
				f := j if name != "stirling1" else 1 - i
				v[j] = n.add(v[j - 1], n.mul(n.integer(f), v[j]))
			}
			v[0] = {}
		}
	}
	if name == "bell" {
		total: n.Z
		for a in v { total = n.add(total, a) }
		return number(n.whole(total))
	}
	if r < 0 || r > k { return int_e(0) }
	return number(n.whole(v[r]))
}

// bernoulli evaluates the triangular rational recurrence with B(1) = -1/2.
//
// Mathematical definition:
//   Sum of C(k+1,j)*B(j) for j from 0 to k is 0 when k > 0.
//
// Input parameters:
//   - k: Integer parameter.
//
// Output parameters:
//   None.
//
// Return values:
//   The resulting expression in the active arena.
bernoulli :: proc(k: int) -> E {
	if k == 1 { return rat(-1, 2) }
	if k % 2 == 1 { return int_e(0) }
	if k > 100 { return fail("Bernoulli index exceeds 100") }
	v := make([]n.Q, k + 1)
	for i in 0 ..= k {
		v[i] = n.frac(1, i + 1)
		for j := i; j > 0; j -= 1 {
			v[j - 1] = n.times(n.q(j), n.minus(v[j - 1], v[j]))
		}
	}
	return number(v[0])
}

// discrete dispatches exact integer, combinatorial and continued-fraction operations.
//
// Mathematical definition:
//   Dispatch exact recurrences, Euclidean operations and finite continued fractions.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
discrete :: proc(name: string, a: []E) -> E {
	if len(a) < 1 || len(a) > 3 { return nil }
	x := a[0]
	if name == "continued_fraction" && len(a) == 1 && x.kind == .Number {
		q := x.value
		v: [dynamic]E
		for {
			f := n.floor(q)
			append(&v, number(n.whole(f)))
			rest := n.minus(q, n.whole(f))
			if n.zero(rest.n) { break }
			q = n.divide(n.q(1), rest)
		}
		return list(v[:])
	}
	if x.kind != .Number || !n.one(x.value.d) { return nil }
	u := x.value.n
	k := small(x, -1)
	if len(a) == 1 {
		switch name {
		case "isqrt":
			if u.negative {
				return engine().bad
			}
			return number(n.whole(n.root(u, 2)))
		case "hex":
			return intern(.Decimal, n.format(u, 16), {x})
		case "fib", "fibonacci", "bell", "partitions", "catalan", "bernoulli":
			if k < 0 { return fail("expected a nonnegative index up to 100000") }
			if name == "catalan" {
				if k > 5000 { return fail("Catalan index exceeds 5000") }
				return number(n.whole(n.quo(choose(2 * k, k), n.integer(k + 1))))
			}
			if name == "bernoulli" { return bernoulli(k) }
			if name == "bell" || name == "partitions" { return counting(name, k, k) }
			z, _ := fibonacci(k)
			return number(n.whole(z))
		}
	}
	if len(a) == 2 && a[1].kind == .Number && n.one(a[1].value.d) {
		v := a[1].value.n
		r := small(a[1], -1)
		switch name {
		case "gcd":
			return number(n.whole(n.gcd(u, v)))
		case "lcm":
			return number(n.whole(n.lcm(u, v)))
		case "egcd":
			g, s, t := n.egcd(u, v)
			return list({number(n.whole(g)), number(n.whole(s)), number(n.whole(t))})
		case "%", "mod", "divmod":
			if n.zero(v) { return engine().bad }
			q, m := n.divmod(u, v)
			if name == "divmod" { return list({number(n.whole(q)), number(n.whole(m))}) }
			if m.negative { m = n.add(m, n.mag(v)) }
			return number(n.whole(m))
		case "iroot":
			if u.negative || r < 1 || r > 1000 { return engine().bad }
			return number(n.whole(n.root(u, r)))
		case "binomial", "choose", "stirling1", "stirling2":
			if k < 0 ||
			   k > 10000 ||
			   r < 0 { return fail("expected nonnegative integer arguments with first index <= 10000") }
			if name == "binomial" || name == "choose" { return number(n.whole(choose(k, r))) }
			return counting(name, k, r)
		}
	}
	return nil
}

// integer_arg tests whether a symbolic operand is a rational integer.
//
// Mathematical definition:
//   An exact rational is integral precisely when its denominator is one.
//
// Input parameters:
//   - a: Symbolic expression.
//
// Output parameters:
//   None.
//
// Return values:
//   True if the stated condition holds, false otherwise.
integer_arg :: proc(a: E) -> bool { return a.kind == .Number && n.one(a.value.d) }

// modular dispatches congruence arithmetic, bit operations and arithmetic shifts.
//
// Mathematical definition:
//   Integer residue operations use nonnegative representatives for positive moduli.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
modular :: proc(name: string, a: []E) -> E {
	k := 0
	switch name {
	case "bitnot", "bitlen":
		k = 1
	case "modinv", "bitand", "bitor", "bitxor", "shl", "shr":
		k = 2
	case "powmod":
		k = 3
	case "crt":
		if len(a) != 2 ||
		   a[0].kind != .List ||
		   a[1].kind != .List ||
		   len(a[0].args) != len(a[1].args) { return fail("expected crt(residues,moduli) with matching lists") }
		r, m := n.Z{}, n.integer(1)
		for v, i in a[0].args {
			d := a[1].args[i]
			if !integer_arg(v) || !integer_arg(d) { return fail("expected integer congruences") }
			ok: bool
			r, m, ok = n.crt_pair(r, m, v.value.n, d.value.n)
			if !ok { return engine().bad }
		}
		return list({number(n.whole(r)), number(n.whole(m))})
	case:
		return nil
	}
	if len(a) != k { return fail("wrong number of integer arguments") }
	for t in a {
		if !integer_arg(t) {
			return fail("expected integer arguments")
		}
	}
	u := a[0].value.n
	if name == "bitlen" { return int_e(n.bit_length(u)) }
	v: n.Z
	if k >= 2 { v = a[1].value.n }
	out: n.Z
	ok := true
	switch name {
	case "powmod":
		if n.bit_length(v) > 8192 { return fail("modular exponent too large") }
		out, ok = n.pow_mod(u, v, a[2].value.n)
	case "modinv":
		out, ok = n.inverse_mod(u, v)
	case "shl", "shr":
		bits := small(a[1], -1)
		if bits < 0 { return fail("invalid shift distance") }
		if name ==
		   "shl" { out = n.shift(u, bits) } else { out = n.directed(u, n.shift(n.integer(1), bits), .Down) }
	case:
		out = n.bitwise(u, v, name)
	}
	if !ok { return engine().bad }
	return number(n.whole(out))
}

// sum_powers constructs polynomial antidifferences by telescoping consecutive powers.
//
// Mathematical definition:
//   S(n)-S(n-1) = f(n) and the requested sum equals S(hi)-S(lo-1).
//
// Input parameters:
//   - f: Symbolic expression.
//   - x: Symbolic argument or indeterminate.
//   - lo: Lower endpoint or first index.
//   - hi: Upper endpoint or last index.
//
// Output parameters:
//   None.
//
// Return values:
//   The computed expression, or nil if the method does not apply.
sum_powers :: proc(f, x, lo, hi: E) -> E {
	p, ok := polynomial(f, x)
	if !ok || len(p) > 31 || !free(lo, x) || !free(hi, x) { return nil }
	sums := make([]Poly, len(p))
	total: Poly
	for c, k in p {
		s := zeros(k + 2)
		for j in 1 ..= k + 1 { s[j] = n.whole(choose(k + 1, j)) }
		for j in 0 ..< k { s = p_add(s, p_scale(sums[j], n.whole(choose(k + 1, j))), true) }
		sums[k] = p_scale(s, n.frac(1, k + 1))
		total = p_add(total, p_scale(sums[k], c))
	}
	result := from_poly(total, x)
	return sub(at(result, x, hi), at(result, x, sub(lo, int_e(1))))
}

// prime_command uses a segmented sieve for counting and listing primes through the supplied bound.
//
// Mathematical definition:
//   Mark multiples of each prime p starting at p^2.
//
// Input parameters:
//   - name: Operation or function name.
//   - a: Ordered expressions.
//
// Output parameters:
//   None.
//
// Return values:
//   The command result, or nil if another handler should try.
prime_command :: proc(name: string, a: []E) -> E {
	if name != "isprime" && name != "primepi" && name != "primes" { return nil }
	if len(a) != 1 { return fail("expected an integer bound") }
	k := small(a[0], work_limit(.sieve) + 1, work_limit(.sieve))
	if k > work_limit(.sieve) { exceeded(.sieve); return engine().bad }
	if name == "primes" && k > work_limit(.prime_list) { exceeded(.prime_list); return engine().bad }
	if k < 2 {
		if name == "isprime" { return sym("false") }
		return list(nil) if name == "primes" else int_e(0)
	}
	if name == "isprime" { return sym("true" if small_prime(k) else "false") }
	root := 1
	for (root + 1) * (root + 1) <= k { root += 1 }
	composite := make([]bool, root + 1)
	primes: [dynamic]int
	for i in 2 ..= root {
		if composite[i] { continue }
		append(&primes, i)
		for j := i * i; j <= root; j += i { composite[j] = true }
	}
	window := make([]bool, min(k, 65536))
	count := 0
	out: [dynamic]E
	for lo := 2; lo <= k; lo += len(window) {
		hi := min(k + 1, lo + len(window))
		for &v in window { v = false }
		for p in primes {
			if p * p >= hi { break }
			for j := max(p * p, ((lo + p - 1) / p) * p); j < hi; j += p { window[j - lo] = true }
		}
		for j in lo ..< hi {
			if window[j - lo] { continue }
			count += 1
			if name == "primes" { append(&out, int_e(j)) }
		}
	}
	return list(out[:]) if name == "primes" else int_e(count)
}
