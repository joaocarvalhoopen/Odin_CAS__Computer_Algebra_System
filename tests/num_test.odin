package tests
import n "../src/num"
import "core:testing"

@(test)
integer_properties :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 2500 {
		mem_reset(&h)
		a, b := random_integer(&h, 1 + i % 9), random_integer(&h, 1 + i % 5)
		q, r := n.divmod(a, b)
		testing.expect_value(t, n.compare(n.add(n.mul(q, b), r), a), 0)
		testing.expect(
			t,
			n.compare(n.mag(r), n.mag(b)) < 0 && (n.zero(r) || a.negative == r.negative),
		)
		c := random_integer(&h, 3)
		testing.expect_value(
			t,
			n.compare(n.mul(a, n.add(b, c)), n.add(n.mul(a, b), n.mul(a, c))),
			0,
		)
		if i % 10 == 0 {
			g, u, v := n.egcd(a, b)
			testing.expect_value(t, n.compare(n.add(n.mul(u, a), n.mul(v, b)), g), 0)
			testing.expect_value(t, n.compare(n.gcd(a, b), g), 0)
		}
		for base in ([2]int{10, 16}) {
			value, ok := n.parse_integer(n.format(a, base))
			testing.expect(t, ok && n.compare(a, value) == 0)
		}
	}
	for i in 0 ..< 60 {
		mem_reset(&h)
		a, b := random_integer(&h, 32 + i), random_integer(&h, 33 + i)
		q, r := n.divmod(n.mul(a, b), b)
		testing.expect(t, n.zero(r) && n.compare(q, a) == 0)
	}
}

random_integer :: proc(h: ^Harness, k: int) -> n.Z {
	a := n.Z{make([]u64, k), random(h) % 2 != 0}
	for &x in a.limbs {x = random(h)}
	return a
}

@(test)
rational_properties :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 1200 {
		mem_reset(&h)
		a, b, c :=
			n.ratio(random_integer(&h, 2), random_integer(&h, 1)),
			n.ratio(random_integer(&h, 1), random_integer(&h, 2)),
			n.frac(i - 500, i + 1)
		testing.expect_value(t, n.cmp(n.divide(n.times(a, b), b), a), 0)
		testing.expect_value(
			t,
			n.cmp(n.times(a, n.plus(b, c)), n.plus(n.times(a, b), n.times(a, c))),
			0,
		)
		testing.expect(t, !a.d.negative && n.one(n.gcd(a.n, a.d)))
	}
	a, ok := n.parse("12.34e-5")
	testing.expect(t, ok)
	testing.expect_value(t, n.show(a), "617/5000000")
	x := n.power(n.integer(53), 187)
	testing.expect_value(t, n.compare(n.root(n.mul(x, x), 2), x), 0)
	testing.expect_value(t, n.format(n.root(n.integer(124), 3)), "4")
	testing.expect_value(t, n.format(n.round(n.frac(-3, 2))), "-2")
}
