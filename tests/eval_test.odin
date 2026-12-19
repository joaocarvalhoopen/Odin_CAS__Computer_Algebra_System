package tests

import n "../src/num"
import "core:testing"

@(test)
high_precision :: proc(t: ^testing.T) {
	check(
		t,
		{
			{
				"N(pi,100)",
				"3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170680",
			},
			{"N(e,50)", "2.71828182845904523536028747135266249775724709369996"},
			{"N(ln(2),60)", "0.693147180559945309417232121458176568075500134360255254120680"},
			{"N(sqrt(2),50)", "1.41421356237309504880168872420969807856967187537695"},
			{"N(sin(1),50)", "0.84147098480789650665250232163029899962256306079837"},
			{"ball(1/3,10)", "[0.3333333333, 0.3333333334]"},
			{":precision 12", "precision 12"},
			{"N(-1/7)", "-0.142857142857"},
			{"N(sin(2)^2+cos(2)^2,50)", "1.00000000000000000000000000000000000000000000000000"},
			{"N(sin(1/10^30)/(1/10^30),30)", "1.000000000000000000000000000000"},
			{"N(ln(3)-ln(2)-ln(3/2),30)", "0.000000000000000000000000000000"},
		},
	)
}

@(test)
interval_invariants :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 1000 {
		mem_reset(&h)
		scale := n.power(n.integer(10), i % 40 + 4)
		x := n.frac(int(random(&h) % 999) - 499, i + 1)
		y := n.frac(int(random(&h) % 998) + 1, 17)
		lo, hi := n.exact(n.binary(x, 70, .Down)), n.exact(n.binary(x, 70, .Up))
		testing.expect(t, n.cmp(lo, x) <= 0 && n.cmp(hi, x) >= 0)
		a, b := n.enclosure(x, scale), n.enclosure(y, scale)
		encloses(t, n.b_add(a, b), scale, n.plus(x, y))
		encloses(t, n.b_mul(a, b, scale), scale, n.times(x, y))
		encloses(t, n.b_div(a, b, scale), scale, n.divide(x, y))
		s := n.b_sqrt(b, scale)
		encloses(t, n.b_mul(s, s, scale), scale, y)
	}
}

encloses :: proc(t: ^testing.T, b: n.Ball, scale: n.Z, v: n.Q) {
	testing.expect(
		t,
		b.valid && n.cmp(n.ratio(b.lo, scale), v) <= 0 && n.cmp(n.ratio(b.hi, scale), v) >= 0,
	)
}
