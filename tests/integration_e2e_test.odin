package tests

import "../src/cas"
import "core:fmt"
import "core:mem"
import "core:strings"
import "core:testing"

Case :: struct {
	input, want: string,
}

check :: proc(t: ^testing.T, cases: []Case) {
	h: Harness
	_ = begin(&h)
	defer finish(t, &h)
	alloc := mem.tracking_allocator(&h.track)
	s: cas.Session
	defer cas.reset(&s)
	for c in cases {
		r := cas.execute(&s, c.input, alloc)
		defer delete(r.text, alloc)
		if !r.ok ||
		   r.text !=
			   c.want {testing.expectf(t, false, "%s returned %s, expected %s", c.input, r.text, c.want)}
	}
}

@(test)
expressions :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"-2^2 + 5!", "116"},
			{"2^3^2", "512"},
			{"0xFF+1", "256"},
			{"0.1+0.2", "3/10"},
			{"3x + 2(x+1) - 3*x", "2 * (x + 1)"},
			{"x^3*x^4/x", "x^6"},
			{"1/0", "undefined"},
			{"0^0", "undefined"},
			{"sqrt(-12)", "2 * i * sqrt(3)"},
			{"i^(-5)", "-i"},
			{"sin(pi/3)^2+cos(pi/3)^2", "1"},
			{"simplify(sin(t)^2+cos(t)^2)", "1"},
			{"sqrt(t^2)", "abs(t)"},
			{"assume(t,positive)", "t"},
			{"sqrt(t^2)", "t"},
			{"f(t) := t^2 + 2", "f(t)"},
			{"t:=3", "3"},
			{"f(4)", "18"},
			{"_ + t", "21"},
			{"subs(x-y,[x,y],[y,x])", "y - x"},
			{":clear", "cleared"},
			{"t", "t"},
		},
	)
}

@(test)
invalid_input :: proc(t: ^testing.T) {
	h: Harness
	_ = begin(&h); defer finish(t, &h)
	alloc := mem.tracking_allocator(&h.track)
	s: cas.Session; defer cas.reset(&s)
	for line in ([]string{"1+", "3..4", "x,,y", "sin(", "[1,2)", "x := (2+)", ":precision 0", "3:=4", "x^(10^9) + (1+)"}) {
		r := cas.execute(&s, line, alloc); defer delete(r.text, alloc)
		testing.expect(t, !r.ok && len(r.text) > 0)
	}
	r := cas.execute(&s, "x", alloc); defer delete(r.text, alloc)
	testing.expect_value(t, r.text, "x")
}

@(test)
roundtrip :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for input in ([]string{"a^(b^c)", "(a^b)^c", "-x^2/(y*z)", "[x,y+z,2/3]", "sin(x + 2) = 4", "(-x/3)^2", "sqrt(2)*x^(-3)", "f(x,y^z)+2^(-1)", "8*x^(2/3)/(5*y^2)"}) {
		a := cas.calculate(input)
		b := cas.calculate(a.text)
		testing.expect(t, a.ok && b.ok)
		testing.expect_value(t, b.text, a.text)
	}
}

@(test)
polynomials :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"expand((x+1)^3)", "x^3 + 3 * x^2 + 3 * x + 1"},
			{"factor(x^4-1)", "(x - 1) * (x + 1) * (x^2 + 1)"},
			{"cancel((x^2-1)/(x-1))", "x + 1"},
			{"gcd(x^3-x,x^2-1)", "x^2 - 1"},
			{"poly_div(x^4-2*x^3+1,x-2)", "[x^3, 1]"},
			{"coeff((x-2)^6,x,4)", "60"},
			{"resultant(x^2-1,x-3,x)", "8"},
			{"discriminant(2x^2+3x+5)", "-31"},
			{"degree(0)", "-1"},
			{"cancel(apart(1/(x*(x-1)^2),x)-1/(x*(x-1)^2),x)", "0"},
		},
	)
}

@(test)
factor_properties :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 120 {
		mem_reset(&h)
		f := fmt.aprintf(
			"%d*(x+%d)^%d*(x-%d)*(x^2+1)",
			i + 1,
			random(&h) % 19,
			i % 3 + 1,
			random(&h) % 29,
		)
		r := cas.calculate(strings.concatenate({"expand(factor(", f, ") - (", f, "))"}))
		testing.expect_value(t, r.text, "0")
	}
}

@(test)
combinatorics :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"fib(100)", "354224848179261915075"},
			{"binomial(100,50)", "100891344545564193334812497256"},
			{"bell(10)", "115975"},
			{"partitions(20)", "627"},
			{"stirling1(5,2)", "-50"},
			{"stirling2(5,2)", "15"},
			{"catalan(10)", "16796"},
			{"bernoulli(12)", "-691/2730"},
			{"continued_fraction(355/113)", "[3, 7, 16]"},
			{"isqrt(2^200)", "1267650600228229401496703205376"},
		},
	)
}
