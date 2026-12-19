package tests

import "../src/cas"
import "core:fmt"
import "core:mem"
import "core:strings"
import "core:testing"

@(test)
symbolic_coefficients :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"risch(k,x)", "k * x"},
			{"risch(a*x^2+b*x+c,x)", "a * x^3 / 3 + b * x^2 / 2 + c * x"},
			{"risch(exp(a*x+b),x)", "exp(a * x + b) / a"},
			{"risch(x*exp(a*x),x)", "exp(a * x) * (x / a - 1 / a^2)"},
			{"risch(1/(x+a),x)", "ln(abs(a + x))"},
			{"risch(1/(x^2+a),x)", "atan(x / sqrt(a)) / sqrt(a)"},
			{"risch(1/(x^2+a^2),x)", "atan(x / a) / a"},
			{"risch(1/(x^2-a^2),x)", "ln(abs((x - a) / (a + x))) / (2 * a)"},
			{"risch(1/(x^2+a^2)^2,x)", "x / (2 * a^2 * (a^2 + x^2)) + atan(x / a) / (2 * a^3)"},
			{"risch(exp(a*x)/(b+exp(a*x)),x)", "ln(abs(b + exp(a * x))) / a"},
			{"integrate(1/(1+exp(a*x)),x)", "x - ln(exp(a * x) + 1) / a"},
			{"risch(x^a,x)", "x^(a + 1) / (a + 1)"},
			{"risch(exp(i*x),x)", "-i * exp(i * x)"},
			{"risch(exp(pi*x),x)", "exp(pi * x) / pi"},
			{"risch(exp(sin(a)*x),x)", "exp(x * sin(a)) / sin(a)"},
			{"risch(exp((1+sqrt(2))*x),x)", "exp(x * (sqrt(2) + 1)) * (sqrt(2) - 1)"},
			{"risch(_risch1*exp(a*x),x)", "_risch1 * exp(a * x) / a"},
			{"risch(exp(a*x^2),x)", "risch(exp(a * x^2), x)"},
			{"risch(sqrt(a*x+b),x)", "2 * (a * x + b)^(3/2) / (3 * a)"},
			{"risch((a+2*x)/(x^2+a*x+1)^(2/3),x)", "3 * (x^2 + a * x + 1)^(1/3)"},
		},
	)
}

@(test)
algebraic_fields :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"alg_reduce(1/(sqrt(2)+sqrt(3)),x)", "sqrt(3) - sqrt(2)"},
			{"alg_reduce(1/(1+rootof([-2,0,1],2)),x)", "rootof([-2, 0, 1], 2) - 1"},
			{"Y:=algroot(y^3+y-x,y,1)", "rootof([-x, 1, 0, 1], 1)"},
			{"Y^3+Y-x", "0"},
			{"alg_reduce((1+3Y^2)*algdiff(Y,x),x)", "1"},
			{"alg_reduce(diff(risch(Y,x),x)-Y,x)", "0"},
			{"alg_reduce(diff(risch(x^2*Y,x),x)-x^2*Y,x)", "0"},
			{"Z:=algroot(z^2+Y*z-x,z,1)", "rootof([-x, rootof([-x, 1, 0, 1], 1), 1], 1)"},
			{"alg_reduce(Z^2+Y*Z-x,x)", "0"},
			{"alg_reduce((2*Z+Y)*diff(Z,x)+diff(Y,x)*Z-1,x)", "0"},
			{"alg_reduce(diff(risch(diff(Z,x),x),x)-diff(Z,x),x)", "0"},
			{"risch(1/sqrt(x^3+x+1),x)", "non_elementary(1 / sqrt(x^3 + x + 1), x)"},
			{"risch(sqrt(x^3+1),x)", "non_elementary(sqrt(x^3 + 1), x)"},
			{"risch(1/(x^3+x+1)^(2/3),x)", "non_elementary(1 / (x^3 + x + 1)^(2/3), x)"},
			{"risch(1/(x^3+x+1)^(1/3),x)", "risch(1 / (x^3 + x + 1)^(1/3), x)"},
			{"risch(x^4/(1+x^5)^(3/7),x)", "7 * (x^5 + 1)^(4/7) / 20"},
			{"risch(diff(sqrt(1+x^3)*sqrt(1+x^5),x),x)", "sqrt(x^3 + 1) * sqrt(x^5 + 1)"},
		},
	)
}

@(test)
extension_derivative_recovery :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for v in ([]string{"Y", "x*Y", "1/Y", "1/(Y+x+1)", "x^2*Y+x*Y^2", "exp(Y)", "ln(Y+1)", "x*sqrt(1+x^3)", "sqrt(1+x^5)*sqrt(1+x^3)", "Y*exp(Y)", "ln(Y^2+x+3)+x*Y", "(x+sqrt(x^3+1))*exp(sqrt(x^3+1))"}) {
		mem_reset(&h)
		s: cas.Session
		defer cas.reset(&s)
		_ = cas.execute(&s, "Y:=algroot(y^3+y^2-x^2,y,1)")
		_ = cas.execute(&s, fmt.aprintf("F:=diff(%s,x)", v))
		r := cas.execute(&s, "G:=risch(F,x)")
		testing.expectf(
			t,
			r.ok && !strings.contains(r.text, "risch(") && !strings.contains(r.text, "non_elementary"),
			"recovery of %s gave %s",
			v,
			r.text,
		)
		verify := cas.execute(&s, "alg_reduce(diff(G,x)-F,x)")
		testing.expectf(t, verify.ok && verify.text == "0", "%s gave residual %s", v, verify.text)
	}
}

@(test)
parametric_numerical_checks :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for f in ([]string{"exp(a*x+b)", "x*exp(a*x)", "1/(a*x^2+b*x+c)", "ln(a*x+b)", "1/(x^2+a^2)^2", "(3*x^2+1)*sqrt(x^3+x+1)", "1/(x*sqrt(1+x^3))", "x/sqrt(1+x^4)", "sqrt(x^2+a^2)", "exp((sqrt(2)+1)*x)"}) {
		mem_reset(&h)
		v := cas.calculate(fmt.aprintf("risch(%s,x)", f))
		if !v.ok || strings.contains(v.text, "risch(") || strings.contains(v.text, "non_elementary") {
			testing.expectf(t, false, "%s failed: %s", f, v.text)
			continue
		}
		for _ in 0 ..< 4 {
			x := random(&h) % 13 + 1
			a := random(&h) % 7 + 1
			line := fmt.aprintf("N(subs(diff(%s,x)-(%s),[x,a,b,c],[%d/3,%d,1,7]),30)", v.text, f, x, a)
			result := cas.calculate(line)
			testing.expectf(
				t,
				result.ok && result.text == "0.000000000000000000000000000000",
				"%s gave %s",
				line,
				result.text,
			)
		}
	}
}

@(test)
higher_degree_and_enclosures :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"N(get(solve(x^5-x-1=0,x),1),30)", "1.167303978261418684256045899855"},
			{"N(rootof([-2,0,1],1),20)", "-1.41421356237309504880"},
			{"N(rootof([-2,0,1],2),20)", "1.41421356237309504880"},
			{"N(logsum([-2,0,1],[1],2),25)", "0.6931471805599453094172321"},
			{"nroots(x^41-2,x,8)", "[1.01704974]"},
			{"factor_mod(x^4-1,x,1013)", "(x + 1) * (x + 45) * (x + 968) * (x + 1012)"},
			{":limit prime 2147483647", "prime 2147483647"},
			{"factor_mod(x^4-1,x,2147483647)", "(x + 1) * (x + 2147483646) * (x^2 + 1)"},
			{"groebner([a+b+c+d+f+g+h+j+k],[a,b,c,d,f,g,h,j,k])", "[a + b + c + d + f + g + h + j + k]"},
			{"degree(x^600+1,x)", "600"},
			{"irreducible(x^512+1,x)", "true"},
			{"factor(x^24+1)", "(x^8 + 1) * (x^16 - x^8 + 1)"},
			{"det(eye(200))", "1"},
			{"degree(series(exp(x),x,0,48),x)", "48"},
			{"limit(40!*(exp(x)-sum(x^k/k!,k,0,39))/x^40,x,0)", "1"},
			{"degree(diff(x^170,x,160),x)", "10"},
			{"sum(k^2,k,1,1000000000)", "333333333833333333500000000"},
			{"primepi(12000000)", "788060"},
		},
	)
}

@(test)
session_budgets :: proc(t: ^testing.T) {
	h: Harness
	_ = begin(&h)
	defer finish(t, &h)
	alloc := mem.tracking_allocator(&h.track)
	s: cas.Session
	defer cas.reset(&s)
	l: cas.Session
	defer cas.reset(&l)
	s.limits[.series] = 4
	for c in ([]Case{{"a:=23", "23"}, {":limit steps 1000", "steps 1000"}, {":limit field_steps 1", "field_steps 1"}}) {
		v := cas.execute(&s, c.input, alloc); defer delete(v.text, alloc)
		testing.expect_value(t, v.text, c.want)
	}
	for line in ([]string{"expand((x+1)^50)", "series(exp(x),x,0,5)", "risch(exp(x^2),x)", ":limit tower 0", ":limit invalid 1", ":limit matrix_size -1", "rootof([1,0,1],4)", "rootof([1,0],1)"}) {
		v := cas.execute(&s, line, alloc); defer delete(v.text, alloc)
		testing.expectf(t, !v.ok, "expected failure on %s, got %s", line, v.text)
	}
	for c in ([]Case{{"ans", "23"}, {":limits reset", "limits reset"}, {"a", "23"}, {":limit degree 1400", "degree 1400"}, {"degree(x^1200,x)", "1200"}}) {
		v := cas.execute(&s, c.input, alloc); defer delete(v.text, alloc)
		testing.expect_value(t, v.text, c.want)
	}
	r := cas.execute(&l, "degree(x^1200,x)", alloc); defer delete(r.text, alloc)
	testing.expect(t, !r.ok)
	s.limits[.digits] = 1200
	b := cas.execute(&s, "N(1/7,1100)", alloc); defer delete(b.text, alloc)
	testing.expect(t, b.ok && len(b.text) == 1102 && strings.has_prefix(b.text, "0.142857142857"))
	p := cas.execute(&s, "N(pi,501)", alloc); defer delete(p.text, alloc)
	testing.expect(t, p.ok && len(p.text) == 503 && strings.has_prefix(p.text, "3.14159265358979323846"))
	nr := cas.execute(&s, "nroots(20x-1,x,400)", alloc); defer delete(nr.text, alloc)
	testing.expect(t, nr.ok && len(nr.text) == 404 && strings.has_prefix(nr.text, "[0.0500000"))
}

@(test)
cyclic_symbolic_matrices :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"A:=[[0,1,0],[0,0,1],[a,b,c]]", "[[0, 1, 0], [0, 0, 1], [a, b, c]]"},
			{"minpoly(A,t)", "t^3 - c * t^2 - b * t - a"},
			{"rank(jordan(eye(101)))", "101"},
		},
	)
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for a in ([]string{"[[0,1,0],[0,0,1],[a,b,c]]", "[[1,a,0],[0,2,1],[1,0,3]]", "[[0,1,0,0],[0,0,1,0],[0,0,0,1],[a,b,c,d]]"}) {
		mem_reset(&h)
		s: cas.Session
		defer cas.reset(&s)
		for line in ([]string{fmt.aprintf("A:=%s", a), "D:=jordan_decomposition(A)", "P:=get(D,1)", "J:=get(D,2)"}) {
			v := cas.execute(&s, line)
			testing.expectf(t, v.ok, "failed %s: %s", line, v.text)
		}
		res := cas.execute(&s, "rank(simplify(A*P-P*J))")
		testing.expectf(t, res.ok && res.text == "0", "failed %s, residual rank %s", a, res.text)
	}
}
