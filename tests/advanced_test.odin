package tests

import "../src/cas"
import "core:fmt"
import "core:strings"
import "core:testing"

@(test)
conditional_rules :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"assume(-2<x<-1)", "x"},
			{"abs(x)", "-x"},
			{"ask(x<0)", "true"},
			{"ask(x< -3)", "false"},
			{"forget(x)", "x"},
			{"ask(x<0)", "unknown"},
			{"assume(x>0)", "x"},
			{"sqrt(x^2)", "x"},
			{"assume(z,complex)", "z"},
			{"ln(exp(z))", "ln(exp(z))"},
			{"assume(y,positive)", "y"},
			{"expand_log(ln(x*y))", "ln(x) + ln(y)"},
			{"replace(f(x)+f(y),f(_a),_a^2)", "x^2 + y^2"},
			{"match(f(x,y),f(_a,_a))", "false"},
			{"subs(piecewise(t<0,-t,t),t,-4)", "4"},
			{"piecewise(2>1,3,1/0)", "3"},
			{"sqrt(3+2sqrt(2))", "sqrt(2) + 1"},
			{"1/sqrt(2)", "sqrt(2) / 2"},
			{"factor(x^2-y^2)", "(x + y) * (x - y)"},
			{"cancel((x^2-y^2)/(x-y))", "x + y"},
		},
	)
}

@(test)
discrete_and_complex :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"sum(k^2,k,1,n)", "n^3 / 3 + n^2 / 2 + n / 6"},
			{"modinv(5,13)", "8"},
			{"modinv(2,4)", "undefined"},
			{"powmod(5,-2,13)", "12"},
			{"crt([2,3,2],[3,5,7])", "[23, 105]"},
			{"crt([2,4],[4,6])", "[10, 12]"},
			{"crt([2,3],[4,6])", "undefined"},
			{"bitxor(-5,9)", "-14"},
			{"bitnot(-1)", "0"},
			{"shr(-5,1)", "-3"},
			{"primepi(100000)", "9592"},
			{"primes(12)", "[2, 3, 5, 7, 11]"},
			{"(3+4*i)^3", "44 * i - 117"},
			{"(1+i)*(1-i)", "2"},
			{"abs(3+4*i)", "5"},
			{"re(x+i*y)", "x"},
			{"im(x+i*y)", "y"},
			{"adjoint([[1+i,x],[2*i,3]])", "[[-i + 1, -2 * i], [x, 3]]"},
		},
	)
}

@(test)
transforms :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"ode(2*y+4,y,x,0,1)", "3 * exp(2 * x) - 2"},
			{"ode(x*y,y,x,0,1)", "exp(x^2 / 2)"},
			{"ode(x*y^2,y,x,0,2)", "1 / (-x^2 / 2 + 1/2)"},
			{"ode2(1,0,4,x)", "C1 * cos(2 * x) + C2 * sin(2 * x)"},
			{"laplace(t^3,t,s)", "6 / s^4"},
			{"laplace(exp(-2t)*sin(3t),t,s)", "3 / ((s + 2)^2 + 9)"},
			{"laplace(heaviside(t-3),t,s)", "exp(-3 * s) / s"},
			{"ilaplace(1/(s+2)^3,s,t)", "t^2 * exp(-2 * t) / 2"},
			{"ilaplace(3/((s+2)^2+9),s,t)", "exp(-2 * t) * sin(3 * t)"},
			{"simplify(diff(ode(y+x,y,x),x)-ode(y+x,y,x)-x)", "0"},
		},
	)
}

@(test)
quadrature :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"quad(x^4,x,0,1,25)", "0.2000000000000000000000000"},
			{"quad(exp(x),x,0,1,20)", "1.71828182845904523536"},
			{"quad(sin(x),x,1,0,20)", "-0.45969769413186028260"},
			{"quad(exp(-x^2),x,0,1,16)", "0.7468241328124270"},
			{"quad(1/(1+x^2),x,0,1,12)", "0.785398163397"},
			{"integrate(1/sqrt(x),x,0,1)", "2"},
			{"integrate(sin(x)^2,x,0,pi)", "pi / 2"},
			{"series(sqrt(x)*(1+x),x,0,3)", "sqrt(x) + x^(3/2)"},
			{"limit(x*exp(-x),x,infinity)", "0"},
			{"limit(exp(x)/x^3,x,infinity)", "infinity"},
		},
	)
}

@(test)
radical_solutions :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for f in ([]string{"x^3-2", "x^4-2", "x^4+5*x^2+4", "x^4-10*x^2+1"}) {
		for j in 1 ..= 4 {
			if j == 4 && f == "x^3-2" { continue }
			mem_reset(&h)
			line := fmt.aprintf("simplify(subs(%s,x,get(solve(%s,x),%d)))", f, f, j)
			r := cas.calculate(line)
			testing.expectf(t, r.ok && r.text == "0", "%s produced %s", line, r.text)
		}
	}
	for pair in ([]struct {
			f: string,
			j: int,
		}{{"x^3-x-1", 1}, {"x^3-3*x+1", 1}, {"x^3-3*x+1", 2}, {"x^3-3*x+1", 3}, {"x^4-x-1", 3}, {"x^4-x-1", 4}}) {
		mem_reset(&h)
		line := fmt.aprintf("N(subs(%s,x,get(solve(%s,x),%d)),55)", pair.f, pair.f, pair.j)
		r := cas.calculate(line)
		testing.expectf(
			t,
			r.ok && r.text == "0.0000000000000000000000000000000000000000000000000000000",
			"%s produced %s",
			line,
			r.text,
		)
	}
}

@(test)
errors_and_limits :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for line in ([]string{"1e10001", "2^1000000", "1e-1000000", "inv([[1,2],[2,4]])", "det([[1,2]])", "det([[1],[1,2]])", "get([],1)", "N(1/0,10)", "N(pi,1001)", "quad(1/x,x,-1,1,8)", "groebner([sin(x)],[x])", "1/", "1 + (2*", strings.repeat("(", 200)}) {
		r := cas.calculate(line)
		testing.expectf(t, !r.ok, "expected failure for %s but got %s", line, r.text)
	}
	s: cas.Session
	defer cas.reset(&s)
	_ = cas.execute(&s, "x:=17")
	_ = cas.execute(&s, "x:=1+")
	testing.expect_value(t, cas.execute(&s, "x").text, "17")
	_ = cas.execute(&s, "f(t):=f(t+1)")
	testing.expect(t, !cas.execute(&s, "f(0)").ok)
	testing.expect_value(t, cas.execute(&s, "x").text, "17")
}

@(test)
parser_stress :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	alphabet := "abcdefghxyz_-+^()[]= 0,1*/2.!"
	for i in 0 ..< 5000 {
		mem_reset(&h)
		buf: [32]byte
		for &c in buf { c = alphabet[random(&h) % u64(len(alphabet))] }
		result := cas.calculate(string(buf[:1 + i % len(buf)]))
		testing.expect(t, result.ok || result.text != "")
	}
}

@(test)
edge_regressions :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"infinity-infinity", "undefined"},
			{"0*infinity", "undefined"},
			{"1/infinity", "0"},
			{"(-infinity)^2", "infinity"},
			{"exp(-infinity)", "0"},
			{"exp(i*pi)", "-1"},
			{"limit(x/abs(x),x,0,right)", "1"},
			{"limit((1+x)^(1/x),x,0)", "e"},
			{"simplify(diff(integrate(sin(x)^2,x),x)-sin(x)^2)", "0"},
			{"N(1/3,5)", "0.33333"},
			{"ans*3", "99999/100000"},
			{"hex(-255)", "-0xff"},
			{"ans", "-255"},
			{"ball(-1/3,3)", "[-0.334, -0.333]"},
			{"ans", "[-167/500, -333/1000]"},
		},
	)
}

@(test)
real_root_regressions :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"solve(sqrt(x+1)=x-1,x)", "[3]"},
			{"solve(sqrt(x+6)=x,x)", "[3]"},
			{"solve(2sqrt(3x+1)-4=0,x)", "[1]"},
			{"root_count(product(x-k,k,1,20),x,0,21)", "20"},
			{"nroots(x^5-x-1,x,50)", "[1.16730397826141868425604589985484218072056037152549]"},
			{"nroots(20x-1,x,1)", "[0.1]"},
			{"nroots(20x+1,x,1)", "[-0.1]"},
			{"get(ans,1)*10", "-1"},
			{"nroots(x^2+1,x,20)", "[]"},
			{"nroots((x-2)^3*(x+3)*(x^2-2),x,5)", "[-3.00000, -1.41421, 1.41421, 2.00000]"},
		},
	)
}
