package tests
import "../src/cas"
import "core:fmt"
import "core:strings"
import "core:testing"

@(test)
risch_decisions :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"risch(exp(x^2),x)", "non_elementary(exp(x^2), x)"},
			{"risch(exp(x)/x,x)", "non_elementary(exp(x) / x, x)"},
			{"risch(1/ln(x),x)", "non_elementary(1 / ln(x), x)"},
			{"risch(exp(1/x),x)", "non_elementary(exp(1 / x), x)"},
			{"risch(exp(exp(x)),x)", "non_elementary(exp(exp(x)), x)"},
			{"risch(ln(x+1)/x,x)", "non_elementary(ln(x + 1) / x, x)"},
			{"risch(x^x,x)", "non_elementary(x^x, x)"},
			{"risch(sin(x)/x,x)", "risch(sin(x) / x, x)"},
			{"integrate(1/(1+exp(x)),x)", "x - ln(exp(x) + 1)"},
			{"integrate((1+2*x^2)*exp(x^2),x)", "x * exp(x^2)"},
			{"risch((x-1)*exp(x)/x^2,x)", "exp(x) / x"},
			{"risch(exp(-x)/(1+exp(-2*x)),x)", "atan(exp(x))"},
			{"risch(exp(x/2)/(1+exp(x)),x)", "2 * atan(exp(x / 2))"},
			{"risch(exp(x+exp(x)),x)", "exp(exp(x))"},
			{"risch(ln(x)^3/x,x)", "ln(x)^4 / 4"},
			{"risch(1/(x*ln(x)*ln(ln(x))),x)", "ln(abs(ln(ln(x))))"},
			{"risch((exp(x)+1)/(exp(x)+x),x)", "ln(abs(x + exp(x)))"},
			{"risch((exp(x)+1)/(exp(x)+x)^2,x)", "-1 / (x + exp(x))"},
			{"risch(diff(x^2/(x+ln(x))^4,x),x)", "x^2 / (x + ln(x))^4"},
			{"integrate(sqrt(x^2+1),x)", "(x * sqrt(x^2 + 1) + asinh(x)) / 2"},
			{"integrate(1/sqrt(1-x^2),x)", "asin(x)"},
			{"integrate(exp(sqrt(x))/sqrt(x),x)", "2 * exp(sqrt(x))"},
			{"integrate(1/(x+sqrt(x)),x)", "2 * ln(abs(sqrt(x) + 1))"},
		},
	)
}

@(test)
algebraic_residues :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for f in ([]string{"1/(x^3+x+1)", "1/(x^4+1)^2", "(2x+1)/(x^3+x^2+1)^2", "1/(x^5+x+3)", "1/(x^6+x+1)", "(x^2+x+2)/(x^3-2)^3"}) {
		mem_reset(&h)
		v := cas.calculate(fmt.aprintf("risch(%s,x)", f))
		testing.expectf(t, v.ok && strings.contains(v.text, "logsum("), "%s gave %s", f, v.text)
		d := cas.calculate(fmt.aprintf("cancel(diff(%s,x)-(%s),x)", v.text, f))
		testing.expectf(t, d.ok && d.text == "0", "residual for %s gave %s", f, d.text)
	}
}

@(test)
risch_roundtrips :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for f in ([]string{"ln(x)^2", "ln(x)^2/x", "exp(x)/(exp(x)^4+1)", "exp(x)/(exp(x)+1)^2", "x*exp(x)/(exp(x)+1)^2", "(x-1)*exp(x)/x^2", "(1+ln(x))*x^x", "1/((1+x)*sqrt(1-x^2))", "exp(sqrt(x))/sqrt(x)", "x^2/sqrt(1+x^2)", "1/(1+x^(1/3))", "ln(x)*ln(x+1)/x+ln(x)^2/(2*(x+1))", "ln(ln(x))/x", "ln(x^2+1)", "exp(1/x)/x^2"}) {
		mem_reset(&h)
		primitive := cas.calculate(fmt.aprintf("risch(%s,x)", f))
		if !primitive.ok ||
		   strings.contains(primitive.text, "risch(") ||
		   strings.contains(primitive.text, "non_elementary") {
			testing.expectf(t, false, "No primitive found for %s, got %s", f, primitive.text)
			continue
		}
		points := []string{"1/3", "2/3", "3/4", "4/5", "5/6"}
		if f == "ln(ln(x))/x" { points = []string{"2", "3", "4", "5", "6"} }
		for point in points {
			line := fmt.aprintf("N(subs(diff(%s,x)-(%s),x,%s),40)", primitive.text, f, point)
			v := cas.calculate(line)
			testing.expectf(
				t,
				v.ok && v.text == "0.0000000000000000000000000000000000000000",
				"%s gave %s",
				line,
				v.text,
			)
		}
	}
}

@(test)
generated_tower_primitives :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for primitive in ([]string{"(x+1)/(x+exp(x))^2", "1/(x+ln(x))", "ln(x)^3*(x+1)", "exp(x^2)/(x^2+1)", "exp(exp(x))/(1+exp(x))", "exp(x)/(x+ln(x))", "ln(x)*ln(x+1)", "ln(x)*ln(x+1)*ln(x+2)", "exp(1/x)/(1+x^3)", "ln(x+1)/ln(x)"}) {
		mem_reset(&h)
		v := cas.calculate(fmt.aprintf("risch(diff(%s,x),x)", primitive))
		testing.expectf(
			t,
			v.ok && !strings.contains(v.text, "risch(") && !strings.contains(v.text, "non_elementary"),
			"failed to integrate derivative of %s: %s",
			primitive,
			v.text,
		)
	}
}

@(test)
risch_real_branches :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"integrate(1/sqrt(1-x^2),x,-1,1)", "pi"},
			{"integrate(sqrt(1-x^2),x,-1,1)", "pi / 2"},
			{"integrate(1/sqrt(x^2-1),x,-1,1)", "integrate(1 / sqrt(x^2 - 1), x, -1, 1)"},
			{"N(integrate(sqrt(1+x^2),x,0,1),20)", "1.14779357469631903702"},
			{"risch(1/(2+2*cos(x)),x)", "tan(x / 2) / 2"},
			{"integrate(1/(1+sin(x)),x)", "-2 / (tan(x / 2) + 1)"},
			{"simplify(diff(integrate(1/(1+exp(x)),x),x)-1/(1+exp(x)))", "0"},
			{"simplify(diff(integrate(sqrt(x^2+1),x),x)-sqrt(x^2+1))", "0"},
		},
	)
}

@(test)
random_risch_equations :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for i in 0 ..< 90 {
		mem_reset(&h)
		p, q := random(&h) % 19 + 1, random(&h) % 13 + 1
		line := fmt.aprintf("risch(diff((x^%d+%d)*exp(x^2)/(x+%d)^%d,x),x)", i % 4 + 1, p, q, i % 3 + 1)
		result := cas.calculate(line)
		testing.expectf(
			t,
			result.ok &&
			!strings.contains(result.text, "risch(") &&
			!strings.contains(result.text, "non_elementary"),
			"%s returned %s",
			line,
			result.text,
		)
	}
}
