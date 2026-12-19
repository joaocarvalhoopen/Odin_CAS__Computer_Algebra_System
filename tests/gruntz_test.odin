package tests

import "../src/cas"
import "core:fmt"
import "core:testing"

@(test)
gruntz_limits :: proc(t: ^testing.T) {
	check(
		t,
		{
			{"gruntz(exp(x+exp(-x))-exp(x),x,infinity)", "1"},
			{"limit((exp(x+exp(-x))-exp(x)-1)*exp(x),x,infinity)", "1/2"},
			{"limit(exp(exp(x+exp(-x)))/exp(exp(x)),x,infinity)", "e"},
			{"limit(exp(exp(x))*(exp(exp(-exp(x)))-1),x,infinity)", "1"},
			{"limit((exp(x)-1-x-x^2/2)/x^3,x,0)", "1/6"},
			{"limit(ln(ln(x+1))/ln(ln(x)),x,infinity)", "1"},
			{"limit(((1+1/x)^x-e)*x,x,infinity)", "-e / 2"},
			{"limit((x+1)^(x+1)/x^x/x,x,infinity)", "e"},
			{"limit((x+ln(x))^x/x^x/x,x,infinity)", "1"},
			{"limit(sqrt(2*x^2+x)-sqrt(2)*x,x,infinity)", "sqrt(2) / 4"},
			{"limit(ln(x+sqrt(x^2+1))-ln(x),x,infinity)", "ln(2)"},
			{"limit(exp(x)-exp(x+exp(-x)),x,infinity)", "-1"},
			{"limit(exp(x)*(1-ln(1+exp(-x))*exp(x)),x,infinity)", "1/2"},
			{"limit(ln(x)/x^2,x,0,right)", "-infinity"},
			{"limit(x*ln(x),x,0,right)", "0"},
			{"limit(1/(1+exp(1/x)),x,0,left)", "1"},
			{"limit(1/(1+exp(1/x)),x,0,right)", "0"},
			{"limit(1/(1+exp(1/x)),x,0)", "undefined"},
			{"limit((1+x+x^2)^(1/x),x,0)", "e"},
			{"limit(exp(x^2)/exp(x),x,infinity)", "infinity"},
			{"limit(exp(-x^2+x),x,infinity)", "0"},
			{"limit(ln(exp(x)+x)-x,x,infinity)", "0"},
			{"limit((2^x+3^x)/3^x,x,infinity)", "1"},
			{"limit(x^(ln(x))/exp(ln(x)^2),x,infinity)", "1"},
			{"limit(sqrt(x^2+3*x)+x,x,-infinity)", "-3/2"},
			{"limit((exp(x)-1)/(exp(2*x)-1),x,0)", "1/2"},
			{"limit(x*(x^(1/x)-1)/ln(x),x,infinity)", "1"},
			{"limit(ln(x)/ln(ln(x)),x,infinity)", "infinity"},
			{"limit(exp(-x)*x^10000,x,infinity)", "0"},
			{"limit(exp(x)/(exp(x)+1),x,-infinity)", "0"},
			{"limit(x^x,x,0,right)", "1"},
			{"limit((sin(x)-x)/x^3,x,0)", "-1/6"},
		},
	)
}

@(test)
gruntz_cancellation :: proc(t: ^testing.T) {
	h: Harness
	context.allocator = begin(&h)
	defer finish(t, &h)
	for _ in 0 ..< 90 {
		mem_reset(&h)
		a, b := random(&h) % 17 + 1, int(random(&h) % 101) - 50
		line := fmt.aprintf("limit(exp(%d*x+%d*exp(-%d*x))-exp(%d*x),x,infinity)", a, b, a, a)
		v := cas.calculate(line)
		testing.expectf(t, v.ok && v.text == fmt.aprintf("%d", b), "%s gave %s", line, v.text)
	}
}
