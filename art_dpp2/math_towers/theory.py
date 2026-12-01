"""Constants of  I_k = C - a k^(-3/2) + b k^(-2) + ...   for I_k = int_0^inf dx / h_2k(x)."""
import numpy as np, math
from scipy.integrate import quad
from scipy.optimize import brentq
E = math.e
# --- the limit C = int_0^{e^(1/e)} dx / L(x)
#  (i) e^-e <= x <= e^(1/e): x = u^(1/u), L = u, u in [1/e, e]
mid = quad(lambda u: (1/u)*u**(1/u)*(1-math.log(u))/u**2, 1/E, E, epsabs=1e-14, epsrel=1e-14)[0]
#  (ii) 0 < x < e^-e: the 2-cycle u < 1/e < v, u ln u = v ln v, ln x = ln(v)/u; L = v.  integrate over v in (1/e, 1)
def x_of_v(v):
    c = v*math.log(v)
    u = brentq(lambda t: t*math.log(t)-c, 1e-300, 1/E, xtol=1e-300, rtol=1e-15)
    return math.exp(math.log(v)/u)
# int dx / v = [x/v] + int x / v^2 dv   over v from 1/e (x = e^-e) to 1 (x = 0)   (integration by parts; x(v) is decreasing)
low = (math.exp(-E)*E - 0.0) - quad(lambda v: x_of_v(v)/v**2, 1/E, 1, epsabs=1e-14, epsrel=1e-13, limit=400)[0]
C = mid+low
print("C = %.12f   (west of e^-e: %.12f, middle: %.12f)" % (C, low, mid))
# --- a: the horn.  g = f o f at x0 = e^-e, u* = 1/e:  g(u*+eps) = u* + (1+mu) eps - c eps^3,  c = e^2/6,  mu = -e^(e-1) (x - x0)
J1 = quad(lambda s: math.sqrt(s)*(1/math.sqrt(-math.expm1(-2*s))-1), 0, 80, limit=400, epsabs=1e-14)[0]
J2 = quad(lambda s: math.sqrt(s/math.expm1(2*s)), 0, 80, limit=400, epsabs=1e-14)[0]
a = math.sqrt(6)*math.exp(2-E)*(J1+J2)
# series check: J = Gamma(3/2) [ sum_{j>=1} c_j (2j)^-3/2 + sum_{j>=0} c_j (2j+1)^-3/2 ],  c_j = binom(2j,j)/4^j
bE = math.pi**2*math.exp(1/E-2)/2
bW = 3*math.pi**2*math.exp(2-E)/8
print("J1+J2 = %.12f   a = %.10f   3a/2 = %.10f" % (J1+J2, a, 1.5*a))
print("b_east = pi^2 e^(1/e-2)/2 = %.10f   b_west = 3 pi^2 e^(2-e)/8 = %.10f   b = %.10f" % (bE, bW, bE+bW))
print("loss/gain ~ %.6f k^-1/2" % (2*bE/(1.5*a)))
import json; json.dump(dict(C=C, a=a, bE=bE, bW=bW, J=J1+J2), open('constants.json', 'w'))
