"""Reproduce arithmetic and selected stress tests for the paper.

Usage: python verify.py    (Python 3.11+, standard library only)
The exact checks use fractions. Quadratures and finite grids are diagnostics.
They do not replace the proofs in the paper.
"""
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as Q
from math import comb, cos, exp, factorial, fsum, lgamma, log, pi, sin, sqrt


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)



S0 = Q(6831, 10000)
T0 = (1+S0)/(2*S0)
X_MAX = Q(47, 100)
ETA = 1-T0/2


def alpha(x):
    return Q(1, 3)+Q(71, 945)*x+x*x*Q(1, 35)


def delta(s):
    return (1-(1-s)**8*(1+8*s))/34560


def numerical_constants():
    """Strict comparisons using the fifth Taylor polynomial and 270th powers."""
    check(T0 == Q(16831, 13662), "parameter t0")
    for s, target in [(S0, Q("0.86328840")), (Q(1, 3), 1/Q("1.17741089"))]:
        x = s*s
        t = (1+s)/(2*s)
        check(0 < x <= X_MAX and s == 1/(2*t-1), "range of the strong estimate")
        if s == S0:
            A = (3*s-1)/(s*(1+s))
            check(A == (2-t)*(2-1/t), "geometric factor for volume")
        else:
            A = Q(3, 4)
            check(t == 2 and A == 1-1/(2*t), "geometric factor for illumination")
        z = Q(7, 270)*x+Q(1, 280)*x*x-delta(s)
        L5 = sum((-z)**i/factorial(i) for i in range(6))
        check(0 < z < 1 and 0 < L5 < 1, "alternating exponential series")
        check(A**135*(1-x)**38*L5**270 > target**270, "strict 270th-power inequality")
    print("Volume and illumination: PASS (exact 270th-power inequalities)")
    with localcontext() as ctx:
        ctx.prec = 50
        for s in (Dec("0.6831"), Dec(1)/3):
            x = s*s
            factor = (Dec(19)/135*(1-x).ln()-Dec(7)*x/270-x*x/280+delta(s)).exp()
            polar = factor/(1+s).sqrt()
            if s == Dec("0.6831"):
                print(f"Radius lower expression at s=6831/10000: {polar*((3*s-1)/s).sqrt():.15f}")
            else:
                print(f"Polar lower expression at t=2: {polar:.15f}")
                print(f"Illumination upper base: {1/polar:.15f}")
        print(f"General volume factor at R=2: {(1-Dec(2).sqrt()/4).sqrt():.15f}")
        print(f"Sharper volume factor at R=2: {(Dec(37817)/54648).sqrt():.15f}")
        t = Dec("1.242")
        s = 1/(2*t-1)
        older = ((Dec("0.67711")*(1-s*s).ln()-Dec("0.03")*s*s)/4).exp()
        print(f"Eriksson (21) at t=1.242: {((2-t)*(2-1/t)).sqrt()*older:.15f}")


class Poly(tuple):
    """Polynomials over the rationals, ordered by increasing degree."""
    def __new__(cls, coefficients):
        if isinstance(coefficients, (int, Q)):
            coefficients = (coefficients,)
        a = list(map(Q, coefficients))
        while len(a) > 1 and not a[-1]:
            a.pop()
        return tuple.__new__(cls, a or [Q(0)])

    def __add__(self, other):
        other = Poly(other)
        a = [Q(0)]*max(len(self), len(other))
        for coeffs in (self, other):
            for j, c in enumerate(coeffs):
                a[j] += c
        return Poly(a)

    __radd__ = __add__

    def __neg__(self):
        return Poly(-c for c in self)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        other = Poly(other)
        a = [Q(0)]*(len(self)+len(other)-1)
        for j, c in enumerate(self):
            for k, d in enumerate(other):
                a[j+k] += c*d
        return Poly(a)

    __rmul__ = __mul__

    def __pow__(self, n):
        result = Poly(1)
        for _ in range(n):
            result = result*self
        return result


def moment(i):
    """Moment of Y with density (3/2)*sqrt(1-y) on (0,1)."""
    a = Q(1)
    for j in range(1, i+1):
        a *= Q(2*j, 2*j+3)
    return a


def scalar_check():
    """Lemmas 9.4 and 9.5 and the integrated estimate of Proposition 9.2."""
    x = Poly([0, 1])
    a = alpha(x)
    check(alpha(X_MAX) < Q(3, 8), "trial value in the monotonicity interval")
    check(moment(2) == Q(8, 35) and 1+2*moment(2) < Q(3, 2), "chord bound")
    check(X_MAX*(2*Q(3, 8)+2)*(1+2*moment(2)) < Q(33, 16) < Q(45, 16),
          "derivative comparison")
    check(X_MAX < Q(7, 10)**2 and Q(17, 3) < sum(Q(2**i, factorial(i)) for i in range(4)),
          "concavity range")
    U = []
    for m in range(3):
        # Positive coefficients in denominator minus numerator of c[j+1,m]/c[j,m].
        j = x
        gap = ((4*j+4)*(4*j+2*m+5)*(4*j+2*m+7)
               -(4*j+5)*(4*j+2*m+2)*(4*j+2*m+4))
        check(min(gap) > 0, "decreasing coefficients for all integer j >= 0")
        ratio, c = Q(1), []
        for k in range(5):
            c.append(ratio*moment(2*k+m))
            ratio *= Q(4*k+5, 4*k+4)
        tail = c[4]*x**4 if m != 1 else Poly(0)
        U.append((1-x)*Poly(c[:4])+tail)
    inner = U[0]-Q(1, 2)*a*x*U[1]+Q(1, 8)*a*a*x*x*U[2]
    p = Q(9, 4)*(1-x)*(1-a)**2-(1-a*a*x)*(1-a*x)*inner
    check(len(p) == 19 and p[:3] == (0, 0, Q(3, 10780)), "degree and first terms")
    check(1000*p[3] > 32 and 1000*p[4] > -51 and 1000*p[5] > -27, "degrees 3 to 5")
    check(min(p[6:10]) > 0 and min(p[10:]) > -Q(1, 10000), "degrees 6 to 18")
    t = X_MAX
    check(32-51*t-27*t*t-t**7/(10*(1-t)) > 0, "uniform positive lower bound")
    # A second sign test in the Bernstein basis on [0,1/2].
    n = len(p)-1
    bernstein = [sum(p[j]*Q(comb(k, j), 2**j*comb(n, j)) for j in range(k+1))
                 for k in range(n+1)]
    check(bernstein[:2] == [0, 0] and min(bernstein[2:]) > 0, "Bernstein coefficients")
    check(1-a == 4*(Q(19, 135)+(1-x)*(Q(7, 270)+x*Q(1, 140))),
          "derivative of the integrated bound")
    check(Q(19, 135)+Q(7, 270)-Q(1, 960) == Q(53, 320), "quadratic coefficient at zero")
    check(2*(Q(1, 4)-Q(53, 320)) == Q(27, 160), "variance from the full transform")
    coeff = ((1-x)**8*(1+8*x))
    check(tuple((j+1)*(-coeff[j+1]) for j in range(len(coeff)-1)) == 72*x*(1-x)**7,
          "derivative of the correction")
    check(Q(8, 35)*(3*Q(408, 577)-2)/2 > Q(1, 75) and 2*408**2 < 577**2,
          "uniform lower bound for eta")
    print("Degree-18 polynomial: PASS (exact coefficients and Bernstein sign test)")
    print("Integrated exponent and quadratic coefficient: PASS (rational identities)")
    for j in range(1, 415):
        w = Q(1000+j, 1000)
        y, b = 2-w*w, (1+w)/(2+w)
        check(2*b*b+y*(1-b)**2 == 1, "rotation quadratic")
        check((1/(w-1)+2/(w+2))/(6*w) == b/(2*(1-y)), "log F derivative")
    print("Rotation root and logarithmic derivative: PASS (414 rational tests)")


def latitude_check():
    """The orthant has support -min x_i at positive x, even though S=0."""
    for n in range(1, 40):
        for x in (list(range(1, n+1)), [1]*n):
            support = -min(x)
            check(support < 0 and n*support**2 <= sum(a*a for a in x),
                  "support at zero projection")
    count = 0
    for c in (Q(1, 4), Q(1, 2), Q(99, 100)):
        for j in (2, 5, 9, 99):
            a1sq, a0sq = c*Q(j, j+1), c*Q(j-1, j+1)
            step = (a1sq-a0sq)/(2*c)
            for i in range(0, 101):
                z = (1-a1sq/c)*i/100
                w = (z//step+1)*step
                check(0 < w < 1-a0sq/c and a0sq/(1-w) <= a1sq/(1-z),
                      "upward mesh including zero")
                t = 1+c*w/(1-c)
                check(1-(1-c)*t == c*(1-w) and 1-1/t == c*w/(1-c+c*w),
                      "mesh to polynomial")
                count += 1
    print(f"Orthant support at zero and upward mesh: PASS ({count} rational mesh tests)")


def endpoint_check():
    """Check the column-wise endpoint centering and energy identities."""
    count = 0
    for s in (Q(1, 200), Q(1, 3), S0):
        l, u = 1/(1+s), 1/(1-s)
        for theta in (Q(0), Q(1, 15), Q(1, 2), Q(7, 9), Q(1)):
            a = (1-theta)*l+theta*u
            for v in (Q(1, 10000), Q(1, 7), Q(1), Q(80), Q(1000)):
                m = (a*v+l*u)/(v+l+u-a)
                d = (a-l)*(u-a)/(v+l+u-a)
                w0, w1 = (l-m)/(v+l), (u-m)/(v+u)
                check(d == a-m, "mean shift")
                check((1-theta)*w0+theta*w1 == 0, "weighted centering")
                check((1-theta)*(v+l)*w0*w0+theta*(v+u)*w1*w1 == d,
                      "energy after multiplying by r")
                check(1/((1-theta)/(v+l)+theta/(v+u))-v == m, "noise derivative")
                count += 1
    print(f"Spectral endpoints: PASS ({count} rational tests)")


def finite_check():
    """Lemma 7.2 and the location of the maximizing parameter."""
    def primitive(v):
        return 1/(4*(1+v)**4)-1/(3*(1+v)**3)

    check(Q(3, 4)**2 > Q(1, 2), "1-1/sqrt(2) > 1/4")
    check(Q(9, 13)*Q(4, 25) > Q(2, 25), "B decreases on [1/4,2/5]")
    u = Q(2, 5)
    margin = Q(9, 13)*(primitive(Q(1))-primitive(u))-1/(25*(1+u)**2)
    check(margin == Q(1217, 1997632) > 0, "uniform finite-dimensional margin")
    check(2/(1+Q(4, 27))**2 > Q(3, 2), "weighted Jensen constant")
    check(Q(81, 512) < Q(1, 6), "maximum alpha in Lemma 7.2")
    check(ETA == Q(10493, 27324) < u, "location parameter")
    check((1+ETA)/2 == Q(37817, 54648), "squared volume factor")
    s = S0
    check(1/(4-2*T0) == s/(3*s-1), "derivative of the geometric factor")
    dlog = s*s/(1+s)+s**3*(1-alpha(s*s))/(1-s*s)-s/(3*s-1)
    check(dlog < -Q(1, 50000), "location of the maximizer")
    for u in (Q(0), Q(1, 7), Q(1, 3), ETA, Q(1, 2), Q(1)):
        for v in (Q(0), Q(1, 10), Q(1), Q(9, 4), Q(90)):
            diff = 1/(1+u)**2+(1-u)*(v-1)/(1+u)**3-v/(1+u*v)**2
            gap = u*(v-1)**2*(2+u*(1-u)*v)/((1+u)**3*(1+u*v)**2)
            check(diff == gap, "exact tangent gap")
    print(f"Finite comparison: PASS, B(2/5) = {margin}")
    print(f"Upper bound on the logarithmic derivative at t0: {float(dlog):.12f}")


def matrix_check():
    """Off-diagonal endpoint laws, with two noncommuting realizations of D."""
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def act(A, x):
        return tuple(dot(row, x) for row in A)

    count = 0
    for s in (Q(1, 200), Q(1, 3), S0):
        l, u = 1/(1+s), 1/(1-s)
        for a, b in ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13))):
            sigma = [l+(u-l)*a*a, l+(u-l)*b*b]
            off = a*b*(u-l)
            law = [((sigma[0], sign*off), (sign*off, sigma[1])) for sign in (1, -1)]
            check(act(law[0], law[1][0]) != act(law[1], law[0][0]), "noncommuting D")
            for r in (Q(1, 100), Q(3, 7), Q(9, 10)):
                for i, v in enumerate((Q(2, 3), Q(11, 5))):
                    Q_i = r*v
                    m = (sigma[i]*v+l*u)/(v+l+u-sigma[i])
                    accum = [Q(0), Q(0)]
                    energy = Q(0)
                    for D in law:
                        h = (D[i][0]-m*(i == 0), D[i][1]-m*(i == 1))
                        A = Q_i+r*D[0][0]
                        B = r*D[0][1]
                        E = Q_i+r*D[1][1]
                        den = A*E-B*B
                        w = ((E*h[0]-B*h[1])/den, (A*h[1]-B*h[0])/den)
                        accum = [accum[j]+w[j]/2 for j in (0, 1)]
                        energy += (Q_i*dot(w, w)+r*dot(w, act(D, w)))/2
                    check(accum == [0, 0], "matrix centering")
                    check(energy == (sigma[i]-m)/r, "matrix energy")
                    count += 1
    print(f"Off-diagonal spectral laws: PASS ({count} exact tests)")


def gamma_checks():
    """Integrate in the centered coordinate z=sqrt(n)*(v-1)."""
    max_deviation = 0.0
    min_margin = 1.0
    for n in (1, 2, 3, 5, 10, 30, 150, 1000):
        a = -min(13.0, sqrt(n))
        b = 46.0 if n < 8 else 25.0
        intervals = 32768
        h = (b-a)/intervals
        base = []
        for i in range(intervals+1):
            z = a+i*h
            v = 1+z/sqrt(n)
            coeff = 1 if i in (0, intervals) else (4 if i % 2 else 2)
            val = exp(n*(1-v)) if n == 1 else (
                exp((n-1)*log(v)+n*(1-v)) if v > 0 else 0.0)
            base.append((z*z, coeff*val))
        C1 = exp(lgamma(1+n/2)+(n/2)*(1+log(2/n)))
        last = 0.0
        for u in (0, .05, .1, .2, 1-1/sqrt(2), .4, .6, .75, .9, 1):
            mass = fsum(v*exp(-u*z2/2) for z2, v in base)
            moment = fsum(z2*v*exp(-u*z2/2) for z2, v in base)/mass
            scaled = sqrt(1+u)*mass*sqrt(n)*h/3
            check(scaled >= last-5e-9, "monotonicity of scaled integral")
            check(moment <= 1/(1+u)+5e-9, "variance estimate")
            last = scaled
            if u == 1:
                max_deviation = max(max_deviation, abs(scaled/(sqrt(2)*C1)-1))
            if u == 1-1/sqrt(2):
                min_margin = min(min_margin, C1*sqrt(1+u)/scaled-sqrt(1-sqrt(2)/4))
    check(max_deviation < 5e-9 and min_margin > 0, "finite comparison")
    print(f"Gamma integral: PASS (80 cases), max endpoint relative error {max_deviation:.2g}")
    print(f"Smallest margin for the general bound at R=2 on tested dimensions: {min_margin:.6g}")


def rotation_check(s):
    """Test a nonseparable odd perturbation with noncommuting Hessians.

    H(z) = .4*sin(z_1)+.6*sin((z_1+z_2)/sqrt(2)).
    Integrate after changing variables x=z+s grad H(z). Each sine term
    factors across independent copies in the rotation integral.
    """
    step, edge = .125, 80
    total = h_mean = trace = norm2 = 0.0
    hist = ({}, {})
    for i in range(-edge, edge+1):
        z1 = step*i
        a = .4*sin(z1)
        for j in range(-edge, edge+1):
            z2 = step*j
            z3 = (z1+z2)/sqrt(2)
            b = .6*sin(z3)
            # Hessian of q+sH in the score variable.
            p = 1-s*a-s*b/2
            r = -s*b/2
            q = 1-s*b/2
            det = p*q-r*r
            check(p > 0 and det > 0, "positive Hessian")
            potential = ((z1*z1+z2*z2)/2+
                         s*(.4*z1*cos(z1)+.6*z3*cos(z3)-a-b))
            mass = det*exp(-potential)*step**2
            total += mass
            h_mean += mass*(a+b)
            trace += mass*(p+q)/det
            norm2 += mass*(z1*z1+z2*z2)
            # Project D=(I+sH'')^{-1} on each unit frequency vector.
            for k, idx, component in [(0, i, q/det), (1, i+j, (p+q-2*r)/(2*det))]:
                entry = hist[k].setdefault(idx, [0.0, 0.0])
                entry[0] += mass
                entry[1] += mass*component
    h_mean, trace, norm2 = h_mean/total, trace/total, norm2/total
    check(abs(trace-norm2) < 1e-10, "score integration by parts")

    def moments(index, frequency):
        scale = step if index == 0 else step/sqrt(2)
        sn = cs = ds = dc = 0.0
        for i, (weight, weighted_d) in hist[index].items():
            y = i*scale*frequency
            sn += weight*sin(y)
            cs += weight*cos(y)
            ds += weighted_d*sin(y)
            dc += weighted_d*cos(y)
        return (sn/total, cs/total, ds/total, dc/total)

    def angular(x):
        c, t = cos(x), sin(x)
        result = 0.0
        for k, coefficient in enumerate((.4, .6)):
            sc, cc, dsc, dcc = moments(k, c)
            st, ct, dst, dct = moments(k, t)
            result -= coefficient*(dsc*ct-dcc*st-sc*dct+cc*dst)
        return result*c*t

    count = 512
    h = (pi/2)/count
    angle = fsum((1 if i in (0, count) else (4 if i % 2 else 2))*angular(i*h)
                 for i in range(count+1))*h/3
    check(abs(angle-2*h_mean) < 1e-9, "rotation of noncommuting Hessians")
    T = -(1-s*s)*h_mean/s
    u = (1-(1-s*s)*trace/2)/s
    check(2*T*T+u*u <= 1+1e-10, "ellipse")
    w = sqrt(2-s*s)
    F = ((w-1)*(w+2)**2/(2+2*sqrt(2)))**(1/6)
    if s*s <= .47:
        F = (1-s*s)**(19/135)*exp(-7*s*s/270-s**4/280+delta(s))
    check(sqrt(total/(2*pi)) >= F-1e-10, "odd integral estimate")
    print(f"Coupled rotation s={s:.6f}: PASS, discrepancy {abs(angle-2*h_mean):.2g}")


def hessian_check():
    """Integer contractions, using all ordered indices; no cone data."""
    from itertools import combinations_with_replacement, product
    from random import Random
    random = Random(937)
    for k in range(1, 6):
        I = range(k)
        def tensor(n):
            values = {c: random.randrange(-3, 5) for c in combinations_with_replacement(I, n)}
            return {c: values[tuple(sorted(c))] for c in product(I, repeat=n)}
        C, T, H, F = (tensor(n) for n in range(2, 6))
        S = {(i, j): sum(T[a, i, b]*T[b, j, a] for a, b in product(I, repeat=2))
             for i, j in product(I, repeat=2)}
        a = sum(v*v for v in S.values())
        def U(a1, b, i, j):
            return sum(T[a1, b, h]*T[i, j, h] for h in I)
        u2 = v2 = w2 = uv = uw = vw = r2 = r02 = pairing = 0
        second = third = 0
        for h, b, i, j in product(I, repeat=4):
            u, v, w = U(h, b, i, j), U(h, i, b, j), U(h, j, b, i)
            u2 += u*u
            v2 += v*v
            w2 += w*w
            uv += u*v
            uw += u*w
            vw += v*w
            r, r0 = v+w-u, u+v+w  # r0 scaled by 3
            r2 += 2*r*r
            r02 += 2*r0*r0
            pairing += 2*r*sum(T[h, d, i]*T[d, b, j] for d in I)
            second += (3*r-r0)*sum(C[d, h]*H[d, b, i, j] for d in I)
            third += (3*r-r0)*sum(T[d, h, l]*F[d, b, i, j, l] for d, l in product(I, repeat=2))
        check(u2 == v2 == w2 == a and uv == uw == vw, "contractions of pairs")
        check(pairing == 2*a and r2 == 6*a-4*uv and r02 == 3*(2*a+4*uv),
              "Wick inner products of the three pairings")
        check(second == third == 0, "symmetrization in the two error terms")
    z = Poly([0, 1])
    g = 1-z*Q(1, 4)
    r = Q(32, 25)
    residual = g*(z*z-2*(z-Q(4, 5)))-r*(1-z)-z**3*g*g*Q(1, r)
    cert = (z-Q(4, 5))**2*((1-z)*Q(1, 2)+Q(5, 16)*z*z-Q(25, 512)*z**3)
    check(residual == cert and Q(5, 16)>Q(25, 512), "weighted column estimate")
    check(Q(1, 2)-Q(4, 15)-Q(1, 25) == Q(29, 150), "self-dual constant")
    check(Q(1, 3)-Q(1, 5) == Q(2, 15), "odd chaos tail")
    for n in range(1, 101):
        # Rational parametrization of the quadratic root at equality.
        h = Q(n, 250)
        b = h*h+2*h
        d = 2*h
        check(b-d == d*d/4 and b/4-d/12 > b/6, "strict improvement for nonzero a")
    print("Hessian contractions: PASS (integer tensors in dimensions 1 to 5)")
    print("Intrinsic-volume variance constants: PASS (exact arithmetic)")


def intrinsic_checks():
    """Exact tests for radial estimates, changes of basis and mixed volumes."""
    from itertools import product
    for j, m in product(range(1, 21), range(71)):
        z, a = Q(j, 50), Q(m, 50)
        Y = (a*a-1)/2
        err = -z*z/(2*(1+z))-z*Y/(1+z)+4*z*Y*Y
        if a:
            check(1+err+z*a >= 0 and (1+err+z*a)**2 >= (1+z)**2-(1-2*Y)*z*z,
                  "upper bound for the radius before taking logarithms")
        else:
            check(err >= z, "zero projection")
    check(Q(1, 4)-Q(29, 300) == Q(23, 150) and 1-2*Q(23, 150) == Q(52, 75),
          "variance and central factors")
    print("Radial estimate: PASS (1420 rational tests including zero projection)")

    # The smooth support function 1+h*u_1^3, h=1/4, has tangent
    # curvature radii 1+h*(6u-8u^3) and 1-2h*u^3 (multiplicity n-2).
    # Both perturbations have absolute value at most 1/2.
    h = Q(1, 4)
    for n in [3, 7, 12, 31]:
        def m(i):
            if i % 2:
                return Q(0)
            prod = Q(1)
            for t in range(i//2):
                prod *= Q(2*t+1, n+2*t)
            return prod
        # Integrate (1+z*h*u^3)(1+z*h*(6u-8u^3))(1-2z*h*u^3)^(n-2).
        C = [Q(0)]*(n+1)
        for i in range(n-1):
            a = comb(n-2, i)*(-2*h)**i
            C[i] += a*m(3*i)
            C[i+1] += a*h*(6*m(3*i+1)-7*m(3*i+3))
            C[i+2] += a*h*h*(6*m(3*i+4)-8*m(3*i+6))
        check(C[0] == 1 and all(v == 0 for v in C[1::2]), "even polynomial")
        c2 = n*h*h*((n-1)*m(6)-9*(m(4)-m(6)))/2
        check(C[2] == c2 == -6*h*h*Q(n-1, (n+2)*(n+4)), "spherical second variation")
        A = [sum(Q(comb(j, i), comb(n, i))*C[i] for i in range(j+1))
             for j in range(n+1)]
        check(A[0] == A[1] == 1 and C[2] == comb(n, 2)*(A[2]-1), "degree two")
        z = Poly([0, 1])
        check(sum(comb(n, j)*A[j]*z**j*(1-z)**(n-j) for j in range(n+1)) == Poly(C),
              "Bernstein inversion")
        # Substitute z=(t-1)/(t+1) to obtain the probabilities.
        p = sum(C[i]*(z-1)**i*(z+1)**(n-i) for i in range(n+1))*Q(1, 2**n)
        check(p == p[::-1] and sum(p) == 1 and min(p) > 0, "reflection probabilities")
        check(sum((2*j-n)**2*v for j, v in enumerate(p)) == n+2*C[2],
              "second moment for the reflected body")
        mixed = [p[i]*Q(2**n, comb(n, i)) for i in range(n+1)]
        check(all(mixed[i]**2 >= mixed[i-1]*mixed[i+1] for i in range(1, n)),
              "log concavity on the example")
    print("Sublinear degrees and reflected-body laws: PASS (4 exact smooth examples)")


def right_angle_checks():
    """Exact comparisons in Sections 12-14. The numerical line is diagnostic."""
    # Theorem 13.3. theta >= 1/sqrt(767) and pi < 22/7.
    v, d, c = Q(1,512), Q(1,3), Q(1,256)
    check((1-v)/(1-v+d*v)==Q(1533,1534), "Gaussian-pair angle")
    check(Q(111,4)**2>767, "square-root comparison")
    check((1-c)**3>Q(803,800)**3*(1-7/(22*Q(111,4)))**2, "right-angle gain")
    check(sum(Q(695,1000)**j/factorial(j) for j in range(8))>2, "logarithm bound")
    check(Q(59,50)**2>Q(139,100), "Gaussian tail parameter")
    check(Q(44,7)*(Q(59,50)+Q(1,1250))**2<9, "Gaussian tail prefactor")
    check(803**2500>11250*800**2500 and Q(803,800)**2>Q(1251,1250),
          "uniform finite-dimensional comparison")
    # Theorem 14.1. Bounds 3 < pi < 22/7 suffice.
    ml,mu=Q(3),Q(22,7)
    check(6/mu>Q(15,8) and 7>2*mu,"acute sign from n=7")
    check((2/ml<1 and 3<4 and 4/ml<Q(3,2) and 5<Q(16,3)),"acute signs n=3,...,6")
    check(3*(2/mu-1)+Q(6,5)>0 and Q(7,5)**2<2, "relative acute sign n=3")
    check(-4/ml+Q(3,2)>0 and 5*(4/mu-Q(3,2))+2>0 and -2/ml+Q(5,2)>0,
          "relative acute signs n=4,5,6")
    print("Spherical first variations and the n >= 1250 example: PASS (exact comparisons)")
    print(f"Right-angle coefficient lower bound: {2*sqrt(2)/(3*sqrt(3)*pi):.15f}")
    print(f"Finite example, initial ratio to 3*sqrt(n): {(803/800)**1250/(3*sqrt(1250)):.12f}")


if __name__ == "__main__":
    right_angle_checks()
    hessian_check()
    intrinsic_checks()
    numerical_constants()
    scalar_check()
    latitude_check()
    endpoint_check()
    finite_check()
    matrix_check()
    gamma_checks()
    for parameter in [1/3, float(S0), .94]:
        rotation_check(parameter)
