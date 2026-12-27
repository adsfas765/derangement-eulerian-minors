"""Independent scalar checks for GammaC/Outer and GammaD/MiddleTail.
Run with python -I -B -S Audit2/verify.py. No manuscripts or other audits are read.
"""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


spec = spec_from_file_location("audit2_intervals", Path(__file__).resolve().with_name("intervals.py"))
iv = module_from_spec(spec)
spec.loader.exec_module(iv)
Q,pi,S,exp,root,log = iv.Q,iv.PI,iv.S,iv.exp,iv.root,iv.log
atan,tan,cos,larger,smaller = iv.atan,iv.tan,iv.cos,iv.larger,iv.smaller


def row(values):
    return tuple(Q(x) for x in values.split())


def show(label, *xs, places=9):
    print(label, *(Q(x).show(places) for x in xs))


failures = []
checks = 0
worst_width = 0


def positive(label, *margins):
    global checks, worst_width
    for i, x in enumerate(margins, 1):
        x = Q(x)
        checks += 1
        worst_width = max(worst_width, x.hi-x.lo)
        if x.lo <= 0:
            failures.append((label, i, x))
            print("CHECK FAILED", label, i, x)


def P(x):
    return 1/(1+exp(-x))


def U(x):
    return Q("1.553")+log(1+x)


def C0(u):
    return -log(u-1)+log(1+u+u**2)/2-root(3)*(atan((2*u+1)/root(3))-pi/6)


def L0(x):
    beta = Q(".37")
    return (x+root(x*x+pi*pi)*cos(beta*(pi/2+atan(x/pi)))**(-1/beta))/2


def CL(L, z):
    return root((1-z/(1+z/L))/(2*pi))


def first_group():
    print("\nC1. Tangents and the first pair")
    alpha, delta = row("4/3 1.985")
    positive("C1. tangent", delta-U(2)+Q(2)/3, Q("2.87")-U(8)+Q(8)/9)
    p = row(".5 .62 .75")
    te = row("1.276 1.935 3.022")
    tu = [v*L0(log(v/(1-v))) for v in p]
    show("P L0", *tu)
    for i in range(3):
        positive(f"C1. P L0 {i}", te[i]-tu[i])
    for i in (0,1):
        positive(f"C1. chord I {i}", Q("9.42")*p[i]-Q("1.7")*te[i]-Q("2.54"))
    for i in (1,2):
        positive(f"C1. chord II {i}", Q("9.42")*p[i]-Q("1.12")*te[i]-Q("3.67"))
    def D(t):
        return larger(Q("4.71"),smaller(Q("1.7")*t+Q("2.54"),Q("1.12")*t+Q("3.67")))
    def k(t):
        return alpha*t/(D(t)-delta)
    def T(t):
        x = D(t)/(3*pi)
        return 1+(3*x/(2+x))**6+3*x/10*((3*x/(1+3*x))**5+(3*x/(3+x))**5)
    def primitive(z):
        return -log(1-z)-z-z**2/2-z**3/3
    positive("C1. D, k, sup",3*pi-Q("9.42"),Q("9.42")*p[2]-D(3),
             Q(".793")-k(3),-log(Q(".793"))-Q(1)/9)
    cuts, slopes, bounds = row("0 217/170 113/58 3"),row("0 1.7 1.12"),row(".0168 .0423 .0836")
    sums = []
    for i, (a,b,m) in enumerate(zip(cuts,cuts[1:],slopes)):
        j = Q("4.5")
        if not i:
            val = k(b)**j/j
        else:
            z = lambda t: m*t/(D(t)-delta)
            val = root(k(b))*(alpha/m)**4*(primitive(z(b))-primitive(z(a)))
        val *= T(b)*root(j)*CL(j, 1-delta/D(a))
        positive(f"C1. part {i}",bounds[i]-val)
        sums.append(val)
    show("k(3), parts, sum", k(3), *sums, sum(sums))
    positive("C1. total",Q(".144")-sum(bounds))
    return sum(sums)


def remaining_groups():
    print("\nC2. Remaining pairs")
    alpha, delta = row("10/9 2.87")
    X = row("0 1 2.5 4.5 7.5")
    T = row("1.348 3.053 5.773 8.282 12")
    R = row("4.481 7.760 10.620 11.907 13.022")
    caps = row(".0020 .0179 .0177 .0073 .0033")
    for i in range(5):
        positive(f"C2. nodes {i}", R[i]-T[i], R[i], T[i])
        if i:
            positive(f"C2. increments {i}", T[i]-T[i-1], R[i]-R[i-1])
    print("Each line gives left and right T upper bounds, then R lower bounds")
    for i,u in enumerate(row("0 1.65 1.30 1.15")):
        a,b = X[i:i+2]
        h = (a+b)/2
        def L(x):
            return L0(x) if not i else u*(x+Q(".91")/P(x)+C0(u))
        l,r = L(a),L(b)
        center = P(h)*(l+r)/2
        span = (b-a)/2*(1-P(h))+(r-l)/(l+r)
        t = center*exp(-span),center*exp(span)
        # Evaluate the tangent in the un-factored form P*line - delta.
        v = tuple((P(x)*(25*pi**2+h*x)/root(25*pi**2+h*h)-delta)/alpha for x in (a,b))
        show(f"  {i+1}",*t,*v)
        positive(f"C2. envelopes {i+1}",l,r,T[i]-t[0],T[i+1]-t[1],v[0]-R[i],v[1]-R[i+1])
    positive("C2. convex condition", (Q("4.5")+1)*Q(".38")*Q("1.5")-2*(1+Q(".38")/2))
    print("Each line gives c, V(1/2) exponent and V(3/2) exponent at the right endpoint, charge")
    sums = []
    for i in range(5):
        j = max(0,i-1)
        a,b = X[j],X[i]
        d = 4+P(a)
        e0 = 1-delta/(delta+alpha*R[j])
        eta = Q(".4")*exp(-b)/(1+(b/(5*pi))**2)
        line = root(b**2+25*pi**2)
        c = 10*pi**2/(line*(line-delta/P(b)))
        A = (1-(1+eta)**(-5))/(5*eta)
        v = 1+c/2
        def mass(D):
            return 1+(v**(2-D)/(D-2)-(1-c)*v**(1-D)/(D-1))/c**2
        def supremum(idx,nu):
            k = T[idx]/R[idx]
            ell = larger(d,-nu/log(k))
            return ell**nu*k**ell,ell
        half = Q(1)/2
        def J(idx):
            first = 2*pi*P(b)*mass(d)*supremum(idx,half)[0]
            second = Q(".4")*root(1+1/d)/e0*mass(d+1)*supremum(idx,3*half)[0]
            return exp(-X[idx])*A*CL(d,e0)*(first+second)
        if i == 0:
            positive("C2. first suprema", -d*log(T[0]/R[0])-3*half)
            val = J(0)/d
        else:
            val = (J(j)+J(i))/2*log(T[i]/T[j])
        positive(f"C2. bound {i}",c-Q(".38"),caps[i]-val,e0,1-e0,eta,A)
        show(f"  {i}",c,supremum(i,half)[1],supremum(i,3*half)[1],val)
        sums.append(val)
    positive("C2. total",Q(".049")-sum(caps))
    show("sum",sum(sums))
    return sum(sums)


def middle():
    print("\nD3. First pair, middle seven rows")
    data = [
        "3 3.5 1.09 3.94 4.53 .43 .8 .0116",
        "3.5 4 1.40 4.40 5.07 .45 .8 .0103",
        "4 5 1.71 4.80 5.47 .39 .9 .0228",
        "5 6 2.35 5.45 6.10 .37 .9 .0122",
        "6 8 3.03 5.95 6.42 .26 1 .0120",
        "8 10 4.56 6.75 6.71 .19 1 .0038",
        "10 12 6.26 7.58 6.73 .14 1 .0009",
    ]
    paper = [
        "20 99 67 5 .292 .169 1.53 .01121 .00893",
        "97 39 79 57 .379 .160 1.56 .00998 .00865",
        "116 6 80 27 .293 .156 1.38 .02232 .01811",
        "75 5 85 15 .311 .147 1.34 .01182 .01062",
        "101 18 86 42 .210 .144 1.05 .01169 .01020",
        "97 108 44 84 .176 .138 .87 .00347 .00316",
        "90 103 29 55 .137 .135 .68 .00076 .00064",
    ]
    factor = 1+Q(".1")*(1/(1-(Q("1.28")/3)**2)-1)
    sigma = 1+(1+Q(".46")/2)**(-5)/(5*Q(".46"))
    show("t0 majorant, Cauchy correction, sigma",L0(Q(0))/2,factor,sigma)
    positive("D3. preliminaries",Q("1.28")-L0(Q(0))/2,Q("1.024")-factor,
             Q("1.56")-tan(1),Q("1.16")-sigma)
    print("Each row gives [10^4 times dx,dr,dY,dd], [H,alpha,L(Y*),S,c upper,f,q],")
    print("                    [g,T'/T,Lambda], [W*UC,W*UR] (each entry is an interval).")
    sums, caps = [],[]
    for i,vals in enumerate(data):
        A,B,x,r,Y,d,Qa,cap = row(vals)
        first_two = A.hi < 4*S
        gamma = int(A.hi < 8*S)
        c = Q(0) if first_two else Q(".48" if A.hi < 6*S else ".66")
        ell = Q("1.5") if first_two else Q(2 if A.hi < 6*S else 3)
        rho = 1+1/(A-Q("1.5"))
        C = C0(rho)
        p = P(x)
        b = p*root(x*x+9*pi**2)
        H, h = pi*(3*p-1), 2*pi*(1-p)
        R, z = r/B, Y/B
        alpha = (pi/A+atan(pi/(1+x+exp(x))))/2
        def L(v):
            return ell*tan(alpha)+log(v/ell)+Q(".28")/ell**2
        def D0(v):
            return log((1+v)**2+z**2)/2
        s = L(Y)/Y
        eps = exp(U(A+Y)-A-Y)
        dx = A-rho*(p*(x+C)+Q(".91"))
        dr = b-r-U(r)
        dy = H+atan(Y/(B+L(Y)))-Y
        dd = P(A+2-U(A+2))*smaller(log(2),D0(d/B))-eps-d
        gaps = [10000*j for j in (dx,dr,dy,dd)]
        x1 = larger(x,2-C)
        cmax = p/(rho*(1+exp(-x1)*(x1+C-1)))
        f = Qa*(1/(1+R)+s/(4*z*(1-s**2)))
        kap = root((1/(2*Y)+s/(A+r))**2+1/(A+r)**2)
        slope = 1/Y+kap*Qa
        T4 = root(1+2/(root(1+Y**2)-1))+2/Y+4*kap*Qa
        v0,v1 = d/B,L(5*pi/2)/A
        beta = smaller(*((1+v)/((1+v)**2+z**2) for v in (v0,v1)))
        g = D0(v0)-f*v0-larger(f-beta,0)*(v1-v0)
        lam = 3*(Y**2+d*(A+d))/((B+d)**2+Y**2)-4*f*d/A
        q = Qa+log(R)
        # Equivalent formula for UC using algebraic powers instead of exp(-3D0).
        UC = (Q("1.024")*B/pi*exp(-d+4*f*v0)
              *(B/root((B+d)**2+Y**2))**3
              *(2/Y if first_two else h*T4/(Y-Q(".5"))))
        m = 4*(1+Qa)
        Ar = root(m+1)+(m+1)*root(m+2)/r
        UR = (Q("1.16")*larger(1,1/R)/root(2*pi)*exp(-4*Qa)/R**4
              *(2*root(m+1) if first_two else h*Ar))
        W = (1-(A/B)**(1+gamma))/(1+gamma)
        if not first_two:
            W *= (1-exp(-c*(B-A)))/(c*(B-A))
        IC,IR = W*UC, W*UR
        positive(f"D3. geometry {i+1}",dx,dr,dy,dd,H-Q("3.8"),Y-H,5*pi/2-Y,
                 Y-4,H-ell,1-alpha,L(H),L(Y)-1,Q(".63")-s,A+2-U(A+2),v1-v0)
        positive(f"D3. spacing {i+1}",x+C-1,cmax-c,6*pi**2/(x*x+9*pi**2)-Q(".46"))
        positive(f"D3. bounds {i+1}",A-4*f,q-Q(".5"),g-slope/T4,lam-gamma,cap-IC,cap-IR)
        pp = row(paper[i])
        # directions are +,+,+,+,+,-,+,-,- in the paper (strict).
        marked = [*gaps,g,slope/T4,lam,IC,IR]
        positive(f"D3. written paper {i+1}",
                 *((marked[j]-pp[j])*(1 if j in (0,1,2,3,4,6) else -1) for j in range(9)))
        show(f" row {i+1}",*gaps,places=6)
        show("     ",H,alpha,L(Y),s,cmax,f,q,places=7)
        show("     ",g,slope/T4,lam,places=8)
        show("     ",IC,IR,places=10)
        sums.append(larger(IC,IR))
        caps.append(cap)
    show("sum of maxima",sum(sums))
    positive("D3. total",Q(".075")-sum(caps))
    if (sum(caps)-Q(".0736")).lo != 0 or (sum(caps)-Q(".0736")).hi != 0:
        raise ValueError("D3 paper sum is not .0736")
    return sum(sums)


def far():
    print("\nD4. All pairs at infinity")
    a,b,c,d = row(".92 3.2 .674 2.78")
    t,m0,small,big,w = row("12 7.2 .6 1.25 1.52")
    # (at-b)^2 + 9.4^2 - (ct+d)^2 has positive leading coefficient.
    disc = 4*((a*b+c*d)**2-(a**2-c**2)*(b*b+Q("9.4")**2-d*d))
    pos = Q(".999")
    positive("D4. geometry",t-U(t)-Q("7.8"),P(Q("7.8"))-pos,
             t-U(t)-a*t+b,1-1/(1+t)-a,c*t+d-m0-U(m0),c-small-small/(1+m0),
             3*pi*pos-Q("9.4"),a*a-c*c,-disc,w-1-U(m0)/m0,pi*(3*pos-1)-6,
             Q("3.25")-t*tan(pi/t),3*pi-9)
    show("discriminant, 1+U(7.2)/7.2, 12tan(pi/12)",disc,1+U(m0)/m0,t*tan(pi/t))
    z = Q(".8")
    sigma = (Q(1)/15+w/9)/root(2*pi)
    factor = Q(".095")*(Q("2.24")+Q(13)/15)
    positive("D4. far r",Q(".095")-sigma,Q("2.24")-root(5),1-z*root(Q(6)/5),
             13-5*root(6),13-6*root(7)*z,1-z*7/6*root(Q(8)/7),Q(".30")-factor)
    sigma2 = (1/m0+w/9)*big/root(2*pi)
    Ar = Q("1.5")*Q(".53")+Q("2.25")*root(Q("2.5"))*Q("1.63")/m0
    positive("D4. moderate r, negative bank",1-Q(".4")+log(small),Q(".2")-sigma2,
             Q(".4")-Q("1.5")/4,Q(".53")-2*exp(Q("-1.6")),Q("1.63")-8*exp(Q("-1.6")),2-Ar)
    show("sigma/r/sqrt(2pi), coefficient for far r, sigma2, A bound",sigma,factor,sigma2,Ar)
    v,z,h,k = row("1.8 .5 3.25 1.6")
    phi = 1/k+h/(24*(1-(h/t)**2))
    chord = log(1+v*v/(1+z)**2)/(2*v*v)
    ur = root((Q(1)/6+h/t**2)**2+1/t**2)
    coeff = Q("1.024")/(Q("5.5")*pi)*(Q("2.4")/t**2+Q(".22")*Q("2.5")*8/(36*exp(1)))
    positive("D4. moderate r, interior",v-big-U(big*t)/t,z-h*v/t,Q(".8")-phi,
             chord-Q(1)/8,Q("1.5")**2-(Q(".5")+z/k)**2-(v/k)**2,
             Q("2.4")**2-(1+z)**2-v**2,Q(".22")-ur, Q(1)/250-coeff, t*t/250-Q(".4"))
    show("phi/z, log chord, |u|/(Yt), derivative coefficient",phi,chord,ur,coeff)
    ell = Q(4)
    tail = Q("10.4")*pi*exp(-t)*(Q(29688)/1000+Q(".0432")*170)
    def moment(n):
        value = Q(1)
        for j in range(1,n+1):
            value = t**j+j*value
        return value
    if any((moment(n)-v).lo or (moment(n)-v).hi for n,v in ((2,170),(4,29688))):
        raise ValueError("D4 moment")
    if (Q(".30")*18/125-Q(".0432")).lo or (Q(".30")*18/125-Q(".0432")).hi:
        raise ValueError("D4 far tail coefficient")
    positive("D4. sums", (2*ell+1)*pi*pos-5*ell-U(5*ell), 2*pi*pos-5-5/(1+5*ell),
             Q("5.2")-exp(Q("1.553"))*(1+1/t),Q(".008")-tail)
    show("tail charge",tail,places=12)
    return tail


if __name__ == "__main__":
    print("Integer intervals, grid denominator", S)
    show("Machin pi",pi,places=25)
    c1,c2,d3,d4 = first_group(),remaining_groups(),middle(),far()
    e = c1+c2+d3+d4
    seam = pi*(Q(".041")+Q(".13")*(Q(".065")-Q(".048"))+Q(".26")*(Q(".048")-Q(".041")))
    print("\nInterface totals conditional on H_* <= M, J_* < .145 H_*")
    show("C1+C2, D3+D4, E bound, E+.145",c1+c2,d3+d4,e,e+Q(".145"),places=11)
    show("Seam final scalar expression (upstream estimates assumed)",seam)
    positive("Interface totals",Q(".145")-seam,Q(".193")-c1-c2,Q(".083")-d3-d4,Q(".421")-e-Q(".145"))
    print("Strict comparisons:", checks, "failures:",len(failures))
    print("Largest internal width of a compared margin:",worst_width,"/",S)
    if failures:
        raise SystemExit(1)
    print("PASS")
