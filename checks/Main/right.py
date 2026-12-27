"""Exact threshold checks for the manuscript. All exponential arguments are nonnegative."""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def exp_bounds(s):
    z = Q(s)
    assert 0 <= z <= 40
    t = ans = Q(1)
    for k in range(1, 129):
        t *= z/k
        ans += t
    return ans, ans+t*z/129/(1-z/130)


def el(x):
    return exp_bounds(x)[0]


def eu(x):
    return exp_bounds(x)[1]



def em(x):
    return 1/el(x)


pi0, pi1 = Q("3.14159"),Q("3.14160")


def finite():
    assert Q(".75")*(Q("1.2")**2+pi0**2)-Q("1.2")>Q("7.26")
    assert 1+pi1**2/Q("7.26")**2<Q("1.19")
    assert pi0/4-(4-pi0)/(4+pi0)>pi1/5
    for x,q,c,z in [(4,Q(5),9,Q("1.7")),(8,Q("8.5"),15,Q(2)),
                    (32,Q("32.125"),56,Q("5.4"))]:
        if x>4:
            assert x/(1-pi1**2/(3*x*x))<q
        assert Q("1.19")*(q+Q(".006")*Q("1.21")**2)<Q(".69")*c
        assert x*x+9*pi0**2 < 4*z*z*pi0**2
    for x,y,t in [(2,Q("1.01"),Q(".23")),(3,Q(".81"),Q(".14"))]:
        assert pi1/4+(pi1-x)/(pi1+x)<y
        assert Q(".2")*y*y/(1-Q(".08")*y*y)<t
    for v,g,t in [(2,Q(".95"),Q(".35")),(3,Q(".82"),Q(".23")),
                  (4,Q(".699"),Q(".14"))]:
        assert 1+8*pi0**2/(v*v+pi0**2)>eu(2*g)
        assert g-t>=Q(".55")
    for u,v,g,s in [(4,5,Q(".59"),Q("1.67")),(5,6,Q(".5"),Q("2.6")),
                    (6,8,Q(".36"),Q("3.5"))]:
        assert 1+8*pi0**2/(v*v+pi0**2)>eu(2*g)
        assert el(2*(u-s))>u*u+9*pi1**2
        assert s*(g-Q("2.5")/u**2)>Q(".72")
    for u,v,c in [(8,16,Q(".68")),(16,24,Q(".81")),(24,32,Q(".86"))]:
        assert el(2*(1-c)*u)>u*u+9*pi1**2
        assert c*(4*pi0**2*v/(v*v+5*pi0**2)-Q("2.5")/u)>Q(".91")


def total(p):
    main = Q(0)
    for c,d,z,m in [(9,Q(".55"),Q("1.7"),2),(15,Q(".72"),Q(2),2),
                    (56,Q(".91"),Q("5.4"),5)]:
        v = m+Q(".5")
        main += c*em(p*d)*(m-1+(z/v)**p*(1+v/(p-1)))
    assert p==10
    assert Q(".1")*(Q("1.8")*49-Q("2.5"))>=7*Q("1.2")
    tail=(p+1)*em(p)/Q(".125")+em("3.45")+5*em("5.57")
    tail+=em("8.4")/(1-em("1.2"))
    c=Q(".225")
    end=Q("1.01")*em(64*c)*(64**2/c+128/c**2+2/c**3)
    total=main+Q("1e-8")+Q("1.4")*tail+end
    assert total<Q(".173")
    print("E1 upper millionths, rounded up [finite, middle, end, total]:",
          [-(-q*10**6//1) for q in [main, Q("1.4")*tail, end,total]])


def main():
    assert __debug__
    a, b = Q('3.14159'), Q('3.14160')  # Machin formula verified by cusp.py
    w = Q('1.2')/b
    Y = b/2 - (w-w**3/3)
    assert Y < Q('1.21')
    assert Q('.2')*Y**2/(1-Q('.08')*Y**2) < Q('.35')
    assert Q('.2')*b**2/(1-Q('.08')*Y**2) < Q('2.5')
    assert el('1.2') > 3 and 1/(6*a) < Q('.06')
    assert (Q('32.125')+Q('.06'))*(1+10/(Q('.968')*1024)**2) < Q('1.01')*32
    assert 1-1/el(32)-Q(1, 32) > Q('.96')
    assert (1+Q(10, 1024)) < Q('1.01')**2
    assert 2*a/Q('1.01') > eu('1.71')
    assert el('5.39') > Q('1.01')*32
    v = 128/el(32)
    assert v < Q('1e-8')
    assert 1+((2+Q(1, 32))*b)**2 < 49 and el('6.4') > 7*32
    assert 4*a*a*1024/(1024+5*a*a) > 37
    assert 4*a*a*1024/(1024+a*a) > 39
    assert 4*b*b*42/1024 < 2
    assert 40 > eu('3.6')
    assert el("6.4")>7*64 and Q("1.01")<Q("1.4")*Q(".8")*Q(".96")
    assert Q(1)-1/el(32)-Q(1,32)>Q(".968")
    assert (Q("32.125")+Q(".006")*Q("1.21")**2)*(1+10/(Q(".968")*1024)**2)<Q("1.01")*32
    finite()
    total(10)


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Use ordinary Python without -O.")
    main()
