"""Rational checks for the manuscript. Run with Python 3.10+ and assertions."""
from fractions import Fraction as Q
from math import comb, factorial

def d(x):
    return Q(str(x))

def exp_lower(x, n=72):
    x=Q(x)
    assert x>=0
    term=ans=Q(1)
    for j in range(1,n+1):
        term*=x/j
        ans+=term
    return ans

def exp_minus(x):
    return 1/exp_lower(x)

def log_bounds(x):
    x=Q(x)
    assert x>0
    if x<1:
        a,b=log_bounds(1/x)
        return -b,-a
    def local(y):
        assert 1<=y<=2
        w=(y-1)/(y+1)
        a=sum(2*w**(2*j+1)/(2*j+1) for j in range(20))
        return a,a+2*w**41/(41*(1-w*w))
    lo=hi=Q(0)
    while x>2:
        x/=2
        a,b=local(Q(2))
        lo+=a
        hi+=b
    a,b=local(x)
    return lo+a,hi+b

def ll(x):
    return log_bounds(x)[0]

def lu(x):
    return log_bounds(x)[1]

def geometry():
    pi2lo=d("3.14")**2
    pi2hi=Q(22,7)**2
    # arctan(v) in [v-v^3/3,v-v^3/3+v^5/5] for v=pi/x, x>=20.
    assert pi2lo/3-pi2hi**2/(5*20**2)>d("3.2")
    assert (pi2hi/3)/(1-pi2hi/(3*20**2))<d("3.4")
    assert d("3.2")-d(".003")*pi2hi/20>=3
    assert d("3.4")+pi2hi/(8*20)<4
    assert d("1.2")+d(".9")*Q(22,7)/20<d("1.4")
    assert d("1.2")+d(".9")*Q(22,7)/30<d("1.3")
    assert d(".4")*pi2hi/(1-d(".4")**2*pi2hi/800)<5
    assert pi2hi/2<5
    assert exp_lower(20)*pi2lo>2*(20**2+pi2hi)
    for p,r,err in [(25,d(".2"),d(".4")),(40,d(".15"),d(".3"))]:
        assert (lu(p)+r)/p+Q(5,p**2)<r
        assert r+Q(4,p)<err
    assert (lu(29)+d(".4"))/29<d(".13")
    assert ll(29)>d("3.36")
    print("coordinate implications passed")

def peak():
    lam=Q(29)
    a_rel=d(".347")
    theta=d(".9")
    assert d("2.8")/(d("2.9")*lam)<d(".034")
    assert d("2.8")/(1-d("2.8")/lam**2)<d("2.82")
    assert (1+d("2.8")/lam**2)/d("2.9")<a_rel
    assert 1+d("2.82")/lam**2<d("1.004")
    assert (d("2.36")*(1-d("2.82")/lam**2)
        -2*d("2.9")*d("2.82")*a_rel/lam)>2
    assert 1+(d("2.82")*d("1.13")-3/d("1.13"))*a_rel<d("1.2")
    assert (d("2.82")*d("1.13")+4)/lam<d(".25")
    assert theta+d("1.2")/10<=d("1.02")
    assert lam+ll(lam)>32
    # u=(x0+z)exp(lambda), x0>=32, |z|<=1.02.
    assert (d("1.02")*32/(32-d("1.02"))+Q(5,32)
        +2*32*exp_minus(29)/(32-d("1.02")))<d("1.3")
    assert d(".25")+d("1.3")/32<d(".35")
    assert Q(5,31)+(1+(d(".1")+Q(4,31))/32)*d("1.3")<d("1.5")
    assert d(".034")<(1-d(".034"))*exp_minus_lower_small()
    print("peak and root separation passed")

def exp_minus_lower_small():
    # From e^.15 <= 1/.85 we get e^-1.5 >= .85^10.
    # Only e^1.5 < 6 is needed in the preceding test.
    assert d(".85")**10>Q(1,6)
    return d(".85")**10

def lambert_bounds():
    assert d(".375")**2>d("1.4")/10
    assert 1-(d("1.4")+2*d(".375")+d(".1"))/(2*d("31.36"))>d(".96")
    assert d(".347")*29*exp_minus(29)<1-1/d("1.001")
    assert 29-lu(d(".347")*29)>25
    assert 1+d("2.9")/3-d(".7")*d("1.004")*Q(10,9)**2>0
    assert (d("2.9")+d(".2"))*(Q(1,2)-Q(1,30))-d(".7")*d("1.004")/10>d("1.37")
    for s in (d("-1.04"),d(".35")):
        assert exp_minus(d("1.45")+s)+exp_minus(d("1.37")-s)<d(".754")
    assert d(".7")*(2+lu(d(".347")*29))/d("31.36")<d(".1")
    assert d("1.305")*3/d("1.3")-d("1.04")>d("1.8")
    assert 2*exp_minus(d("5.4"))/(1-exp_minus(d("1.8")))<d(".011")
    assert exp_minus(29)/(32-d("1.02"))<d(".001")
    assert d("1.001")*(d(".754")+d(".011"))/d(".96")+d(".001")<d(".81")
    print("Poisson and shifted Lambert bounds passed")

def tail():
    assert 2/d("2.9")<d(".69")
    assert lu(d(".69")*40)+1<d(".11")*40
    assert d(".96")/d("2.9")>d(".331")
    assert d(".5")*d("1.5")-d(".325")*d("1.5")**2/2>=d(".384")
    assert d(".331")*d(".9")-d(".25")+(d(".081")*ll(40)
         +d(".331")*ll(d(".84"))-d(".575"))/40>d(".039")
    assert d(".12")*d(".039")-d(".02")/40-d(".1625")*d(".04")**2>=d(".0039")
    assert d(".0039")*40**2>d(".36")
    print("variable cutoff passed for p >= 10 and lambda >= 4 b_*")

def direct_check():
    # Eulerian recurrence for A_n and ordinary inclusion-exclusion for D_n.
    A=[[1]]
    for n in range(1,15):
        prev=A[-1]+[0]
        A.append([(j+1)*prev[j]+((n-j)*prev[j-1] if j else 0)
                  for j in range(n+1)])
    S=[[1]]
    for n in range(1,15):
        row=S[-1]+[0]
        S.append([j*row[j]+(row[j-1] if j else 0) for j in range(n+1)])
    samples=0
    for n in range(2,15):
        D=[sum((-1)**(n-j)*comb(n,j)*A[j][i] for j in range(i,n+1))
           for i in range(n+1)]
        assert D==D[::-1]
        for u in (Q(21,10),Q(3),Q(5),Q(47,3),Q(100)):
            x=1-u
            q=1/x
            X=sum(c*x**i for i,c in enumerate(D))/x
            def raw_moment(k):
                return sum(S[k][j]*factorial(j)*q**j/(1-q)**(j+1)
                           for j in range(k+1))
            vals=sum(comb(n,k)*u**k*raw_moment(k) for k in range(n+1))
            assert (u-1)**2/u*(-1)**(n-2)*X==-vals
            samples+=1
    print("independent derangement evaluations passed:",samples)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    geometry()
    peak()
    lambert_bounds()
    tail()
    direct_check()
