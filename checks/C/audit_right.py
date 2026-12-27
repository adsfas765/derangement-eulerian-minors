"""Independent right-edge integral certificate. Python 3.10+, no local imports."""
from fractions import Fraction as R
from functools import cache

pl=R("3.14159")
ph=R("3.14160")
scale=10**13

def lower(v):
    assert isinstance(v,(int,R))
    return R((v*scale)//1,scale)
def upper(v):
    return -lower(-v)

@cache
def exp_lower(v):
    assert v>=0
    v=R(v)
    if v>1:
        return lower(exp_lower(v/2)**2)
    a=R(1)
    for n in range(25,0,-1):
        a=1+a*v/n
    return lower(a)

def negexp(v):
    return upper(1/exp_lower(v))

@cache
def log_pair(x):
    x=R(x)
    assert 1<=x<=2
    y=(x-1)/(x+1)
    s=R(0)
    for j in range(45,0,-2):
        s=R(2,j)+s*y*y
    return lower(y*s),upper(y*s+2*y**47/(47*(1-y*y)))

def log_bound(x,idx):
    x=R(x)
    assert x>=1
    n=0
    while x>2:
        x/=2
        n+=1
    return log_pair(x)[idx]+n*log_pair(2)[idx]

def loglo(x):
    return log_bound(x,0)
def loghi(x):
    return log_bound(x,1)

def prelim():
    w=R("1.2")/ph
    Y=ph/2-w+w**3/3
    assert Y<R("1.21")
    assert R(".2")*Y**2/(1-R(".08")*Y**2)<R(".35")
    assert R(".2")*ph**2/(1-R(".08")*Y**2)<R("2.5")
    assert exp_lower(R("1.2"))>3
    assert R(".75")-1/(6*pl)>R(".69")
    assert R(".75")*(R("1.2")**2+pl**2)-R("1.2")>R("7.26")
    assert 1+ph**2/R("7.26")**2<R("1.19")
    assert pl/4-(4-pl)/(4+pl)>ph/5
    assert 1-negexp(32)-R(1,32)>R(".968")
    assert 1+ph**2/32**2<R("1.01")**2
    assert (R("32.125")+R(".006")*Y**2)*(1+10/(R(".968")*1024)**2)<R("1.01")*32

def finite():
    # 1/10 bins for d_1 = B(x)-A(lambda_1), Jacobian product bound taken per bin.
    s=0
    ids=[]
    for lo,hi,z,m in [(12,40,R("1.7"),2),(40,80,R(2),2),(80,320,R("5.4"),5)]:
        worst=0
        for i in range(lo,hi):
            u,v=R(i,10),R(i+1,10)
            assert v*v+9*ph**2<4*z*z*pl**2
            g1=loglo(1+8*pl**2/(v*v+pl**2))/2
            tau=min(R(".35"),R("2.5")/u**2)
            assert g1>tau
            lam=u-loghi(u*u+9*ph**2)/2
            d1=(g1-tau)*max(1,lam)
            q=R(5) if v<=4 else v/(1-ph**2/(3*v*v))
            jac=(q+R(".006")*R("1.21")**2)*R("1.19")/R(".69")
            worst=max(worst,upper(jac*negexp(10*d1)))
            ids.append((u,v,z,m))
        f=m+R(1,2)
        s+=upper(worst*(m-1+(z/f)**10*(1+f/9)))
    reference=[(R(i,10),R(i+1,10),*( (R(17,10),2) if i<40 else (R(2),2) if i<80 else (R(27,5),5) )) for i in range(12,320)]
    assert ids==reference, "coverage: 308 right cells"
    return s

def unbounded():
    assert loglo(2*pl/R("1.01"))-R("2.5")/32**2>R("1.7")
    assert 32-loghi(32*R("1.01"))-R("2.5")/32**2-1>R(".8")*32
    assert 128*negexp(32)<R("1e-8")
    assert 1+((2+R(1,32))*ph)**2<7**2
    assert loghi(7*32)<R(".2")*32
    assert loghi(7*64)<R(".1")*64
    assert R("1.01")/(R(".8")*R(".96"))<R("1.4")
    assert 4*pl**2*1024/(1024+5*ph**2)>37
    assert 4*ph**2*42/1024<2
    assert pl**2*1024/(1024+ph**2)>R("9.7")
    assert 4*pl**2*1024/(1024+ph**2)>39
    assert loglo(40)>R("3.6")
    assert R(".1")*(R("1.8")*49-R("2.5"))>7*R("1.2")
    outer=R("1e-8")
    mid=R("1.4")*(88*negexp(10)+negexp(R("3.45"))+5*negexp(R("5.57"))
                  +negexp(R("8.4"))/(1-negexp(R("1.2"))))
    c=R(".225")
    end=R("1.01")*negexp(64*c)*(64**2/c+128/c**2+2/c**3)
    return upper(outer+mid+end)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("need assertions")
    prelim()
    left=finite()
    right=unbounded()
    print("308 finite bins:",left)
    print("infinite segment:",right)
    print("global upper bound:",left+right)
    assert left+right<R(".18")
