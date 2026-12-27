"""Exact rational checks for the corrigendum and the new boundary lemma."""
from fractions import Fraction as Q
from math import factorial
if not __debug__: raise SystemExit('Assertions must be enabled.')
def expbounds(t):
    t=Q(t)
    assert 0<t<4
    lo=sum(t**k/factorial(k) for k in range(19))
    hi=lo+t**19/factorial(19)/(1-t/20)
    return lo,hi
def trig(t,k,n):
    return sum((-1)**i*t**(2*i+k)/factorial(2*i+k) for i in range(n+1))
def atanlohi(t):
    lo=sum((-1)**k*t**(2*k+1)/(2*k+1) for k in range(32))
    return lo,lo+t**65/65
def test():
    p0,p1=[4*sum(atanlohi(Q(1,d))[e] for d in (2,3)) for e in (0,1)]
    assert Q(157,50)<Q('3.14159')<p0<p1<Q('3.14160')<Q(22,7)
    R=Q(11,7)
    assert expbounds(Q(21,20))[1]<Q(29,10)
    assert R*Q(29,10)<3*p0/2-Q(1,60)
    assert 3*p1/2+(R-Q(21,20))/p0<5
    assert expbounds(Q(10,3))[0]>25+Q(25,9)
    assert 2*p0*5/(25+Q(25,9))>Q(9,8)
    assert expbounds(Q(99,56))[0]>Q(17,3)
    assert expbounds(R)[1]<Q(49,10)
    assert (1+2*R)/2/Q(49,10)>Q(21,50)
    y,a=Q(31,20),Q(9,8)
    assert 6*(R-1)/(3-R)<y*y
    assert (2*R)**2<12 and (R-1)/R==Q(4,11)
    gain=Q(21,40)+Q(21,50)*Q(7,11)*Q(7,10)
    loss=2*Q(4,11)*(2*y/(3*a)+a*y**3/90)
    assert gain>Q(712,1000) and loss<Q(702,1000)
    assert gain-loss>Q(1,100)
    print('boundary lemma: gain/R >',gain,'loss/R <',loss,'difference/R >',gain-loss,'> 1/100')
    assert expbounds(1)[0]>2 and expbounds(1)[1]<p0
    assert Q(5,3)/6<1
    print('density counterexample: 2/e < 1; R=1,n=7: x/6 < 5/18 < 1 < log(pi)')
    val=Q(233859012901,1250000000000)
    diff=val-Q('.187086')
    assert val==Q('.1870872103208') and 0<diff and 1250000000000*diff==1512901
    assert val<Q('.187088')
    rest=sum(Q(x) for x in ('.000517','.026014','.015751','.018177'))
    assert rest+Q('.187086')==Q('.247545')
    assert rest+val==Q('.2475462103208')<rest+Q('.187088')==Q('.247547')<Q(1,4)
    print('108-region coarse certificate:',val,'excess',diff,'five-term sum',rest+val)
    print('rounded repair slack vs 1/4:',Q(1,4)-(rest+Q('.187088')))
    # Rigorous probe of the old mixed-direction numerator and the proposed lower cosine.
    # All arguments are below pi/2. Both Taylor series alternate with decreasing terms here.
    u=10**15
    def fl(x):return Q((x*u)//1,u)
    def ce(x):return -fl(-x)
    h=Q(19,50)
    for i in range(3):
        angle_lo,angle_hi=p0*i/20,p1*i/20
        x,y=Q('3.14159')*i/20,Q('3.14160')*i/20
        numerator_lo=trig(angle_lo,1,15)+h*trig(angle_hi,0,15)
        numerator_hi=trig(angle_hi,1,16)+h*trig(angle_lo,0,16)
        old_cos=ce(trig(x,0,8))
        better_cos=fl(trig(y,0,7))
        old_num=fl(trig(x,1,7))+h*old_cos
        new_num=fl(trig(x,1,7))+h*better_cos
        assert new_num<=old_num<=numerator_lo<=numerator_hi
        if i>0: assert old_cos>trig(angle_lo,0,16) and better_cos<trig(angle_hi,0,15)
        lo,hi=((numerator_lo-old_num)*u)//1,-((old_num-numerator_hi)*u//1)
        print('seam i=',i,'old true-minus-used numerator enclosed x1e15:',lo,hi)
    assert Q('3.14160')*(Q('.041')+Q('.13')*Q('.017')+Q('.26')*Q('.007'))<Q('.145')
    print('ALL EXACT SCALAR CHECKS PASSED')
if __name__=='__main__': test()
