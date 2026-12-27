"""Independent rational audit of scalar margins in the manuscript."""
from fractions import Fraction as Q
from math import factorial

def test(name,*facts):
    for i,v in enumerate(facts,1):
        if not v: raise ArithmeticError((name,i))
    print('PASS',name,len(facts))

def ex_lo(x, n=48):
    # x nonnegative. Last retained term has index n.
    if x<0: raise ValueError(x)
    return sum(x**j/Q(factorial(j)) for j in range(n+1))

def ex_hi(x,n=48):
    if not 0<=x<n+2: raise ValueError(x)
    return ex_lo(x,n)+x**(n+1)/factorial(n+1)/(1-Q(x,n+2))

def atan_rec(q):
    terms=[Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(8)]
    return sum(terms),sum(terms[:-1])

def run():
    l5,h5=atan_rec(5)
    l239,h239=atan_rec(239)
    l,h=Q('3.14'),Q(22,7)
    test('Machin',16*l5-4*h239>l,16*h5-4*l239<h)
    test('A at x=20,30',
         l*l*(Q(1,3)-h*h/2000)>Q('3.2'),
         h*h/(3*(1-h*h/1200))<Q('3.4'),
         Q('3.2')-Q('.003')*h*h/20>3,
         Q('3.4')+h*h/160<4,
         Q('1.2')+Q('.9')*h/20<Q('1.4'),
         Q('1.2')+Q('.9')*h/30<Q('1.3'),
         Q('.4')*h*h/(1-(Q('.4')*h/20)**2/2)<5,
         l*l/(2*(1+h*h/400))>1, h*h/2<5)
    test('inverse coordinates',
         ex_lo(Q('3.22'))>25,
         (Q('3.22')+Q('.2'))/25+Q(5,625)<Q('.2'),
         ex_hi(Q('3.36'))<29<ex_lo(Q('3.368')),
         (Q('3.368')+Q('.4'))/29<Q('.13'),
         ex_hi(Q('3.68'))<40<ex_lo(Q('3.69')),
         (Q('3.69')+Q('.15'))/40+Q(5,1600)<Q('.15'))
    u=Q('2.82')
    test('peak mean and variance',
         Q('2.8')/(Q('2.9')*29)<Q('.034'),
         Q('2.8')/(1-Q('2.8')/841)<u,
         (1+Q('2.8')/841)/Q('2.9')<Q('.347'),
         u/841<Q('.004'),
         Q('.36')-2*Q('2.9')*u*Q('.347')/29-Q('2.36')*u/841>0)
    test('root signs and translations',
         (u*Q('1.13')-3/Q('1.13'))*Q('.347')<Q('.2'),
         (u*Q('1.13')+4)/29<Q('.25'),
         Q('1.02')/(1-Q('1.02')/32)+Q(5,32)+4/ex_lo(Q(29))<Q('1.3'),
         Q('.25')+Q('1.3')/32<Q('.35'),
         Q(5,31)+Q('1.3')*(1+(Q('.1')+Q(4,31))/32)<Q('1.5'),
         Q('.034')*ex_hi(Q('1.5'))<1-Q('.034'),
         ex_lo(Q(4))>Q('.347')*29)
    test('Poisson',
         Q(15,4)**2>14,(Q(15,4)+1)**2/(20*Q('31.36'))<Q('.04'),
         Q('.347')*29/ex_lo(Q(29))<Q('.0009'),
         ex_hi(Q('.0009'))<Q('1.001'))
    q=Q(1,10)
    test('adjacent and remote shifts',
         1+Q('2.9')/3-Q('.7')*Q('1.004')*Q(10,9)**2>0,
         (Q('2.9')+2*q)*(Q(1,2)-q/3)-Q('.7')*Q('1.004')*q>Q('1.37'),
         1/ex_lo(Q('.41'))+1/ex_lo(Q('2.41'))<Q('.754'),
         1/ex_lo(Q('1.8'))+1/ex_lo(Q('1.02'))<Q('.754'),
         ex_lo(Q('2.31'))>Q('.347')*29,
         Q('.7')*(2+Q('2.31'))/Q('31.36')<Q('.1'),
         Q('1.305')*3/Q('1.3')-Q('1.04')>Q('1.8'),
         2/ex_lo(Q('5.4'))/(1-1/ex_lo(Q('1.8')))<Q('.011'),
         Q('1.001')*(Q('.754')+Q('.011'))/Q('.96')+Q('.001')<Q('.81'))
    test('variable threshold',
         2/Q('2.9')<Q('.69'),
         ex_lo(Q('3.4'))>Q('.69')*40, Q('.96')/Q('2.9')>Q('.331'),
         Q('.5')*Q('1.5')-Q('.325')*Q('1.5')**2/2>Q('.384'),
         ex_lo(Q('4.36'))>10,ex_lo(Q('.175'))*Q('.84')>1,
         Q('.331')*Q('.9')-Q('.25')+(Q('.081')*Q('3.68')-Q('.331')*Q('.175')-Q('.575'))/40>Q('.039'),
         Q('.12')*Q('.039')-Q('.02')/40-Q('.1625')*Q('.04')**2>Q('.0039'),
         Q('.0039')*40**2>Q('.36'))
if __name__=='__main__': run()
