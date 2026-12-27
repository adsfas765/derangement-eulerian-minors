"""Optional arithmetic audit of the manuscript. The paper proof uses no row certificate."""
from fractions import Fraction as Q
from math import comb
def X(m,k):
    n=m+2
    def J(s):
        # [v^s] sum_{l>=0} v^l (l-(l+1)v)^n
        return sum(comb(n,s-l)*l**(n-s+l)*(-l-1)**(s-l) for l in range(s+1))
    return J(k+1)-J(k)
def direct(m):
    n=m+2
    return (2**n-2*n-1,3**n-(3*n+2)*2**(n-1)+2*n*n,
            4**n-(4*n+3)*3**(n-1)+(9*n*n+3*n)*2**(n-3)-Q(2,3)*n*(n-1)*(2*n-1))
def test(flag,*issue):
    if not flag: raise ArithmeticError(issue)
def first():
    c,q=Q(3,2),Q(33,20)
    h=q-1
    r=lambda k:c*(q**k-1)
    a=[]
    for m in range(2,8):
        z=(X(m,1)-r(m))*r(m-1)-X(m,2)
        rhs=4*c/q*(2*q)**m-9*3**m-c*c/q*(q*q)**m+(6*m+10)*2**m
        rhs+=(c*c+(c/q)*(c-2*m-5))*q**m-2*m*m-5*m-Q(11,4)
        test(z==rhs,'expansion p2',m)
        a.append(z)
    test([int(z) for z in a]==[3,19,55,111,180,368] and all(z%1 for z in a),'base p2')
    test(368>181*q and Q(9,4)*h<q,'ratio p2')
    k=2
    low=4*c/q*(2*q)**6*q**k-9*3**6*(3-q)**k-c*c/q*(q*q)**6*(q*h)**k
    low-=h**k*(Q(419,4)+31*k/h+2*k*(k-1)/(h*h))
    test(low>100,'lower p2')
    print('p=2 base floors',*[int(z) for z in a],'k2 bound floor',int(low))
def second():
    q=Q(11,8)
    r=[Q(k) for k in (0,Q(1,10),Q(2,3),2,Q(17,4),8,14)]+[24*q**h for h in range(7)]
    test(all(3*y>=4*x for x,y in zip(r,r[1:])) and q<Q(7,5),'ratio p3')
    for m in range(2,9):
        x,y,z=direct(m)
        s=(x-r[m])*r[m-1]/y
        if m==2:
            test(s==Q(19,30),'p3 s2')
            continue
        t=z/(y*r[m-2])
        test(Q('.47')<t<Q('.55') and s>0 and s+t<Q('1.08'),'p3 st',m)
        if m>=4:
            w=X(m,4)/(y*r[m-2]*r[m-3])
            test((s+t<Q('1.06') and w>Q('.09')) if m<6 else w>Q('.11'),'p3 u',m)
        if m>=5: test(5*X(m,5)<X(m,4)*r[m-4],'p3 v',m)
    test(X(8,4)==607009==10*53833+9*7631,'p3 central')
    print('p=3 initial inequalities verified')
    test(1-Q(35,2)*Q(2,3)**11>Q('.79') and 2*33*2**11<Q('.79')*3**11,'p3 s large')
    b=Q(3,2)
    floors=[5192,16781,52697,175936,634230]
    for l in range(5):
        m,n=9+l,11+l
        x,y,z=direct(m)
        B=y-(x-r[m])*r[m-1]-z/r[m-2]
        test((x,y,z)==tuple(X(m,k) for k in range(1,4)),'coefficients',m)
        e=2*n*n+33*(2*n+1)*q**l-Q(2**8,24)*(9*n*n+3*n)*Q(16,11)**l
        e+=Q(1,36)*n*(n-1)*(2*n-1)*Q(8,11)**l
        rhs=3**(l+11)-Q(4**11,24)*Q(32,11)**l-33*2**11*Q(11,4)**l-(35+3*l)*2**(10+l)
        rhs+=Q(3**10,24)*(47+4*l)*Q(24,11)**l+Q(33*363,8)*Q(121,64)**l+e
        test(B==rhs and int(B)==floors[l],'p3 B',l)
    bounds=[sum(comb(k,i)*(-b)**(k-i)*(floors[i]+((k-i)%2)) for i in range(k+1)) for k in range(5)]
    test(all(x>y for x,y in zip(bounds,(5100,8900,14000,34000,89000))),'p3 B lower')
    print('p=3 B lower using integer parts',*[str(z) for z in bounds])
    polys=(lambda n:2*n*n,lambda n:33*(2*n+1),lambda n:Q(2**8,24)*(9*n*n+3*n),lambda n:Q(1,36)*n*(n-1)*(2*n-1))
    values=[max(abs(sum(comb(i,j)*(-1)**(i-j)*f(11+j) for j in range(i+1))) for i in range(4)) for f in polys]
    test(values==[242,759,11968,Q(2310,36)] and sum(values)<Q('.074')*3**11,'error')
    test(4**11<24*3**11 and 33*2**11<Q('.382')*3**11 and 2**10<Q('.006')*3**11,'p3 constants')
    k=5
    bound=1-Q(31,33)**k-Q('.382')*Q(5,6)**k-Q('.006')*(35+12*k)/3**k-Q('.074')
    test(bound>Q('.038'),'p3 delta bound')
    print('p=3 k5 lower floor/10000',int(bound*10000))
if __name__=='__main__':
    first()
    second()
