"""Fresh check from the recurrence alone. Run python -B -S GammaC/audit_small.py."""
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
from fractions import Fraction as F
from math import comb

rows = [[1],[1,1]]
def X(m,k):
    if k < 0 or k > m:
        return 0
    return rows[m][k]
for m in range(2,16):
    rows.append([(k+1)*X(m-1,k)+(m+1-k)*X(m-1,k-1)+(m+1)*X(m-2,k-1)
                 for k in range(m+1)])
    assert rows[m] == rows[m][::-1]

q,c = F(33,20),F(3,2)
r = [c*(q**k-1) for k in range(16)]
A = [(X(m,1)-r[m])*r[m-1]-X(m,2) for m in range(2,8)]
assert [int(x) for x in A] == [3,19,55,111,180,368]
assert A[-1]>q*A[-2]
h=q-1
dlow = (4*c/q)*(2*q)**6*q**2-9*3**6*(3-q)**2-c**2/q*q**12*(q*h)**2
dlow -= F(419,4)*h*h+62*h+4
assert dlow > 100
print("p=2, A2..A7 floors:",*[int(x) for x in A])
print("second-difference lower bound:",dlow)

r = list(map(F,[0,"1/10","2/3",2,"17/4",8,14])) + [24*F(11,8)**k for k in range(9)]
assert all(3*r[k]>=4*r[k-1] for k in range(2,16))
for m in range(2,9):
    s=(X(m,1)-r[m])*r[m-1]/X(m,2)
    assert 0<s<F(3,4)
    if m == 2:
        assert s==F(19,30)
        continue
    t=X(m,3)/(X(m,2)*r[m-2])
    assert F(".47")<t<F(".55") and s+t<F("1.08")
    if m>=4:
        u=X(m,4)/(X(m,2)*r[m-2]*r[m-3])
        if m<=5:
            assert s+t<F("1.06") and u>F(".09")
        else:
            assert u>F(".11")
    if m>=5:
        v=X(m,5)/(X(m,4)*r[m-4])
        assert v<F("1/5")
print("p=3 first rows: ok")
B = [X(m,2)-(X(m,1)-r[m])*r[m-1]-X(m,3)/r[m-2] for m in range(9,14)]
b = F(3,2)
initial = [int(x) for x in B]
assert initial == [5192,16781,52697,175936,634230]
lower = []
for k in range(5):
    y = 0
    for j in range(k+1):
        a=comb(k,j)*(-b)**(k-j)
        y+=a*(initial[j]+int(a<0))
    lower.append(y)
assert all(x>z for x,z in zip(lower,[5100,8900,14000,34000,89000]))
print("p=3 initial differences lower bounds:",*lower)
v=1-F(31,33)**5-F(".382")*F(5,6)**5-F(".006")*95/3**5-F(".074")
assert v>F(".038")
print("p=3 normalized fifth-difference lower bound:",v)
