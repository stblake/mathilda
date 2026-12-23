from fractions import Fraction as F
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ns = {}
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rkf78.py')).read().split("check(A, b7")[0], ns)
A78, c78, b7, b8 = ns['A'], ns['c'], ns['b7'], ns['b8']
def fr(x): x=F(x); return '{%d,%d}' % (x.numerator, x.denominator)
def emit(name, c, A, b, bh):
    s=len(c)
    out=[]
    out.append('static const long %s_C[%d][2] = { %s };' % (name, s, ', '.join(fr(x) for x in c)))
    rows=[]
    for i in range(s):
        rows.append('    ' + ', '.join(fr(A[i][j]) if j < len(A[i]) else '{0,1}' for j in range(s)))
    out.append('static const long %s_A[%d][2] = {\n%s };' % (name, s*s, ',\n'.join(rows)))
    out.append('static const long %s_B[%d][2] = { %s };' % (name, s, ', '.join(fr(x) for x in b)))
    if bh is not None:
        e=[F(b[i])-F(bh[i]) for i in range(s)]
        out.append('static const long %s_E[%d][2] = { %s };' % (name, s, ', '.join(fr(x) for x in e)))
    return '\n'.join(out)
Z=F(0)
print(emit('EU', [Z], [[Z]], [F(1)], None))
print(emit('MP', [Z,F(1,2)], [[Z,Z],[F(1,2),Z]], [Z,F(1)], None))
print(emit('RK4', [Z,F(1,2),F(1,2),F(1)], [[Z]*4,[F(1,2),Z,Z,Z],[Z,F(1,2),Z,Z],[Z,Z,F(1),Z]], [F(1,6),F(1,3),F(1,3),F(1,6)], None))
print(emit('HE21', [Z,F(1)], [[Z,Z],[F(1),Z]], [F(1,2),F(1,2)], [F(1),Z]))
A=[[F(0)]*4 for _ in range(4)]; A[1][0]=F(1,2); A[2][1]=F(3,4); A[3][0]=F(2,9);A[3][1]=F(1,3);A[3][2]=F(4,9)
BSA = A
print(emit('BS32', [Z,F(1,2),F(3,4),F(1)], A, [F(2,9),F(1,3),F(4,9),Z], [F(7,24),F(1,4),F(1,3),F(1,8)]))
DP_C=[Z,F(1,5),F(3,10),F(4,5),F(8,9),F(1),F(1)]
DPA=[[],[F(1,5)],[F(3,40),F(9,40)],[F(44,45),F(-56,15),F(32,9)],[F(19372,6561),F(-25360,2187),F(64448,6561),F(-212,729)],
 [F(9017,3168),F(-355,33),F(46732,5247),F(49,176),F(-5103,18656)],[F(35,384),Z,F(500,1113),F(125,192),F(-2187,6784),F(11,84)]]
DPA=[r+[Z]*(7-len(r)) for r in DPA]
DPB=[F(35,384),Z,F(500,1113),F(125,192),F(-2187,6784),F(11,84),Z]
DPBH=[F(5179,57600),Z,F(7571,16695),F(393,640),F(-92097,339200),F(187,2100),F(1,40)]
from ordercheck import check
import contextlib
with contextlib.redirect_stdout(sys.stderr):
    check(DPA,DPB,DP_C,5,'DP5'); check(DPA,DPBH,DP_C,4,'DP4')
    check(A78,b8,c78,8,'RKF8'); check(A78,b7,c78,7,'RKF7')
    check([[Z,Z],[F(1),Z]],[F(1,2),F(1,2)],[Z,F(1)],2,'HE2'); check([[Z,Z],[F(1),Z]],[F(1),Z],[Z,F(1)],1,'HE1')
    check(BSA,[F(2,9),F(1,3),F(4,9),Z],[Z,F(1,2),F(3,4),F(1)],3,'BS3')
    check(BSA,[F(7,24),F(1,4),F(1,3),F(1,8)],[Z,F(1,2),F(3,4),F(1)],2,'BS2')
    check([[Z]*4,[F(1,2),Z,Z,Z],[Z,F(1,2),Z,Z],[Z,Z,F(1),Z]],[F(1,6),F(1,3),F(1,3),F(1,6)],[Z,F(1,2),F(1,2),F(1)],4,'RK4')
    check([[Z,Z],[F(1,2),Z]],[Z,F(1)],[Z,F(1,2)],2,'Midpoint')
print(emit('DP54', DP_C, DPA, DPB, DPBH))
print(emit('RKF87', c78, A78, b8, b7))
print(emit('RKF78', c78, A78, b7, b8))
