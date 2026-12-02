"""Build NL_13(36) using only the field of order 11 and the 3 by 3 rook graph."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
SQUARES = (1, 3, 4, 5, 9)
STARTER = ((11, 0), *((x, (6*x)%11) for x in SQUARES))

def transversal(x):
    if x==0:return 11
    if x==11:return 0
    return (-x if x in SQUARES else 2*x)%11

def shift(x, a):
    return (x+a)%11 if x<11 else 11

def local():
    n=12
    sign=np.array([1 if x in SQUARES or x==11 else -1 for x in range(n)],dtype=np.int32)
    H=np.ones((n,n,n,n),dtype=np.int32)
    factor=np.full((n,n),-1)
    for a in range(11):
        h=sign[[shift(x,-a) for x in range(n)]]
        for i,j in STARTER:
            u,v=shift(i,a),shift(j,a)
            assert u!=v and factor[u,v]==-1
            factor[u,v]=factor[v,u]=a
            H[u,:,v,:]=H[v,:,u,:]=np.outer(h,h)
    H=H.reshape(144,144)
    assert np.array_equal(H@H,144*np.eye(144,dtype=int))
    D=(H<0).astype(np.int32)
    third=np.full(144,-1)
    for i in range(n):third[12*i+i]=11
    for a in range(11):
        for i in range(n):
            j=transversal(i)
            z=12*shift(i,a)+shift(j,a)
            assert third[z]==-1
            third[z]=a
    assert np.bincount(third).tolist()==[12]*12
    z=np.arange(144);eye=np.eye(144,dtype=bool)
    def relation(labels):
        return ((labels[:,None]==labels)&~eye).astype(np.int32)
    R,C,T=map(relation,(z//12,z%12,third))
    assert np.all(T<=D) and not np.any((R+C)*D)
    F=R+C+T
    X=D-T
    Y=1-eye.astype(np.int32)-D-R-C
    for a,k,l,m in [(F,33,12,6),(X,55,22,20),(Y,55,22,20)]:
        assert set(np.unique(a))=={0,1} and np.all(a.sum(1)==k)
        assert np.array_equal(a@a,(k-m)*eye+(l-m)*a+m)
    return F,X,Y

def write_g6(A,path):
    u=len(A)
    bits=A[np.tril_indices(u,-1)]
    bits=np.pad(bits,(0,(-len(bits))%6))
    data=(bits.reshape(-1,6)@np.array([32,16,8,4,2,1])+63).astype(np.uint8)
    assert 63<=u<=258047
    header=bytes([126,63+(u>>12),63+((u>>6)&63),63+(u&63)])
    path.write_bytes(header+data.tobytes()+b'\n')

def main():
    F,X,Y=local()
    z=np.arange(9);I=np.eye(9,dtype=np.int32);J=np.ones((9,9),dtype=np.int32)
    rook=((z//3)[:,None]==z//3)|((z%3)[:,None]==z%3)
    P=rook.astype(np.int32)-I
    Q=J-I-P
    U=np.eye(144,dtype=np.int32)
    A=np.kron(F,I)+np.kron(X+U,P)+np.kron(Y+U,Q)
    assert np.array_equal(A,A.T) and not np.any(A.diagonal()) and np.all(A.sum(1)==481)
    # float64 sums of at most 1296 binary products are exact.
    Z=A.astype(np.float64)
    assert np.array_equal(Z@Z,299*np.eye(len(A))-10*A+182)
    write_g6(A,HERE/'srg1296_481_172_182.g6')
    print('Full adjacency identity verified for (1296,481,172,182).')

if __name__=='__main__':main()
