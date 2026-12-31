// Norm-one symmetric path. Compile with g++ -O3 -std=c++17 long.cpp -lgmpxx -lgmp
#include <gmpxx.h>
#include <cstdio>
#include <iostream>
#include <vector>
#include <cassert>
#include <algorithm>
using Z=mpz_class;
using namespace std;
#ifdef NDEBUG
#error Run with assertions enabled
#endif
int main(int argc,char **argv){
  int N=argc>1 ? stoi(argv[1]) : 16900;
  assert(N>=1 && N<=32767);
  const int p=256;
  const Z D=Z(1)<<p,D2=D*D;
  vector<Z> v(N+1),u(N+1),w(N+1),F(N+1),U(N+1),C(N+1);
  u[0]=1;
  F[0]=U[0]=C[0]=D;
  Z E=0,H=D,lo=D2,hi=D,mod,add,pred,r,G,val,t,sz,hn,er;
  const int W=2*N+2;
  for(int n=1;n<=N;n++){
    // V[n,j]=L((x^2)(x^2-1)...(x^2-(n-j-1)^2) P_{2j}).
    w[0]=0;
    for(int j=0;j<n;j++){
      int i=n-j-1;auto &z=w[j+1];
      z=w[j];
      if(i>=3)mpz_addmul_ui(z.get_mpz_t(),u[j].get_mpz_t(),i*i-8);
      else mpz_submul_ui(z.get_mpz_t(),u[j].get_mpz_t(),8-i*i);
      if(j>0)mpz_submul_ui(z.get_mpz_t(),v[j-1].get_mpz_t(),(j==1)?32:16);
    }
    // Adding the same constant to this row imposes the local congruence.
    int k=2*n-__builtin_popcount(n);
    mod=Z(1)<<k;
    mpz_fdiv_r_2exp(r.get_mpz_t(),w[n].get_mpz_t(),k);
    pred=0;
    for(int j=1;j<n;j++)mpz_submul(pred.get_mpz_t(),F[j].get_mpz_t(),C[n-j].get_mpz_t());
    val=r+mod*((((pred<<(2*n+1))-r*D2+(Z(1)<<(k+2*p-1)))>>(k+2*p)));
    add=val-w[n];
    assert(mpz_divisible_2exp_p(add.get_mpz_t(),k));
    for(int j=0;j<=n;j++){
      w[j]+=add;
      mpz_fdiv_r_2exp(w[j].get_mpz_t(),w[j].get_mpz_t(),W);
    }
    v.swap(u);u.swap(w);
    // Fixed point reflection coefficients, with a posteriori bounds.
    C[n]=(val*D)>>(2*n+1);
    assert(abs(val)<=(Z(1)<<(2*n+1)));
    t=C[n]*D-pred;
    mpz_fdiv_q(G.get_mpz_t(),t.get_mpz_t(),H.get_mpz_t());
    if(abs(G)>=D){
      // Nearest grid point to the truncated prediction in exact arithmetic.
      // Bound |t|-h for every choice by using the rounded prediction error twice.
      Z delta=abs((val*D2)-(pred<<(2*n+1)));
      assert(2*delta<=mod*D2);
      Z hprev=0;
      for(int j=0;j<n;j++)
        mpz_addmul(hprev.get_mpz_t(),F[j].get_mpz_t(),C[j].get_mpz_t());
      Z margin=((delta>>(2*n+1))-hprev-2*hi)*D-2*hi*E;
      if (margin<=0) {cout<<"inconclusive "<<n<<endl; return 2;}
      cout<<"no_extension "<<n<<" lower_millionths "<<margin*1000000/(D2*D)<<endl;
      assert(n==16900);
      return 0;
    }
    U[n]=-G; sz=D+abs(G);
    for(int j=1;j<n;j++){
      U[j]=F[j]-((G*F[n-j])>>p);
      sz+=abs(U[j]);
    }
    F.swap(U);
    hn=0; er=0;
    for(int j=0;j<=n;j++){
      mpz_addmul(hn.get_mpz_t(),F[j].get_mpz_t(),C[j].get_mpz_t());
      mpz_addmul(er.get_mpz_t(),F[j].get_mpz_t(),C[n-j].get_mpz_t());
    }
    E+=((abs(G)*E+D-1)>>p)+n*D;
    if(E<abs(er)+sz)E=abs(er)+sz;
    H=hn>>p;
    if(hn-sz<lo)lo=hn-sz;
    if(sz>hi)hi=sz;
    if((n&(n+1))==0 || n==N || n==16899){
      cout<<n<<" "<<lo*1000000/D2<<" "<<(hi+D-1)/D<<" "<<(2*p-int(mpz_sizeinbase(E.get_mpz_t(),2)))<<endl;
    }
    assert(lo*D>2*hi*E*(n+1));
    if (n<=8191) { assert(2*lo>D2 && hi<56*D && E<(Z(1)<<(2*p-190))); }
  }
}
