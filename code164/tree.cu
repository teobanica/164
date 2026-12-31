// Optional exact CUDA census of the first eight levels. No floating point tests.
#include <cstdio>
#include <cuda_runtime.h>
#define SAFE(z) do{cudaError_t e=(z);if(e!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(e));return 1;}}while(0)
using I=long long;
__device__ __constant__ int fall[9][9]={
 {1},{0,1},{0,-1,1},{0,2,-3,1},{0,-6,11,-6,1},{0,24,-50,35,-10,1},
 {0,-120,274,-225,85,-15,1},{0,720,-1764,1624,-735,175,-21,1},
 {0,-5040,13068,-13132,6769,-1960,322,-28,1}};
__device__ __constant__ int power[9][9]={
 {1},{0,1},{8,0,1},{0,12,0,1},{96,0,16,0,1},{0,160,0,20,0,1},
 {1280,0,240,0,24,0,1},{0,2240,0,336,0,28,0,1},{17920,0,3584,0,448,0,32,0,1}};
template<int H> __device__ I det(const I* a,int mask,int d){
  if constexpr(H==0)return 1;
  else{
    I s=0;int sign=1; const int full=mask;
    while(mask){
      int j=__ffs(mask)-1;
      s+=sign*a[d+j]*det<H-1>(a,full^(1<<j),d+1);
      mask^=1<<j; sign=-sign;
    }
    return s;
  }
}
__device__ bool extend(int i,unsigned u,I *b,I *m){
   int mod=1<<(i-__popc(i));
   I c=0,h=0;
   for(int k=0;k<i;k++){c+=power[i][k]*b[k];h+=fall[i][k]*m[k];}
   b[i]=(I)u*mod-(2<<i)+((-c-h)&(mod-1));
   m[i]=c+b[i];
   return b[i]>-(2<<i) && m[i]>-(1<<(2*i)) && m[i]<(1<<(2*i));
}
__global__ void enumerate(unsigned* stats){
   unsigned u=blockIdx.x*blockDim.x+threadIdx.x;
   I b[9]={1},m[9]={1},a[9];
   for(int i=1;i<=7;i++){
     unsigned bits=2+__popc(i);
     if(!extend(i,u&((1u<<bits)-1),b,m))return;
     u>>=bits;
   }
   for(int s=-1;s<=1;s+=2){
     for(int j=0;j<=6;j++)a[j]=4*m[j]+s*m[j+1];
     if(a[0]<=0||det<2>(a,3,0)<=0||det<3>(a,7,0)<=0||det<4>(a,15,0)<=0)return;
   }
   int count=0;
   for(int v=0;v<8;v++){
      if(!extend(8,v,b,m))continue;
      for(int j=0;j<=6;j++)a[j]=16*m[j]-m[j+2];
      if(det<4>(a,15,0)>0&&det<5>(m,31,0)>0)count++;
   }
   atomicAdd(stats+count,1u);
}
int main(){
  cudaDeviceProp p; int rt,dr;
  SAFE(cudaGetDeviceProperties(&p,0));SAFE(cudaRuntimeGetVersion(&rt));SAFE(cudaDriverGetVersion(&dr));
  unsigned row[9],*buf;
  SAFE(cudaMalloc(&buf,sizeof(row)));SAFE(cudaMemset(buf,0,sizeof(row)));
  enumerate<<<1<<19,128>>>(buf);
  SAFE(cudaGetLastError());SAFE(cudaDeviceSynchronize());
  SAFE(cudaMemcpy(row,buf,sizeof(row),cudaMemcpyDeviceToHost));SAFE(cudaFree(buf));
  printf("{\"backend\":\"cuda\",\"gpu\":\"%s\",\"runtime\":%d,\"driver\":%d,\"threads\":128,\"blocks\":524288,\"extension_counts\":[",p.name,rt,dr);
  for(int i=0;i<9;i++)printf("%s%u",i?",":"",row[i]);
  puts("]}");
}
