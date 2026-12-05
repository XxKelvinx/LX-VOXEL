#include <immintrin.h>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <vector>
#include <chrono>
#include <cstring>
using V=__m256;
using I=__m256i;
static inline V load(const float* p) {return _mm256_load_ps(p);}
static inline V ab(V a){return _mm256_andnot_ps(_mm256_set1_ps(-0.f),a);}
static inline V neg(V a){return _mm256_xor_ps(a,_mm256_set1_ps(-0.f));}
static inline V rn(V a){return _mm256_round_ps(a,_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);}
static inline V fm(V a,V b,V c){return _mm256_fmadd_ps(a,b,c);}
static inline V mn(V a,V b){return _mm256_min_ps(a,b);}
static inline V choose(V a,V b,V cond){return _mm256_blendv_ps(a,b,cond);}
static inline V zeros(){return _mm256_setzero_ps();}
static void fwht(float w[64]){for(int k=1;k<64;k<<=1)for(int i=0;i<64;i+=2*k)for(int j=0;j<k;j++){float u=w[i+j],v=w[i+j+k];w[i+j]=u+v;w[i+j+k]=u-v;}}
static uint64_t rm1(int a){uint64_t c=0;for(int i=0;i<64;i++){int bit=a&1;for(int k=0;k<6;k++)bit^=((a>>(k+1))&(i>>k)&1);c|=uint64_t(bit)<<i;}return c;}
static const std::array<uint64_t,128> rmtab=[](){std::array<uint64_t,128> t{};for(int i=0;i<128;i++)t[i]=rm1(i);return t;}();
#include "quant/bw64_perm_table.hpp"
static const auto& perm=lx_bw64_perm;

template<int M,int R>
static inline void rmdec(const V *in,V *out){
 constexpr int N=1<<M;
 if constexpr(R==0){ V s=zeros();for(int i=0;i<N;i++)s=_mm256_add_ps(s,in[i]);V b=_mm256_cmp_ps(s,zeros(),_CMP_LT_OQ);for(int i=0;i<N;i++)out[i]=b; }
 else if constexpr(R>=M){for(int i=0;i<N;i++)out[i]=_mm256_cmp_ps(in[i],zeros(),_CMP_LT_OQ);}
 else {
 constexpr int H=N/2;
 V lv[H],lu[H],v[H],u[H];
 for(int i=0;i<H;i++){
   V a=in[i],b=in[i+H];
   lv[i]=_mm256_xor_ps(mn(ab(a),ab(b)),_mm256_and_ps(_mm256_xor_ps(a,b),_mm256_set1_ps(-0.f)));
 }
 rmdec<M-1,R-1>(lv,v);
 for(int i=0;i<H;i++) lu[i]=_mm256_add_ps(in[i],_mm256_xor_ps(in[i+H],_mm256_and_ps(v[i],_mm256_set1_ps(-0.f))));
 rmdec<M-1,R>(lu,u);
 for(int i=0;i<H;i++){out[i]=u[i];out[i+H]=_mm256_xor_ps(u[i],v[i]);}
 }
}

struct FastSimd{
 int outer=16,inner=4,forcedPerm=-1,forcedBatch=-1, mode=0;float earlyExitLimit=23.1f;
 // weights constant per coordinate, positive. nullptr uniform
 float quant(const float *y,const float *weight=nullptr,float* out=nullptr){
  alignas(32) float score[64];
  for(int i=0;i<64;i++){
    float r=y[i]-2.f*nearbyintf(y[i]*.5f);
    score[i]=(1.f-2.f*fabsf(r))*(weight?weight[i]:1.f);
  }
  fwht(score);
  // One of the +/- RM(1,6) affine complements must dominate the other.
  // Top-16 always lie among the 64 non-positive signed FWHT scores.
  struct Cand{float val;uint8_t id;}; Cand cs[64];
  for(int i=0;i<64;i++){const float v=score[i];cs[i]={-fabsf(v),uint8_t(2*i+(v<0))};}
  const int oc=std::max(8,std::min(64,((outer+7)/8)*8));
  auto order=[](Cand a,Cand b){return a.val<b.val;};
  if(oc<64)std::nth_element(cs,cs+oc,cs+64,order);
  std::sort(cs,cs+oc,order);
  V best=_mm256_set1_ps(1e30f);
  uint64_t bestc1[8]={},bestc3[8]={};
  float bestglobal=1e30f;uint64_t globalc1=0,globalc3=0;int bestOuter=0,bestInner=0,bestLane=0;
  alignas(32) float bestvals[8];
  const V quarter=_mm256_set1_ps(.25f), four=_mm256_set1_ps(4.f), two=_mm256_set1_ps(2.f), sixteen=_mm256_set1_ps(16.f), one=_mm256_set1_ps(1.f);
  const I parityMask=_mm256_set1_epi32(1);
  static constexpr int settings[5][2][4]={
 {{0,1,2,3},{0,1,0,0}}, // original
 {{32,7,21,0},{17,46,0,0}}, // new 3+2
 {{19,48,18,4},{71,0,0,0}}, // new 4+1
 {{48,55,51,30},{46,17,0,0}}, // new 4+2
 {{51,60,1,33},{25,0,0,0}} // new 4+1 early tuned
 };
 const int useMode=(weight && mode==3)?0:mode;
 const int* bestperms0=settings[useMode][0]; const int* bestperms1=settings[useMode][1];
  for(int o=0;o<oc;o+=8){
    if(forcedBatch>=0 && o!=forcedBatch)continue;
    // Fast-path: skip lower-ranked RM(1,6) cosets when first batch is already excellent.
    if(o>0 && forcedBatch<0 && weight==nullptr && bestglobal<earlyExitLimit)break;
    uint64_t code[8];for(int k=0;k<8;k++)code[k]=rmtab[cs[o+k].id];
    V llr[64];V e0[64],e1[64],p0[64],p1[64];I par0[64],par1[64];
    for(int i=0;i<64;i++){
      const I kbits=_mm256_setr_epi32(int((code[0]>>i)&1),int((code[1]>>i)&1),int((code[2]>>i)&1),int((code[3]>>i)&1),int((code[4]>>i)&1),int((code[5]>>i)&1),int((code[6]>>i)&1),int((code[7]>>i)&1));
      V c1=_mm256_cvtepi32_ps(kbits);V yi=_mm256_set1_ps(y[i]);V wi=_mm256_set1_ps(weight?weight[i]:1.f);
      V z0=_mm256_mul_ps(_mm256_sub_ps(yi,c1),quarter), z1=_mm256_mul_ps(_mm256_sub_ps(_mm256_sub_ps(yi,c1),two),quarter);
      V n0=rn(z0),n1=rn(z1);
      par0[i]=_mm256_and_si256(_mm256_cvtps_epi32(n0),parityMask);
      par1[i]=_mm256_and_si256(_mm256_cvtps_epi32(n1),parityMask);
      V r0=_mm256_mul_ps(_mm256_sub_ps(z0,n0),four),r1=_mm256_mul_ps(_mm256_sub_ps(z1,n1),four);
      V c0=_mm256_mul_ps(_mm256_mul_ps(r0,r0),wi),c1cost=_mm256_mul_ps(_mm256_mul_ps(r1,r1),wi);
      e0[i]=c0;e1[i]=c1cost;
      p0[i]=_mm256_mul_ps(_mm256_mul_ps(_mm256_sub_ps(one,_mm256_mul_ps(two,ab(_mm256_sub_ps(z0,n0)))),sixteen),wi);
      p1[i]=_mm256_mul_ps(_mm256_mul_ps(_mm256_sub_ps(one,_mm256_mul_ps(two,ab(_mm256_sub_ps(z1,n1)))),sixteen),wi);
      llr[i]=_mm256_sub_ps(c1cost,c0);
    }
    const int nperm=forcedPerm>=0?1:(o==0?(mode==1?3:4):((mode==2||mode==4)?1:2)); const int* picks=o==0?bestperms0:bestperms1;
    for(int slot=0;slot<nperm;slot++){int k=forcedPerm>=0?forcedPerm:picks[slot];
      V in[64],bits[64],got[64];
      const auto &indices=perm[k];
      for(int i=0;i<64;i++)in[i]=llr[indices[i]];
      rmdec<6,3>(in,bits);
      for(int i=0;i<64;i++)got[indices[i]]=bits[i];
      V sum=zeros(),pen=_mm256_set1_ps(1e30f);I parity=_mm256_setzero_si256();
      for(int i=0;i<64;i++){
         V mask=got[i];
         sum=_mm256_add_ps(sum,choose(e0[i],e1[i],mask));
         pen=mn(pen,choose(p0[i],p1[i],mask));
         parity=_mm256_xor_si256(parity,_mm256_castps_si256(choose(_mm256_castsi256_ps(par0[i]),_mm256_castsi256_ps(par1[i]),mask)));
      }
      V vpen=_mm256_castsi256_ps(_mm256_cmpgt_epi32(parity,_mm256_setzero_si256()));
      V dist=_mm256_add_ps(sum,choose(zeros(),pen,vpen));
      alignas(32) float vals[8]; _mm256_store_ps(vals,dist);
      int win=-1;
      for(int j=0;j<8;j++) if(vals[j]<bestglobal){bestglobal=vals[j];win=j;}
      if(win>=0) {
        globalc1=code[win];uint64_t cc3=0;
        for(int ii=0;ii<64;ii++) cc3|=uint64_t((_mm256_movemask_ps(got[ii])>>win)&1)<<ii;
        globalc3=cc3;
      }
    }
  }
  if(out){
    // Reconstruct only the winning codeword instead of extracting 64 bits
    // every time an intermediate candidate temporarily improves the score.
    int parity=0,imin=0;float bestp=1e30f;
    for(int i=0;i<64;i++){
       float z=(y[i]-float((globalc1>>i&1)+2*(globalc3>>i&1)))*.25f;
       float n=nearbyintf(z);float delta=z-n;parity^=((int)n&1);
       float pen=(16.f-32.f*fabsf(delta))*(weight?weight[i]:1.f);
       if(pen<bestp){bestp=pen;imin=i;}
       out[i]=float((globalc1>>i&1)+2*(globalc3>>i&1))+4*n;
    }
    if(parity)out[imin]+=(y[imin]>=out[imin]?4.f:-4.f);
  }
  return bestglobal;
 }
};


extern "C" float lx_bw64_r6_quant_avx2(const float* y, const float* weights, float* out) {
    FastSimd q; q.mode = 3; q.earlyExitLimit = 23.6f;
    return q.quant(y, weights, out);
}
