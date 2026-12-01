// Independent colored-set-partition expansion. Unlike the first implementation,
// this uses a distinguished label in each successive block, not multisets of
// block multiplicity vectors. Every coefficient is formed by integer arithmetic.
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int b,M,T; vector<int> t; array<int,6> stride{}; U C[32][32],fac[32];
using Poly=unordered_map<string,U>;
map<pair<int,int>,Poly> memo;
int v2(U n){return n?__builtin_ctzll(n):100;}
int vf(int n){return n-__builtin_popcount((unsigned)n);}
const Poly& F(int code,int m){
 auto key=make_pair(code,m); auto it=memo.find(key);if(it!=memo.end())return it->second;
 auto &out=memo[key]; U modmask=(U(1)<<m)-1;
 if(!code){out[""]=1;return out;}
 array<int,6> r{},a{};int j0=-1,total=0;
 for(int j=0;j<b;j++){r[j]=(code/stride[j])%(t[j]+1);total+=r[j];if(j0<0&&r[j])j0=j;}
 // Every block of size s has (s-1)! cyclic orderings, and low-support
 // blocks carry an extra factor 128. Their combined valuation is >= s/4.
 if((total+3)/4>=m)return out;
 function<void(int,int,int,int,U)> gen=[&](int j,int s,int mask,int newcode,U ways){
  if(j==b){
   U w=ways*fac[s-1]; if(__builtin_popcount((unsigned)mask)<=2)w*=128;
   w&=modmask; if(!w)return; int val=v2(w);
   const auto &p=F(newcode,m-val);
   for(auto &[old,c]:p){string k=old; k.insert(upper_bound(k.begin(),k.end(),char(mask)),char(mask));U z=(c*w)&modmask; if(!(s&1))z=(-z)&modmask; auto &u=out[k]; u=(u+z)&modmask;}
   return;
  }
  for(int x=(j==j0);x<=r[j];x++){
   U k=(j==j0?C[r[j]-1][x-1]:C[r[j]][x]);
   gen(j+1,s+x,mask|(x?1<<j:0),newcode-x*stride[j],ways*k);
  }
 };
 gen(j0,0,0,code,1);
 for(auto it=out.begin();it!=out.end();){if(!it->second)it=out.erase(it);else ++it;}
 return out;
}
int main(int argc,char**argv){for(int i=1;i<argc;i++)t.push_back(atoi(argv[i]));b=t.size();T=accumulate(t.begin(),t.end(),0);int D=__builtin_popcount((unsigned)(T-1));for(int x:t)D+=vf(x-1);M=9-D;for(int x:t)M+=vf(x);map<int,int> cnt;for(int x:t)cnt[x]++;for(auto [k,c]:cnt)M+=vf(c);
 C[0][0]=fac[0]=1;for(int n=1;n<32;n++){fac[n]=fac[n-1]*n;C[n][0]=C[n][n]=1;for(int k=1;k<n;k++)C[n][k]=C[n-1][k-1]+C[n-1][k];}
 int code=1;for(int j=0;j<b;j++){stride[j]=code;code*=t[j]+1;}
 auto &p=F(code-1,M);cout<<"CASE "<<b<<" "<<M;for(int x:t)cout<<" "<<x;cout<<"\n";
 for(auto &[k,c]:p){int low=0,lc=0;for(unsigned char x:k)low+=__builtin_popcount((unsigned)x)<=2;for(int j=0;j<b;j++){int d=0;for(unsigned char x:k)d+=(x>>j)&1;lc+=(d<=2);}assert(v2(c)>=7*low);U z=c>>(7*low); // coefficient known modulo 2^(M-7*low)
 if(v2(z)+7*lc>=M)continue; // safe only if no missing upper bits needed? see comparison below
 cout<<z;for(unsigned char x:k)cout<<" "<<(int)x;cout<<"\n";}
 cout<<"END\n";cerr<<"memo="<<memo.size()<<" raw="<<p.size()<<"\n";
}
