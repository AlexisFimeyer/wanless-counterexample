#include <bits/stdc++.h>
using namespace std;
using ll=long long; using ull=unsigned long long;
int v2(ll x){return x?__builtin_ctzll(x):100;} 
int vf(int x){return x-__builtin_popcount((unsigned)x);} 
struct Type {array<int,6> a{};int mask,s, v;ll odd;};
int b,T,M,cut;ll modmask; vector<int> ts; vector<Type> ty; vector<vector<int>> by; vector<int> ids; array<int,6> rems;vector<int> masks;ll oddfac[40],invfac[40],invr[40];vector<vector<int>> valid;array<int,6> stride;vector<int> tcode;long long leaves=0,kept=0;unordered_map<string,ll> raw;int V;ll initialodd;
ll inv(ll a){ull r=1;for(int k=0;k<6;k++) r=r*(2-(ull)a*r);return r&modmask;}
void rec(int prev,int nr,int low,int val,ll odd,int rep,int facval,int code){
 if(facval+7*low+(nr+3)/4>=M)return;
 if(!nr){
  leaves++;
  if(val>=M)return;
  if(val+7*low>=M)return;
  int lc=0; for(int j=0;j<b;j++){int d=0;for(int x:masks)d+=((x>>j)&1);lc+=(d<=2);} if(val+7*lc>=M)return;
  kept++;
  auto mm=masks; sort(mm.begin(),mm.end());string key;for(int x:mm)key.push_back(char(x));
  ll z=(odd<<val)&modmask; raw[key]=(raw[key]+z)&modmask;return;
 }
 int j=0;while(rems[j]==0)j++;
 auto &choices=valid[code];
 for(auto it=lower_bound(choices.begin(),choices.end(),prev);it!=choices.end();++it){
  int ix=*it;
  auto &a=ty[ix]; int llow=low+(__builtin_popcount((unsigned)a.mask)<=2);
  if(llow*7>=M)continue;

  int r=(ix==prev?rep+1:1);
  int nv=val+a.v-v2(r);ll no=(odd*a.odd)&modmask; no=(no*invr[r])&modmask;
  for(int k=j;k<b;k++)rems[k]-=a.a[k];masks.push_back(a.mask);
  rec(ix,nr-a.s,llow,nv,no,r,facval+vf(a.s-1),code-tcode[ix]);
  masks.pop_back();for(int k=j;k<b;k++)rems[k]+=a.a[k];
 }
}
void run(vector<int> t){
 ts=t;b=t.size();T=accumulate(t.begin(),t.end(),0);int D=__builtin_popcount((unsigned)(T-1));for(int x:t)D+=vf(x-1);int e=9-D; map<int,int> mult;for(int x:t)mult[x]++;
 V=0;M=e;for(int x:t){V+=vf(x);M+=vf(x);}for(auto [k,c]:mult)M+=vf(c);
 modmask=(1LL<<M)-1;oddfac[0]=1;for(int x=1;x<40;x++)oddfac[x]=oddfac[x-1]*(x>>v2(x))&modmask;for(int x=0;x<40;x++)invfac[x]=inv(oddfac[x]);for(int x=1;x<40;x++)invr[x]=inv(x>>v2(x));
 initialodd=1;for(int x:t)initialodd=initialodd*oddfac[x]&modmask;
 ty.clear();by.assign(b,{});raw.clear();leaves=kept=0;masks.clear();
 array<int,6> a{};
 function<void(int)> gen=[&](int j){if(j<b){for(int i=0;i<=t[j];i++){a[j]=i;gen(j+1);}return;}int s=0,mask=0;for(int k=0;k<b;k++){s+=a[k];if(a[k])mask|=1<<k;}if(!s)return;int v=vf(s-1);ll odd=oddfac[s-1];for(int k=0;k<b;k++){v-=vf(a[k]);odd=odd*invfac[a[k]]&modmask;}if(s%2==0)odd=(-odd)&modmask;ty.push_back({a,mask,s,v,odd});};gen(0);
 // Sort by first nonzero coordinate, then by full vector. Recursive order is valid.
 sort(ty.begin(),ty.end(),[](auto &a,auto &b){int x=__builtin_ctz((unsigned)a.mask),y=__builtin_ctz((unsigned)b.mask);return x!=y?x<y:a.a<b.a;});
 for(int i=0;i<(int)ty.size();i++)by[__builtin_ctz((unsigned)ty[i].mask)].push_back(i);
 int total=1;for(int i=0;i<b;i++){stride[i]=total;total*=t[i]+1;}tcode.resize(ty.size());for(int i=0;i<(int)ty.size();i++){int c=0;for(int j=0;j<b;j++)c+=ty[i].a[j]*stride[j];tcode[i]=c;}valid.assign(total,{});
 for(int code=1;code<total;code++){array<int,6> rem{};int j0=-1;for(int j=0;j<b;j++){rem[j]=(code/stride[j])%(t[j]+1);if(j0==-1&&rem[j])j0=j;}for(int ix:by[j0]){bool ok=true;for(int j=j0;j<b;j++)if(ty[ix].a[j]>rem[j]){ok=false;break;}if(ok)valid[code].push_back(ix);}}
 for(int i=0;i<b;i++)rems[i]=t[i];rec(-1,T,0,V,initialodd,0,0,total-1);
 cerr<<"t=";for(int x:t)cerr<<x<<",";cerr<<" M="<<M<<" leaves="<<leaves<<" kept="<<kept<<" raw="<<raw.size()<<"\n";
 cout<<"CASE "<<b<<" "<<M;for(int x:t)cout<<" "<<x;cout<<"\n";
 for(auto &[key,z]:raw){if(!z)continue;cout<<z;for(unsigned char x:key)cout<<" "<<(int)x;cout<<"\n";}cout<<"END\n";
}
int main(int argc,char**argv){vector<int> t;for(int i=1;i<argc;i++)t.push_back(atoi(argv[i]));run(t);}
