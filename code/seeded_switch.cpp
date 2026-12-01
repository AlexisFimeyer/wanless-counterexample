// Constructs and exports the order-512 candidate. Bit 1 means -1.
// Compile: g++ -O3 -march=native -std=c++17 hadamard_rook_obstruction.cpp -o check
// Run: ./check
// A bit 1 represents a negative Hadamard entry. report() checks exact orthogonality
// and counts all-negative 3x3 submatrices after normalization.
#include<bits/stdc++.h>
using namespace std;using U=uint64_t;const int n=512,w=n/64;using R=array<U,w>;using H=vector<R>;mt19937 rng(2026);
U hashR(const R&r){U h=0x9e3779b97f4a7c15ull;for(U x:r){h^=x+0x9e3779b97f4a7c15ull+(h<<6)+(h>>2);}return h;}
void trans(H&h){for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){bool a=(h[i][j/64]>>(j%64))&1,b=(h[j][i/64]>>(i%64))&1;if(a!=b){h[i][j/64]^=1ull<<(j%64);h[j][i/64]^=1ull<<(i%64);}}}
bool sw(H&h){unordered_map<U,int> mp;for(int i=0;i<n;i++)mp[hashR(h[i])]=i;int i,j,k,l=-1;R x;for(int t=0;t<20000;t++){i=rng()%n;j=rng()%n;k=rng()%n;if(i==j||j==k||i==k)continue;for(int z=0;z<w;z++)x[z]=h[i][z]^h[j][z]^h[k][z];auto it=mp.find(hashR(x));if(it!=mp.end()&&h[it->second]==x){l=it->second;break;}}
if(l<0)return false;int a=rng()%2,b=rng()%2;for(int z=0;z<w;z++){U f=h[i][z]^h[j][z],g=h[i][z]^h[k][z];if(!a)f=~f;if(!b)g=~g;U m=f&g;for(int u:{i,j,k,l})h[u][z]^=m;}return true;}
void norm(H&h){R x=h[0];for(int i=0;i<n;i++){for(int z=0;z<w;z++)h[i][z]^=x[z];if(h[i][0]&1)for(int z=0;z<w;z++)h[i][z]=~h[i][z];}}
void report(H h,int t){norm(h);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int c=0;for(int z=0;z<w;z++)c+=__builtin_popcountll(h[i][z]^h[j][z]);assert(c==n/2);}int K=0,C=0; static unsigned char p[n][n][n];for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){int c=0;for(int z=0;z<w;z++)c+=__builtin_popcountll(h[i][z]&h[j][z]&h[k][z]);K^=(c%4==3);p[i][j][k]=c&1;}
for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)for(int l=k+1;l<n;l++){int a=p[i][j][k]+p[i][j][l]+p[i][k][l]+p[j][k][l], b=0;for(int z=0;z<w;z++)b^=__builtin_parityll(h[i][z]&h[j][z]&h[k][z]&h[l][z]);C^=(a==4)^(b&((a*(a-1)/2+1)&1));}cout<<t<<" K="<<K<<" crown="<<C<<endl;}
int main(){H h(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(__builtin_parity(i&j))h[i][j/64]|=1ull<<(j%64);report(h,0);for(int t=1;t<=50;t++){if(rng()%2)trans(h);if(!sw(h)){cout<<"stuck "<<t<<endl;break;}if(t==50){report(h,t);norm(h);ofstream f("hadamard512_binary.txt");for(auto &r:h){for(int j=0;j<n;j++)f<<((r[j/64]>>(j%64))&1);f<<'\n';}}}}
