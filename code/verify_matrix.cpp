// Independent bitset certificate for a normalized binary Hadamard matrix.
// C++17; input contains 512 lines of 512 binary digits, 1 meaning -1.
// This does not enumerate all row quadruples. It uses two exact identities
// for their aggregated parity contributions, described in the paper.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr int n=512,w=n/64;
using R=array<U,w>;
using Matrix=vector<R>;
void require(bool b,const char* s){if(!b)throw runtime_error(s);}
int pop(U x){return __builtin_popcountll(x);}
void setbit(R& a,int i){a[i/64]|=U(1)<<(i%64);}
bool bit(const R& a,int i){return (a[i/64]>>(i%64))&1;}
Matrix transpose(const Matrix& h){Matrix t(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(bit(h[i],j))setbit(t[j],i);return t;}
int weight(const R& a){int r=0;for(U x:a)r+=pop(x);return r;}
int q3(const R& a,const R& b,const R& c){int r=0;for(int z=0;z<w;z++)r+=pop(a[z]&b[z]&c[z]);return r;}
void orthogonality(const Matrix& h){require(weight(h[0])==0,"first row not normalized");for(int i=0;i<n;i++){require(!bit(h[i],0),"first column not normalized");for(int j=0;j<i;j++){int d=0;for(int z=0;z<w;z++)d+=pop(h[i][z]^h[j][z]);require(d==256,"not Hadamard");}}}
void parity(const Matrix& h,const char* label){
 Matrix ht=transpose(h);vector<R>A(n*n);int X=0;
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
  int q=q3(h[i],h[j],h[k]);X^=(q%4==3);
  if(q&1){setbit(A[i*n+j],k);setbit(A[i*n+k],j);setbit(A[j*n+k],i);}
 }
 // S1 = sum over row quartets of the product of their four triple parities.
 int S1=0;
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++){
  const R& a=A[i*n+j];
  for(int k=j+1;k<n;k++)if(bit(a,k)){
   const R& b=A[i*n+k];const R& c=A[j*n+k];
   int z=k/64;U tail=(k%64==63)?0:(~U(0)<<(k%64+1));
   S1^=pop(a[z]&b[z]&c[z]&tail)&1;
   for(++z;z<w;z++)S1^=pop(a[z]&b[z]&c[z])&1;
  }
 }
 // S2 = sum over quartets of q4 times the sum of products of two
 // triple parities. The common pair of those triples is unique.
 int S2=0;
 for(int i=1;i<n;i++)for(int j=i+1;j<n;j++){
  const R& a=A[i*n+j];if(!weight(a))continue;
  for(int z=0;z<w;z++){
   U v=h[i][z]&h[j][z];while(v){int x=64*z+__builtin_ctzll(v);v&=v-1;int m=0;for(int k=0;k<w;k++)m+=pop(a[k]&ht[x][k]);S2^=(m>>1)&1;}
  }
 }
 // S3 = sum of all quadruple intersection parities.
 int S3=0;for(const R& r:ht)S3^=(weight(r)>>2)&1;
 int Y=S1^S2^S3;
 cout<<label<<": X mod 2 = "<<X<<", Y mod 2 = "<<Y<<" (S1,S2,S3 = "<<S1<<","<<S2<<","<<S3<<")\n";
 require(X==0&&Y==1,"candidate parity mismatch");
}
int main(int argc,char**argv){try{
 ifstream f(argc>1?argv[1]:"hadamard512_binary.txt");require(bool(f),"cannot open matrix");Matrix h(n);string s;
 for(int i=0;i<n;i++){require(bool(getline(f,s))&&s.size()==n,"wrong matrix dimensions");for(int j=0;j<n;j++){require(s[j]=='0'||s[j]=='1',"not binary");if(s[j]=='1')setbit(h[i],j);}}
 require(!(f>>s),"extra matrix data");orthogonality(h);cout<<"Verified: all 130816 distinct row pairs at Hamming distance 256.\n";
 parity(h,"H");parity(transpose(h),"H transpose");
 }catch(const exception& e){cerr<<e.what()<<'\n';return 1;}}
