#define main unused_main
#include "shapes.cpp"
#undef main
using LL=unsigned long long;
struct GP{int a[6],sg[3];};
bool mixed(LL x,const GP&g){int t[3];for(int i=0;i<3;i++)t[i]=int((x>>g.a[2*i]^x>>g.a[2*i+1]^g.sg[i])&1);return t[0]!=t[1]||t[0]!=t[2];}
vector<vector<GP>> tests(35);vector<LL> om7;int pfix=19;
void dfs(int k,LL x){if(k==35){om7.push_back(x);return;}for(int b=0;b<2;b++){if(k==pfix&&b)continue;LL y=x|(LL(b)<<k);bool ok=true;for(auto &t:tests[k])if(!mixed(y,t)){ok=false;break;}if(ok)dfs(k+1,y);}}
int main(){int n=7;map<int,int> tr;int nc=0;for(int s=0;s<(1<<n);s++)if(__builtin_popcount(s)==3)tr[s]=nc++;
auto chi=[&](int i,int j,int k){return pair<int,int>{tr[(1<<i)|(1<<j)|(1<<k)],(i>j)^(j>k)^(i>k)};};
for(int i=0;i<n;i++)for(int m=0;m<(1<<n);m++)if(__builtin_popcount(m)==4&&!(m>>i&1)){vector<int>v;for(int j=0;j<n;j++)if(m>>j&1)v.push_back(j);auto [a,b,c,d]=tuple{v[0],v[1],v[2],v[3]};array<pair<int,int>,6>T{chi(i,a,b),chi(i,c,d),chi(i,a,c),chi(i,b,d),chi(i,a,d),chi(i,b,c)};GP g;int mx=0;for(int j=0;j<6;j++){g.a[j]=T[j].first;mx=max(mx,g.a[j]);}for(int j=0;j<3;j++)g.sg[j]=T[2*j].second^T[2*j+1].second^(j==1);tests[mx].push_back(g);}
dfs(0,0);sort(om7.begin(),om7.end(),[](LL a,LL b){return pair{a&((1<<20)-1),a}<pair{b&((1<<20)-1),b};});ofstream f("om7.dat",ios::binary);f.write((char*)om7.data(),om7.size()*sizeof(LL));cout<<om7.size()<<" seven-group chirotopes"<<endl;}
