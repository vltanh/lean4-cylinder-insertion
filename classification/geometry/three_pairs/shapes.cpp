#include <array>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <set>
#include <iostream>
#include <numeric>
#include <unordered_map>
using namespace std;
using U=uint64_t;
struct Shape{int n=0;array<int,9> ty{};int r[9][9]{};};
int index(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int sgn(U m,int a,int b){return int((m>>index(a,b))&1);}
Shape original(U m,int np){Shape g;g.n=9-np;for(int i=np;i<g.n;i++)g.ty[i]=3;
 for(int i=0;i<g.n;i++)for(int j=i+1;j<g.n;j++){
  int a=i<np?2*i:np+i,b=j<np?2*j:np+j;int bit=sgn(m,a,b),x=(i<np&&sgn(m,a+1,b)!=bit),y=(j<np&&sgn(m,a,b+1)!=bit);assert(!x||!y);
  if(x){g.ty[i]=max(1,g.ty[i]);g.ty[j]=max(2,g.ty[j]);}if(y){g.ty[i]=max(2,g.ty[i]);g.ty[j]=max(1,g.ty[j]);}
  g.r[i][j]=(x?2:y?4:0)+bit;g.r[j][i]=(x?4:y?2:0)+bit;}
 return g;}
string repr(const Shape&g){string s;for(int i=0;i<g.n;i++)s+='0'+g.ty[i];s+='-';for(int i=0;i<g.n;i++)for(int j=i+1;j<g.n;j++)s+='0'+g.r[i][j];return s;}
Shape parse(string s){Shape a;a.n=int(s.find('-'));for(int i=0;i<a.n;i++)a.ty[i]=s[i]-'0';int p=a.n+1;for(int i=0;i<a.n;i++)for(int j=i+1;j<a.n;j++){int z=s[p++]-'0';a.r[i][j]=z;a.r[j][i]=(z<2?z:(z<4?z+2:z-2));}return a;}
string canonical(const Shape& g,bool flexible){
 static unordered_map<string,string>cache[2];auto raw=repr(g);auto it=cache[flexible].find(raw);if(it!=cache[flexible].end())return it->second;
 int n=g.n,ne=n*(n-1)/2;vector<int> order(n),st(n);iota(order.begin(),order.end(),0);for(int i=0;i<n;i++)st[i]=g.ty[i];sort(st.begin(),st.end());string best;
 do{bool ok=true;for(int i=0;i<n;i++)if(st[i]!=g.ty[order[i]]){ok=false;break;}if(!ok)continue;
  // Binary action on constant signs of blocks: global sign, reversal of either group axis,
  // and reversal of the two labels of an outer doublet.
  array<unsigned,20> action{},base{};vector<int> classes;unsigned bits=0;int p=ne-1;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++,p--){int z=g.r[order[i]][order[j]],t=z/2;classes.push_back(t);unsigned val=1u<<p;if(z&1)bits|=val;
   action[0]|=val;if(flexible){action[1+i]|=val;action[1+j]|=val;}if(t)action[1+n+(t==1?i:j)]|=val;}
  for(auto v:action){for(int j=ne-1;j>=0;j--)if((v>>j)&1){if(base[j])v^=base[j];else{base[j]=v;break;}}}
  for(int j=ne-1;j>=0;j--)if((bits>>j)&1)bits^=base[j];
  string s;for(int t:st)s+='0'+t;s+='-';for(int j=0;j<ne;j++)s+='0'+2*classes[j]+int((bits>>(ne-1-j))&1);if(best.empty()||s<best)best=s;
 }while(next_permutation(order.begin(),order.end()));
 if(cache[flexible].size()>1400000)cache[flexible].clear();cache[flexible][raw]=best;return best;}
Shape sub(const Shape&s,int keep,int flip){Shape a;vector<int> ids;for(int i=0;i<s.n;i++)if(keep>>i&1){ids.push_back(i);a.ty[a.n++]=s.ty[i];}
 for(int i=0;i<a.n;i++)for(int j=i+1;j<a.n;j++){int u=ids[i],v=ids[j],x=(flip>>u^flip>>v)&1;a.r[i][j]=s.r[u][v]^x;a.r[j][i]=s.r[v][u]^x;}return a;}
int main(int argc,char**argv){int np=argc>1?stoi(argv[1]):3;ifstream f("forms.csv");ofstream out("shape_forms.csv");string ln;getline(f,ln);map<string,set<int>> fs;while(getline(f,ln)){auto c=ln.find(',');int br=stoi(ln.substr(0,c));U mask=stoull(ln.substr(c+1));fs[canonical(original(mask,np),true)].insert(br);}
 int nc=0,n=9-np;set<string> all;for(auto & [name,bs]:fs){for(int b:bs)out<<b<<","<<name<<"\n";auto s=parse(name);
  for(int keep=1;keep<(1<<n);keep++){int cnt=__builtin_popcount(unsigned(keep));if(cnt!=4&&cnt!=5)continue;
   for(int flip=0;flip<(1<<n);flip++)if(!(flip&~keep)&&!(flip&(keep&-keep)))all.insert(canonical(sub(s,keep,flip),false));}}
 ofstream m("lp-models.json");m<<"[";for(auto v:all){if(nc++)m<<",";m<<"\""<<v<<"\"";}m<<"]\n";cout<<fs.size()<<" canonical grouped forms, "<<all.size()<<" linear models\n";return 0;}
