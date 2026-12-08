#define main make_shapes
#include "../two_pairs/shapes.cpp"
#undef main
#include "../doublet_splitters/angular46/relabel.hpp"
string cnf(const vector<int>&indices,int w){
 string out="(assert (or";for(size_t i=0;i<indices.size();i++){string v="t"+to_string(indices[i]);out+=" "+string(w&(1<<i)?"(not "+v+")":v);}return out+"))";
}
int main(int argc,char**argv){
 if(argc!=5&&argc!=6)return 2;int branch=argc==6?stoi(argv[5]):46;ifstream masks(argv[1]);U base;for(int i=0;i<=branch;i++)masks>>base;
 int n=9;Shape g;g.n=n;g.ty.fill(3);
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)g.r[i][j]=g.r[j][i]=sgn(base,i,j);
 array<int,512>tr{};int nt=0;for(int m=0;m<(1<<n);m++)if(__builtin_popcount(unsigned(m))==3)tr[m]=nt++;
 cout<<"(set-logic QF_UF)\n(set-option :timeout 12000)\n";for(int i=0;i<nt;i++)cout<<"(declare-const t"<<i<<" Bool)\n";cout<<"(assert (not t0))\n";
 auto chi=[&](int i,int j,int k){return pair<int,int>{tr[(1<<i)|(1<<j)|(1<<k)],(i>j)^(i>k)^(j>k)};};
 for(int i=0;i<n;i++)for(int m=0;m<(1<<n);m++)if(__builtin_popcount(unsigned(m))==4&&!(m>>i&1)){
 vector<int>v;for(int j=0;j<n;j++)if(m>>j&1)v.push_back(j);
 auto[a,b,c,d]=tuple{v[0],v[1],v[2],v[3]};array<pair<int,int>,6>T{chi(i,a,b),chi(i,c,d),chi(i,a,c),chi(i,b,d),chi(i,a,d),chi(i,b,c)};
 cout<<"(assert (not (=";for(int j=0;j<3;j++){auto [k,f]=T[2*j];auto [l,h]=T[2*j+1];bool neg=f^h^(j==1);cout<<" "<<(neg?"(not ":"")<<"(xor t"<<k<<" t"<<l<<")"<<(neg?")":"");}cout<<")))\n";
 }
 ifstream fm(argv[2]),fb(argv[3]),fs(argv[4]);if(!fm||!fb||!fs)return 2;set<int>bad;int idx;while(fb>>idx)bad.insert(idx);map<string,int>mi;string l;getline(fm,l);
 for(size_t a=0;(a=l.find('"',a))!=string::npos;++a){int b=l.find('"',a+1);int k=mi.size();mi[l.substr(a+1,b-a-1)]=k;a=b;}
 set<pair<string,U>>unsat;while(getline(fs,l)){auto p=l.find(',');unsat.emplace(l.substr(0,p),stoull(l.substr(p+1)));}
 map<string,Reorder>cache;map<string,map<int,bool>>eval;int clauses=0;
 for(int m=1;m<(1<<n);m++){
 int ct=__builtin_popcount(unsigned(m));if(ct!=4&&ct!=5)continue;vector<int> labels,picks;for(int i=0;i<n;i++)if(m&(1<<i))labels.push_back(i);for(int j=0;j<(1<<n);j++)if(!(j&~m)&&__builtin_popcount(unsigned(j))==3)picks.push_back(tr[j]);
 string name=repr(sub(g,m,0));auto entry=cache.find(name);if(entry==cache.end())entry=cache.emplace(name,maps(name)).first;
 bool allowed[16]{};if(ct==4)for(int sign=0;sign<16;sign++){int sw=0;for(int i=0;i<4;i++)sw|=((sign>>i)&1)<<labels[i];auto fail=[&](int q,int s){return bad.count(mi.at(canonical(sub(g,q,s),false)));};
 bool ok=!fail(m,sw);for(int j=0;j<n&&ok;j++)if(!(m&(1<<j))){int sup=m|(1<<j);ok=!fail(sup,sw)&&!fail(sup,sw|(1<<j));}allowed[sign]=ok;}
 for(int w=0;w<(1<<picks.size());w++){bool prohibit=false;if(ct==4){int sw=0;for(int j=0;j<4;j++)sw|=(((w>>(3-j))^j)&1)<<j;prohibit=!allowed[sw];}if(!prohibit){auto&mem=eval[name];if(!mem.count(w))mem[w]=unsat.count(canonical_frame(entry->second,w));prohibit=mem[w];}
 if(prohibit){cout<<cnf(picks,w)<<"\n";clauses++;}}
 }
 cout<<"(check-sat)\n";cerr<<branch<<" n="<<n<<" terms="<<clauses<<" angular="<<unsat.size()<<endl;
}
