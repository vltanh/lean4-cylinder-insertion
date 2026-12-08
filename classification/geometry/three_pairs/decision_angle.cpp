#define main generate_shapes_main
#include "shapes.cpp"
#undef main
struct Oriented{
 int n;vector<int> accepted;vector<int>tr,qu;map<int,int> ix;vector<vector<vector<U>>> bins;int nw=0,tot=0;U tail=0;
 Oriented(int n):n(n){for(int k=0;k<(1<<n);k++){int c=__builtin_popcount(unsigned(k));if(c==3){ix[k]=tr.size();tr.push_back(k);}if(c==4)qu.push_back(k);}vector<vector<int>> om;
   struct Test{int idx[6],sg[6];};vector<Test> ts;
   auto tri=[&](int a,int b,int c){int idx=ix[(1<<a)|(1<<b)|(1<<c)],sg=(a>b)^(a>c)^(b>c);return pair<int,int>{idx,sg};};
   for(int a=0;a<n;a++)for(auto q:qu)if(!(q>>a&1)){vector<int>x;for(int j=0;j<n;j++)if(q>>j&1)x.push_back(j);auto [b,c,d,e]=tuple{x[0],x[1],x[2],x[3]};
    array<pair<int,int>,6> pairs{tri(a,b,c),tri(a,d,e),tri(a,b,d),tri(a,c,e),tri(a,b,e),tri(a,c,d)};Test test{};for(int i=0;i<6;i++){test.idx[i]=pairs[i].first;test.sg[i]=pairs[i].second;}test.sg[2]^=1;ts.push_back(test);}
   for(int v=0;v<(1<<(tr.size()-1));v++){bool good=true;for(auto& test:ts){int b[3];for(int j=0;j<3;j++){int h=2*j;b[j]=(v>>test.idx[h]^v>>test.idx[h+1]^test.sg[h]^test.sg[h+1])&1;}if(b[0]==b[1]&&b[1]==b[2]){good=false;break;}}if(!good)continue;
    accepted.push_back(v);om.emplace_back();for(int q:qu){int sw=0,r=0;for(int j=0;j<n;j++)if(q>>j&1){sw|=((r++^(v>>ix[q^(1<<j)]))&1)<<j;}if(sw&(q&-q))sw^=q;om.back().push_back(sw);}}
   tot=om.size();nw=(tot+63)/64;tail=(tot%64)?(U{1}<<(tot%64))-1:~U{0};bins.resize(qu.size(),vector<vector<U>>(1<<n));for(int i=0;i<tot;i++)for(int k=0;k<int(qu.size());k++){auto &b=bins[k][om[i][k]];if(b.empty())b.assign(nw,0);b[i/64]|=U{1}<<(i%64);}}
};
int main(int argc,char**argv){int n=6;string fin=argc>1?argv[1]:"bad_ids.txt";ifstream f("shape_forms.csv");ifstream cf("lp-models.json");string json;getline(cf,json);unordered_map<string,int> lookup;int m=0;
 for(size_t i=0;i<json.size();i++)if(json[i]=='\"'){size_t end=json.find('\"',i+1);lookup[json.substr(i+1,end-i-1)]=m++;i=end;}
 set<int>bad;ifstream bfile(fin);int id;while(bfile>>id)bad.insert(id);if(!bfile.eof())return 3;
 map<string,set<int>> sources;string row;while(getline(f,row)){auto k=row.find(',');sources[row.substr(k+1)].insert(stoi(row.substr(0,k)));}set<int>surv;Oriented mtx(n);cout<<"shapes "<<sources.size()<<" oriented matroids "<<mtx.tot<<endl;
 ofstream cert_file("used_ids.txt");set<int> all_ids;map<int,set<int>> need;
 ofstream status("shape_decisions.csv");map<string,set<int>> angle;ifstream af(argc>2?argv[2]:"angular_verified.csv");while(getline(af,row)){auto k=row.find(',');angle[row.substr(0,k)].insert(stoi(row.substr(k+1)));}
 if(!af.eof())return 4;map<int,set<pair<string,int>>> angle_need;
 for(auto &[name,branches]:sources){auto s=parse(name);assert(s.n==n);vector<U> possible(mtx.nw,~U{0});possible.back()=mtx.tail;bool ok=true;set<int> used;
  for(int j=0;j<int(mtx.qu.size())&&ok;j++){int q=mtx.qu[j];bool restrict=false;
   for(int sw=0;sw<(1<<n);sw++){if(mtx.bins[j][sw].empty())continue;bool contains=false;for(int k=0;k<mtx.nw;k++)if(possible[k]&mtx.bins[j][sw][k]){contains=true;break;}if(!contains)continue;
    auto check=[&](int keep,int sign){string nm=canonical(sub(s,keep,sign),false);int k=lookup.at(nm);if(bad.count(k)){used.insert(k);return false;}return true;};
    bool supported=check(q,sw);for(int h=0;h<n&&supported;h++)if(!(q>>h&1)){int sup=q|(1<<h);supported=check(sup,sw)&&check(sup,sw|(1<<h));}
    if(!supported){restrict=true;for(int k=0;k<mtx.nw;k++)possible[k]&=~mtx.bins[j][sw][k];}}
   if(restrict)ok=any_of(possible.begin(),possible.end(),[](U x){return x!=0;});}
  set<int> discarded;auto where=angle.find(name);
  if(ok&&where!=angle.end()){
   ok=false;for(int u=0;u<mtx.tot;u++)if(possible[u/64]>>(u%64)&1){
    int w=mtx.accepted[u];if(!where->second.count(w)){ok=true;break;}discarded.insert(w);}
   if(!ok)for(int k:branches)for(int w:discarded)angle_need[k].insert({name,w});}
  status<<name<<","<<ok<<"\n";if(ok)surv.insert(branches.begin(),branches.end());else for(int k:branches)need[k].insert(used.begin(),used.end());}
 set<pair<string,int>> au;for(auto &[k,vs]:angle_need)if(!surv.count(k))au.insert(vs.begin(),vs.end());
 ofstream ar("used_angular.csv");for(auto&[g,w]:au)ar<<g<<","<<w<<"\n";cout<<"angular models in complete exclusions "<<au.size()<<endl;
 for(auto &[k,vs]:need)if(!surv.count(k))all_ids.insert(vs.begin(),vs.end());for(int x:all_ids)cert_file<<x<<'\n';ofstream table("three_pairs_final.csv");table<<"branch,222111\n";for(int k=0;k<1024;k++)table<<k<<","<<surv.count(k)<<"\n";cout<<"open "<<surv.size()<<" excluded "<<1024-surv.size()<<" certificate template IDs "<<all_ids.size()<<endl;}
