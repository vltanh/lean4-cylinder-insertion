#define main old_main
#include "../two_pairs/shapes.cpp"
#undef main
#include "../doublet_splitters/angular46/relabel.hpp"
int main(int argc,char**argv){
 if(argc!=2&&argc!=3)return 2;int b=argc==3?stoi(argv[2]):46;ifstream maskfile(argv[1]);if(!maskfile)return 2;U mask;for(int i=0;i<=b;i++)maskfile>>mask;
 Shape g;g.n=9;g.ty.fill(3);for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)g.r[i][j]=g.r[j][i]=sgn(mask,i,j);
 int tr[512]{},nt=0;for(int m=0;m<512;m++)if(__builtin_popcount(unsigned(m))==3)tr[m]=nt++;
 map<string,Reorder>cache;
 for(int m=0;m<512;m++)if(__builtin_popcount(unsigned(m))==6){
  string raw=repr(sub(g,m,0));auto it=cache.find(raw);if(it==cache.end())it=cache.emplace(raw,maps(raw)).first;
  cout<<m<<" "<<raw<<" "<<it->second.name;
  for(int k=0;k<512;k++)if(!(k&~m)&&__builtin_popcount(unsigned(k))==3)cout<<" "<<tr[k];cout<<"\n";
  for(auto&t:it->second.transforms){cout<<"T "<<t.sign;for(auto p:t.p)cout<<" "<<p;cout<<"\n";}
 }
}
