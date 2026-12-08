#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <vector>
#include <numeric>
#include <cstdint>
using namespace std;using U=uint64_t;
int idx(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int main(int argc,char**argv){if(argc!=2)return 2;ifstream f(argv[1]);if(!f)return 2;U m;for(int i=0;i<=46;i++)f>>m;
array<int,512>ix{};vector<array<int,3>> tri;for(int t=0;t<512;t++)if(__builtin_popcount((unsigned)t)==3){ix[t]=tri.size();array<int,3>a{};int j=0;for(int i=0;i<9;i++)if(t>>i&1)a[j++]=i;tri.push_back(a);}
array<int,9>p{};iota(p.begin(),p.end(),0);int count=0;
do{for(int mir=0;mir<2;mir++){array<int,9>rev{};for(int i=1;i<9;i++)rev[i]=mir^((m>>idx(0,i)^m>>idx(p[0],p[i]))&1);
bool ok=true;for(int i=0;i<9&&ok;i++)for(int j=i+1;j<9;j++)if((mir^rev[i]^rev[j])!=((m>>idx(i,j)^m>>idx(p[i],p[j]))&1)){ok=false;break;}if(!ok)continue;
cout<<count++<<" "<<mir;for(int x:p)cout<<" "<<x;for(int x:rev)cout<<" "<<x;for(auto [i,j,k]:tri){int a=p[i],b=p[j],c=p[k];int d=rev[i]^rev[j]^rev[k]^(a>b)^(a>c)^(b>c);cout<<" "<<ix[(1<<a)|(1<<b)|(1<<c)]*2+d;}cout<<"\n";
}}while(next_permutation(p.begin(),p.end()));}
