// Enumerate in the affine plane by adding one point at a time. Every rejection is a
// necessary orientation identity, so even nonrealizable survivors are safe.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using Key=std::uint64_t;
struct Type{
 int n=3;
 int c[8][8][8]={};
 void set(int i,int j,int k,int v){
  c[i][j][k]=c[j][k][i]=c[k][i][j]=v;
  c[i][k][j]=c[k][j][i]=c[j][i][k]=-v;
 }
 // Start at a hull vertex, order all other rays in its inward halfplane,
 // then record the triples not involving the root (all root triples are positive).
 Key key()const{
  Key result=~Key(0);bool found=false;
  for(int i=0;i<n;++i){
   int order[8]={};unsigned mask=0;
   for(int j=0;j<n;++j)if(i!=j){
    int rank=0;
    for(int k=0;k<n;++k)rank+=c[i][k][j]>0;
    if(mask&(1u<<rank))break;
    mask|=1u<<rank; order[rank]=j;
   }
   if(mask!=(1u<<(n-1))-1)continue;
   found=true;
   for(int sense:{1,-1}){
    Key code=0;
    auto at=[&](int j){return order[sense==1?j:n-2-j];};
    for(int j=0;j<n-1;++j)for(int k=j+1;k<n-1;++k)for(int l=k+1;l<n-1;++l)
     code=(code<<1)|(sense*c[at(j)][at(k)][at(l)]>0);
    result=std::min(code,result);
   }
  }
  if(!found)throw std::runtime_error("empty hull");
  return result;
 }
};
struct Term { int sign,mask; };
struct Test {std::array<Term,4> terms;int size;};
struct Extend{
 Type current;
 std::vector<Test> tests[28];
 int bits[8][8]={}, edges=0, old;
 std::map<Key,Type>& output;
 Extend(const Type& t,std::map<Key,Type>& out):current(t),old(t.n),output(out){
  current.n++;
  for(int j=1;j<old;++j)for(int i=0;i<j;++i)bits[i][j]=bits[j][i]=1<<edges++;
  // Affine four-point circuit has coefficients of both signs, since their sum is zero.
  for(int i=0;i<old;++i)for(int j=i+1;j<old;++j)for(int k=j+1;k<old;++k)
   add({term(j,k,old),neg(term(i,k,old)),term(i,j,old),neg(term(i,j,k))});
  // Three-term Grassmann-Pluecker identity for each contraction at a station a.
  for(int a=0;a<=old;++a){
   for(int b=0;b<=old;++b)if(b!=a)
    for(int c=b+1;c<=old;++c)if(c!=a)
     for(int d=c+1;d<=old;++d)if(d!=a)
      for(int e=d+1;e<=old;++e)if(e!=a && (a==old||e==old)){
       add({mul(term(a,b,c),term(a,d,e)),neg(mul(term(a,b,d),term(a,c,e))),mul(term(a,b,e),term(a,c,d))});
      }
  }
 }
 static Term neg(Term t){t.sign=-t.sign;return t;}
 static Term mul(Term x,Term y){return {x.sign*y.sign,x.mask^y.mask};}
 Term term(int a,int b,int c)const{
  if(a!=old && b!=old && c!=old)return {current.c[a][b][c],0};
  int x=a,y=b;if(a==old){x=b;y=c;}else if(b==old){x=c;y=a;}
  return {x<y?1:-1,bits[x][y]};
 }
 void add(std::initializer_list<Term> ts){
  Test t{};int mask=0;
  for(Term v:ts){t.terms[t.size++]=v;mask|=v.mask;}
  if(!mask)throw std::runtime_error("constant test");
  int highest=31-__builtin_clz(static_cast<unsigned>(mask));
  tests[highest].push_back(t);
 }
 bool admissible(int last,int negative)const{
  for(auto& t:tests[last]){
   int signs=0;
   for(int j=0;j<t.size;++j){
    Term v=t.terms[j]; bool neg=(v.sign<0)^__builtin_parity(static_cast<unsigned>(negative&v.mask));
    signs|=1<<neg;if(signs==3)break;
   }
   if(signs!=3)return false;
  }
  return true;
 }
 void visit(int next,int negative){
  if(next==edges){
   for(int i=0;i<old;++i)for(int j=i+1;j<old;++j)
    current.set(i,j,old,negative&bits[i][j]?-1:1);
   output.emplace(current.key(),current);return;
  }
  for(int s:{0,1}){int v=negative|(s<<next);if(admissible(next,v))visit(next+1,v);}
 }
};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 Type triangle;triangle.set(0,1,2,1);
 std::map<Key,Type> layer{{triangle.key(),triangle}};
 for(int old=3;old<8;++old){
  std::map<Key,Type> next;
  for(auto& item:layer)Extend(item.second,next).visit(0,0);
  layer.swap(next);std::cout<<old+1<<" points, "<<layer.size()<<" order types\n";
 }
 std::ifstream in(argv[1]);std::string bits;int hull,records=0;
 while(in>>hull>>bits){
  if(hull<3||hull>8||bits.size()!=56||bits.find_first_not_of("01")!=std::string::npos)return 3;
  Type t;t.n=8;int z=0;
  for(int i=0;i<8;++i)for(int j=i+1;j<8;++j)for(int k=j+1;k<8;++k)
   t.set(i,j,k,2*(bits[z++]-'0')-1);
  if(!layer.erase(t.key()))throw std::runtime_error("extra or duplicate listed type");
  ++records;
 }
 if(!in.eof()||records!=3315||!layer.empty())throw std::runtime_error("missing listed type");
 std::cout<<records<<" distinct listed types cover every extension\n";
}
