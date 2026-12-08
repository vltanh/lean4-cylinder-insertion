struct Transform{vector<int> p;U sign;};
struct Reorder{string name;vector<Transform> transforms;U mask;};
Reorder maps(string raw){
 auto s=parse(raw);int n=s.n,tr=0;array<int,128> id{};
 for(int m=0;m<(1<<n);++m)if(__builtin_popcount(unsigned(m))==3)id[m]=tr++;
 Reorder ret{canonical(s,true),{},(U(1)<<tr)-1};auto target=parse(ret.name);
 vector<int> pi(n);iota(pi.begin(),pi.end(),0);
 do{
   bool allowed=true;
   for(int i=0;i<n&&allowed;i++) if(s.ty[pi[i]]!=target.ty[i])allowed=false;
   for(int i=0;i<n&&allowed;i++)for(int j=i+1;j<n;j++)if(target.r[i][j]/2!=s.r[pi[i]][pi[j]]/2)allowed=false;
   if(!allowed)continue;
   for(int swapends=0;swapends<4;++swapends)for(int mirror=0;mirror<2;++mirror){
    int fix[9][9]{};array<int,9> rev{};bool fits=true;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
      const int r=target.r[i][j], tag=r/2;
      fix[i][j]=((r^s.r[pi[i]][pi[j]])&1)^mirror^(tag==1?(swapends>>i)&1:tag==2?(swapends>>j)&1:0);
      if(!i)rev[j]=fix[i][j];
    }
    for(int i=0;i<n&&fits;i++)for(int j=i+1;j<n;j++)if((rev[i]^rev[j])!=fix[i][j])fits=false;
    if(!fits)continue;
    Transform t;t.p.resize(tr);t.sign=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
        int a=pi[i],b=pi[j],c=pi[k],e=id[(1<<i)|(1<<j)|(1<<k)];
        t.p[e]=id[(1<<a)|(1<<b)|(1<<c)];
        t.sign|=U(rev[i]^rev[j]^rev[k]^(a>b)^(a>c)^(b>c))<<e;
    }
    if(none_of(ret.transforms.begin(),ret.transforms.end(),[&](const auto&v){return v.p==t.p&&v.sign==t.sign;}))ret.transforms.push_back(t);
   }
 }while(next_permutation(pi.begin(),pi.end()));
 assert(!ret.transforms.empty());return ret;
}
std::pair<std::string,U> canonical_frame(const Reorder&r,U w){
 U best=r.mask;
 for(const auto&t:r.transforms){
  U v=t.sign;
  for(size_t i=0;i<t.p.size();i++)v^=((w>>t.p[i])&1)<<i;
  if(v&1)v^=r.mask;
  best=std::min(best,v);
 }
 return {r.name,best};
}
