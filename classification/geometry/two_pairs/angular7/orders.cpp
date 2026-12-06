// Enumerate surviving seven-group determinant assignments for selected sign labels.
#define main grouped_shape_generator
#include "../shapes.cpp"
#undef main
#include <stdexcept>
struct Circuit {
    int mask;
    array<int,4> triple, label;
    array<vector<U>,8> bins;
};
int main(int argc,char**argv) {
    if(argc!=7) return 2;
    ifstream form_file(argv[1]), model_file(argv[2]), om_file(argv[3],ios::binary);
    ifstream bad_file(argv[4]), target_file(argv[5]);
    ofstream out(argv[6]);
    if(!form_file || !model_file || !om_file || !bad_file || !target_file || !out) return 2;
    vector<U> om;
    U w;while(om_file.read(reinterpret_cast<char*>(&w),sizeof(w))) om.push_back(w);
    if(om.size()!=1743360) return 3;
    const int nw=(om.size()+63)/64;
    string line; getline(model_file,line); map<string,int> ids;
    for(size_t p=0;(p=line.find('"',p))!=string::npos;++p){
        const size_t end=line.find('"',p+1);
        if(end==string::npos) return 3;
        int id=ids.size();
        ids.emplace(line.substr(p+1,end-p-1),id);
        p=end;
    }
    set<int>bad,targets;int b;
    while(bad_file>>b)bad.insert(b);
    while(target_file>>b)targets.insert(b);
    if(!bad_file.eof()||!target_file.eof()||targets.empty())return 3;
    map<string,set<int>> groups;
    while(getline(form_file,line)){
        const auto p=line.find(',');int label=stoi(line.substr(0,p));
        if(targets.count(label)) groups[line.substr(p+1)].insert(label);
    }
    array<int,128> triple{};int next=0;
    for(int m=0;m<128;++m)if(__builtin_popcount(unsigned(m))==3)triple[m]=next++;
    vector<Circuit> circuits;
    for(int m=0;m<128;m++)if(__builtin_popcount(unsigned(m))==4){
        Circuit c;c.mask=m;int j=0;
        for(int h=0;h<7;++h)if(m&(1<<h)){c.triple[j]=triple[m^(1<<h)];c.label[j++]=h;}
        for(auto&bin:c.bins)bin.resize(nw);
        for(size_t t=0;t<om.size();++t){
            int s=0;
            for(int v=1;v<4;++v)s|=((v^(om[t]>>c.triple[v])^(om[t]>>c.triple[0]))&1)<<(v-1);
            c.bins[s][t/64]|=U(1)<<(t%64);
        }
        circuits.push_back(move(c));
    }
    // A four-vector circuit can be extended with either sign on any fifth group.
    for(const auto&[name,branches]:groups){
        const auto g=parse(name);
        auto rejected=[&](int keep,int flip){
            auto key=canonical(sub(g,keep,flip),false);
            auto it=ids.find(key);return it!=ids.end()&&bad.count(it->second);
        };
        vector<U> possible(nw,~U(0));
        if(om.size()%64)possible.back()=(U(1)<<(om.size()%64))-1;
        for(const auto &c:circuits){
            int allowed=0;
            for(int s=0;s<8;s++){
                int flip=0;
                for(int j=1;j<4;++j)flip|=((s>>(j-1))&1)<<c.label[j];
                bool invalid=rejected(c.mask,flip);
                for(int h=0;h<7&&!invalid;++h)if(!(c.mask&(1<<h))){
                    int m=c.mask|(1<<h);invalid=rejected(m,flip)||rejected(m,flip|(1<<h));
                }
                if(!invalid)allowed|=1<<s;
            }
            if(allowed==255)continue;
            if(!allowed){fill(possible.begin(),possible.end(),0);break;}
            bool left=false;
            for(int j=0;j<nw;++j)if(possible[j]){
                U pass=0;
                for(int bits=allowed;bits;bits&=bits-1)pass|=c.bins[__builtin_ctz(unsigned(bits))][j];
                possible[j]&=pass;left|=bool(possible[j]);
            }
            if(!left)break;
        }
        for(int branch:branches){
            out<<branch<<","<<name;
            for(int j=0;j<nw;++j)for(U bins=possible[j];bins;bins&=bins-1)
                out<<","<<om[64*j+__builtin_ctzll(bins)];
            out<<"\n";
        }
    }
    return out?0:2;
}
