// Check the projection, archived restrictions and coordinate families on one specified frame.
#define main grouped_shapes_entry_point
#include "../../classification/geometry/two_pairs/shapes.cpp"
#undef main
#include "../../classification/geometry/doublet_splitters/angular46/relabel.hpp"
#include <stdexcept>

struct Cube { U fixed, free; };
const U full = (U(1) << 35) - 1;
map<string, Reorder> symmetry_cache;
map<string, set<U>> kernels;
map<string, vector<Cube>> layouts;

const Reorder& symmetry(const string& shape) {
    auto it = symmetry_cache.find(shape);
    if (it == symmetry_cache.end()) it = symmetry_cache.emplace(shape, maps(shape)).first;
    return it->second;
}

Cube transform(const Transform& t, Cube source) {
    Cube image{t.sign, 0};
    for (size_t i=0; i<t.p.size(); ++i) {
        image.fixed ^= ((source.fixed >> t.p[i]) & 1) << i;
        image.free |= ((source.free >> t.p[i]) & 1) << i;
    }
    return image;
}

bool matched(const Shape& shape, U word, int next) {
    for (int i=next; i<shape.n; ++i) {
        if (shape.ty[i]==3) continue;
        for (int type=0; type<=shape.ty[i]; ++type) {
            Shape s=shape; s.ty[i]=type;
            if (matched(s,word,i+1)) return true;
        }
        for (int end : {0,1}) {
            Shape s=shape; s.ty[i]=3;
            for (int j=0; j<s.n; ++j) {
                if (i!=j && s.r[i][j]/2==1)
                    s.r[i][j]=s.r[j][i]=(s.r[i][j]&1)^end;
            }
            if (matched(s,word,i+1)) return true;
        }
        return false;
    }
    // Check the canonical shape first, before enumerating its determinant actions.
    const string name=canonical(shape,true);
    auto words=kernels.find(name);
    auto families=layouts.find(name);
    if (words==kernels.end() && families==layouts.end()) return false;
    const auto& r=symmetry(repr(shape));
    if (words!=kernels.end() && words->second.count(canonical_frame(r,word).second))
        return true;
    if (families!=layouts.end()) for (const auto& t:r.transforms) {
        U image=transform(t,{word,0}).fixed;
        for (auto cube:families->second) {
            const U required=full^cube.free, mismatch=(image^cube.fixed)&required;
            if (!mismatch || mismatch==required) return true;
        }
    }
    return false;
}

void check(int label, const string& raw, U word, const string& strengthened,
           const set<U>& orders, const set<string>& forbidden) {
    if (!orders.count(word) && !orders.count(word^full))
        throw runtime_error("Determinant catalogue excludes "+to_string(label));
    const auto shape=parse(raw), wide=parse(strengthened);
    vector<int> triples;
    for (int t=0;t<128;++t) if (__builtin_popcount(unsigned(t))==3) triples.push_back(t);
    for (int keep=0;keep<128;++keep) {
        int n=__builtin_popcount(unsigned(keep));
        if (n<4) continue;
        U restricted=0; int j=0, flip=0;
        for (size_t i=0;i<triples.size();++i) if (!(triples[i]&~keep)) {
            restricted|=((word>>i)&1)<<j++;
        }
        if (n==4) {
            // The signed circuit coefficients alternate across the four omitted labels.
            int position=0, base=0;
            for (int h=0;h<7;++h) if ((keep>>h)&1) {
                auto i=find(triples.begin(),triples.end(),keep^(1<<h))-triples.begin();
                int bit=int((word>>i)&1)^(position++&1);
                if (position==1) base=bit;
                flip|=(bit^base)<<h;
            }
            auto bad=[&](int take,int signs){return forbidden.count(canonical(sub(shape,take,signs),false));};
            if (bad(keep,flip)) throw runtime_error("Forbidden four-group projection");
            for (int h=0;h<7;++h) if (!(keep&(1<<h))) {
                if (bad(keep|(1<<h),flip) || bad(keep|(1<<h),flip|(1<<h)))
                    throw runtime_error("Forbidden five-group extension");
            }
        }
        if (matched(sub(wide,keep,0),restricted,0))
            throw runtime_error("A registered restriction or family covers label "+to_string(label));
    }
}

int main(int argc, char**argv) {
    if (argc!=6) return 2;
    ifstream table(argv[1],ios::binary), projection(argv[2]), refs(argv[3]), families(argv[4]), rows(argv[5]);
    if (!table||!projection||!refs||!families||!rows) return 2;
    U word, free; string s;
    set<U> orders; while(table.read(reinterpret_cast<char*>(&word),sizeof(word))) orders.insert(word);
    if (orders.size()!=1743360) return 2;
    set<string> forbidden; while(projection>>s) forbidden.insert(s);
    while(refs>>s>>word) {
        const string kinds=s.substr(0,s.find('-'));
        if (kinds.size()-count(kinds.begin(),kinds.end(),'3')>2) continue;
        const auto& r=symmetry(s);
        kernels[r.name].insert(canonical_frame(r,word).second);
    }
    while(families>>s>>word>>free) {
        const auto& r=symmetry(s);
        for (const auto& t:r.transforms) layouts[r.name].push_back(transform(t,{word,free}));
    }
    if (forbidden.empty() || kernels.empty() || layouts.empty() || !projection.eof() ||
        !refs.eof() || !families.eof()) return 2;
    int label, checked=0; string upgraded;
    while(rows>>label>>s>>word>>upgraded) { check(label,s,word,upgraded,orders,forbidden); ++checked; }
    if (!rows.eof()||!checked) return 2;
    cout<<checked<<" projected frames survive the registered tests.\n";
}
