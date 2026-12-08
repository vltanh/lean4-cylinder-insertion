// Further tests on a positive, two-connected support with no adjacent degree-two
// vertices. Include after ears.cpp. "contacts" can be the current mandatory
// equality graph, or just the support for a weaker, still valid cover.
bool turning_assignment_possible(Mask support, Mask contacts, const int degree[9],
                                const Mask adj[9], Mask degree_two, Mask active,
                                std::vector<Mask>* retained = nullptr) {
    if(retained) retained->clear();
    if (!degree_two) { if(retained) retained->push_back(0); return true; }
    struct Bond {int a, b, low;};
    std::vector<Bond> bonds;
    Mask forced_turn = 0, forced_nonturn = 0, hubs = active & ~degree_two;
    for (int i=0;i<9;++i) if (degree[i]>=3) {
        for (int j=i+1;j<9;++j)
            if (degree[j]>=3 && (support & edge(i,j))) bonds.push_back({i,j,-1});
    }
    for (int c=0;c<9;++c) if (degree[c]==2) {
        int a=__builtin_ctzll(adj[c]), b=__builtin_ctzll(adj[c]&(adj[c]-1));
        bonds.push_back({a,b,c});
        Mask common = adj[a]&adj[b]&degree_two;
        if (__builtin_popcountll(common)>4) return false; // All common lows must turn.
        if ((contacts&edge(a,b)) || (common&(common-1))) forced_turn|=Mask(1)<<c;
    }
    // Enumerate two-bond cuts after suppressing degree-two vertices. A direct
    // edge has its original torque; a path through one low transmits one torque.
    std::vector<std::pair<int,Mask>> cut_triples;
    Mask keep=hubs^(hubs&(-hubs));
    for (Mask side=keep;side;side=(side-1)&keep) {
        int cross[2],count=0;
        for (int i=0;i<(int)bonds.size();++i) {
            const auto &b=bonds[i];
            if (!(((side>>b.a)^(side>>b.b))&1)) continue;
            if (++count>2) break;
            cross[count-1]=i;
        }
        if (count!=2) continue;
        auto p=bonds[cross[0]],q=bonds[cross[1]];
        if (p.low<0) std::swap(p,q);
        if (p.low<0) continue;
        if (q.low>=0) forced_nonturn|=(Mask(1)<<p.low)|(Mask(1)<<q.low);
        else cut_triples.push_back({p.low,(Mask(1)<<p.low)|(Mask(1)<<q.a)|(Mask(1)<<q.b)});
    }
    if (forced_turn&forced_nonturn) return false;
    Mask optional=degree_two&~(forced_turn|forced_nonturn);
    for (Mask choice=optional;;choice=(choice-1)&optional) {
        Mask nonturn=forced_nonturn|choice,turn=degree_two&~nonturn;
        bool ok=__builtin_popcountll(active&~nonturn)>=4;
        for(int i=0;i<9 && ok;++i)
            if (degree[i]==3 && (adj[i]&turn)==adj[i]) ok=false;
        std::vector<Mask> planes;
        for(const auto &b:bonds) if(b.low>=0 && (nonturn&(Mask(1)<<b.low)))
            planes.push_back(adj[b.low]|(Mask(1)<<b.low));
        for(const auto &p:cut_triples) if(turn&(Mask(1)<<p.first)) planes.push_back(p.second);
        Mask heavy=0;
        for(size_t i=0;i<planes.size() && ok;++i) {
            Mask t=planes[i];
            for(size_t j=0;j<i;++j)
                if(t!=planes[j] && __builtin_popcountll(t&planes[j])>=2) ok=false;
            for(const auto &b:bonds) if(b.low>=0 && (turn&(Mask(1)<<b.low))
                    && t==(adj[b.low]|(Mask(1)<<b.low))) ok=false;
            Mask pairs=0;
            for(int a=0;a<9;++a) if(t&(Mask(1)<<a))
                for(int b=a+1;b<9;++b) if(t&(Mask(1)<<b)) pairs|=edge(a,b);
            int hits=__builtin_popcountll(pairs&contacts);
            if(hits==3) ok=false;
            if(hits==2) heavy|=pairs&~contacts;
        }
        // Anchors at distance 2R cannot both touch one turning foot: the
        // foot would be the unique midpoint and its two normals opposite.
        for(const auto &b:bonds)
            if(b.low>=0 && (turn&(Mask(1)<<b.low)) && (heavy&edge(b.a,b.b))) ok=false;
        if(ok) {
            if(!retained) return true;
            retained->push_back(nonturn);
        }
        if(!choice) break;
    }
    return retained && !retained->empty();
}
