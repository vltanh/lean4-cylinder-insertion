// Map the surviving seven-direction systems to certified restrictions of their stars.
#define main archived_shape_generator
#include "shapes.cpp"
#undef main
#include "relabel.hpp"
#include <stdexcept>
#include <unordered_set>

using KernelTable = map<string, set<U>>;

class Restrictions {
    KernelTable kernels;
    map<string, unordered_set<U>> cache;

public:
    explicit Restrictions(const KernelTable& checked) : kernels(checked) {}

    const unordered_set<U>& forbidden(const string& name) {
        auto [slot, fresh] = cache.try_emplace(name);
        if (!fresh) return slot->second;
        const auto symmetry = maps(name);
        auto known = kernels.find(symmetry.name);
        if (known == kernels.end()) return slot->second;
        for (U canonical_word : known->second) {
            for (const auto& transform : symmetry.transforms) {
                U raw = 0;
                for (size_t j = 0; j < transform.p.size(); ++j)
                    raw |= ((canonical_word ^ transform.sign) >> j & 1) << transform.p[j];
                slot->second.insert(raw);
                slot->second.insert(raw ^ symmetry.mask);
            }
        }
        return slot->second;
    }
};

void weaken(const Shape& shape, int i, set<string>& result) {
    if (i == shape.n) {
        result.insert(repr(shape));
        return;
    }
    if (shape.ty[i] == 3) {
        weaken(shape, i + 1, result);
        return;
    }
    // Either keep both feet with a weaker lower separation, or keep one foot.
    for (int type = 0; type <= shape.ty[i]; ++type) {
        Shape reduced = shape;
        reduced.ty[i] = type;
        weaken(reduced, i + 1, result);
    }
    for (int endpoint : {0, 1}) {
        Shape reduced = shape;
        reduced.ty[i] = 3;
        for (int j = 0; j < shape.n; ++j) {
            if (j != i && shape.r[i][j] / 2 == 1) {
                int sign = (shape.r[i][j] & 1) ^ endpoint;
                reduced.r[i][j] = reduced.r[j][i] = sign;
            }
        }
        weaken(reduced, i + 1, result);
    }
}

struct Test {
    vector<int> triples;
    unordered_set<U> excluded;

    bool rejects(U word) const {
        U restricted = 0;
        for (size_t j = 0; j < triples.size(); ++j)
            restricted |= ((word >> triples[j]) & 1) << j;
        return excluded.count(restricted);
    }
};

vector<Test> rules(const Shape& shape, Restrictions& restrictions) {
    array<int, 256> triple_index{};
    int next = 0;
    for (unsigned m = 0; m < 256; ++m)
        if (__builtin_popcount(m) == 3) triple_index[m] = next++;
    vector<Test> tests;
    for (unsigned keep = 0; keep < 255; ++keep) {
        const int n = __builtin_popcount(keep);
        if (n < 4) continue;
        Test test;
        for (unsigned m = 0; m < 256; ++m)
            if ((m & ~keep) == 0 && __builtin_popcount(m) == 3)
                test.triples.push_back(triple_index[m]);

        Shape selected = sub(shape, keep, 0);
        set<string> variants;
        weaken(selected, 0, variants);
        for (const string& variant : variants) {
            const auto& blocked = restrictions.forbidden(variant);
            test.excluded.insert(blocked.begin(), blocked.end());
        }
        if (!test.excluded.empty()) tests.push_back(move(test));
    }
    return tests;
}

#include <functional>

using TripleRule = std::array<int, 6>;
struct PlueckerRule {
    TripleRule terms{};
    std::array<int, 3> signs{};
};
struct ProjectionRule {
    std::array<int, 4> triples{};
    std::array<bool, 16> forbidden{};
};

constexpr unsigned direction_count = 8;
constexpr unsigned subset_count = 1u << direction_count;
constexpr unsigned triple_count = 56;

class DirectionSearch {
    std::array<int, subset_count> triple_index{};
    std::array<std::vector<PlueckerRule>, triple_count> pluecker;
    std::array<std::vector<ProjectionRule>, triple_count> projections;
    std::array<std::vector<Test>, triple_count> restrictions;
    std::vector<U> surviving;

    bool valid(unsigned at, U word) const {
        for (const auto& rule : pluecker[at]) {
            std::array<int, 3> signs{};
            for (int term=0; term<3; ++term) {
                signs[term] = rule.signs[term]
                    ^ ((word >> rule.terms[2*term]) & 1)
                    ^ ((word >> rule.terms[2*term+1]) & 1);
            }
            if (signs[0] == signs[1] && signs[1] == signs[2]) return false;
        }
        for (const auto& rule : projections[at]) {
            unsigned subword = 0;
            for (unsigned j=0; j<4; ++j)
                subword |= ((word >> rule.triples[j]) & 1) << j;
            if (rule.forbidden[subword]) return false;
        }
        for (const auto& restriction : restrictions[at])
            if (restriction.rejects(word)) return false;
        return true;
    }

    void visit(unsigned at, U word) {
        ++visits;
        if (at == triple_count) {
            surviving.push_back(word);
            return;
        }
        // Global reversal of all eight direction vectors fixes crossing signs
        // and complements every triple sign.
        for (unsigned bit=0; bit<=(at != 0); ++bit) {
            U next = word | (U(bit) << at);
            if (valid(at, next)) visit(at+1, next);
        }
    }

public:
    U visits = 0;
    DirectionSearch(const Shape& shape, Restrictions& kernels,
                    const std::set<std::string>& projection_kernels) {
        int next = 0;
        for (unsigned m=0; m<subset_count; ++m)
            if (__builtin_popcount(m) == 3) triple_index[m]=next++;
        for (unsigned m=0; m<subset_count; ++m) {
            if (__builtin_popcount(m) != 4) continue;
            std::vector<int> labels;
            for (unsigned i=0; i<direction_count; ++i)
                if (m & (1u << i)) labels.push_back(i);
            // The three products are [iab][icd], -[iac][ibd], [iad][ibc].
            const std::array<int,6> left{0,2,0,1,0,1};
            const std::array<int,6> right{1,3,2,3,3,2};
            for (unsigned i=0; i<direction_count; ++i) {
                if (m & (1u << i)) continue;
                PlueckerRule rule;
                rule.signs[1] = 1;
                for (unsigned t=0; t<6; ++t) {
                    unsigned a=labels[left[t]], b=labels[right[t]];
                    rule.terms[t]=triple_index[(1u<<i)|(1u<<a)|(1u<<b)];
                    rule.signs[t/2] ^= (i>a) ^ (i>b) ^ (a>b);
                }
                int last=*std::max_element(rule.terms.begin(),rule.terms.end());
                pluecker[last].push_back(rule);
            }
            ProjectionRule rule;
            unsigned j=0;
            for (unsigned t=0; t<subset_count; ++t)
                if ((t & ~m)==0 && __builtin_popcount(t)==3)
                    rule.triples[j++]=triple_index[t];
            auto invalid = [&](unsigned retained, unsigned reversals) {
                return projection_kernels.count(canonical(sub(shape,retained,reversals),false))!=0;
            };
            for (unsigned signs=0; signs<16; ++signs) {
                unsigned flips=0;
                for (unsigned k=0;k<4;++k)
                    flips |= (((signs>>(3-k)) ^ k)&1) << labels[k];
                bool reject=invalid(m,flips);
                for (unsigned k=0;k<direction_count && !reject;++k) {
                    if (m & (1u<<k)) continue;
                    unsigned enlarged=m|(1u<<k);
                    reject=invalid(enlarged,flips) || invalid(enlarged,flips|(1u<<k));
                }
                rule.forbidden[signs]=reject;
            }
            if (std::any_of(rule.forbidden.begin(),rule.forbidden.end(),[](bool b){return b;}))
                projections[rule.triples.back()].push_back(rule);
        }
        for (auto& test : rules(shape,kernels))
            restrictions[test.triples.back()].push_back(std::move(test));
    }

    const std::vector<U>& enumerate() {
        visit(0,0);
        return surviving;
    }
};

int main(int argc,char** argv) {
    if (argc != 4) return 2;
    std::ifstream input_kernels(argv[1]), input_projections(argv[2]), input_shapes(argv[3]);
    if (!input_kernels || !input_projections || !input_shapes) return 2;
    KernelTable table;
    U word;
    std::string name;
    while (input_kernels >> name >> word) {
        const auto key=canonical_frame(maps(name),word);
        table[key.first].insert(key.second);
    }
    if (!input_kernels.eof()) return 2;
    std::set<std::string> bad;
    while (input_projections >> name) bad.insert(name);
    if (!input_projections.eof()) return 2;
    Restrictions kernels(table);
    int label;
    while (input_shapes >> label >> name) {
        if (name.find('-') != direction_count) return 2;
        DirectionSearch search(parse(name),kernels,bad);
        const auto& live = search.enumerate();
        std::cout << label << ' ' << name << ' ' << live.size() << ' ' << search.visits;
        for (auto w : live) std::cout << ' ' << w;
        std::cout << '\n';
    }
    return input_shapes.eof() ? 0 : 2;
}
