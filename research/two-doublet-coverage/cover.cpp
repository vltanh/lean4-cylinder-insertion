// Map the surviving seven-direction systems to certified restrictions of their stars.
#define main archived_shape_generator
#include "../../classification/geometry/two_pairs/shapes.cpp"
#undef main
#include "../../classification/geometry/doublet_splitters/angular46/relabel.hpp"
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
    array<int, 128> triple_index{};
    int next = 0;
    for (unsigned m = 0; m < 128; ++m)
        if (__builtin_popcount(m) == 3) triple_index[m] = next++;
    vector<Test> tests;
    for (unsigned keep = 0; keep < 128; ++keep) {
        const int n = __builtin_popcount(keep);
        if (n < 4) continue;
        Test test;
        for (unsigned m = 0; m < 128; ++m)
            if ((m & ~keep) == 0 && __builtin_popcount(m) == 3)
                test.triples.push_back(triple_index[m]);

        Shape selected = sub(shape, keep, 0);
        set<string> variants;
        if (n == 7) variants.insert(repr(selected));
        else weaken(selected, 0, variants);
        for (const string& variant : variants) {
            const auto& blocked = restrictions.forbidden(variant);
            test.excluded.insert(blocked.begin(), blocked.end());
        }
        if (!test.excluded.empty()) tests.push_back(move(test));
    }
    return tests;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    ifstream checked(argv[1]), survivors(argv[2]);
    if (!checked || !survivors) return 2;
    string shape;
    U word;
    KernelTable kernels;
    while (checked >> shape >> word) {
        const auto sym = maps(shape);
        auto [name, image] = canonical_frame(sym, word);
        kernels[name].insert(image);
    }
    if (!checked.eof() || kernels.empty()) return 2;
    Restrictions restrictions(kernels);
    map<string, vector<Test>> compiled;
    map<int, int> totals;
    int label;
    while (survivors >> label >> shape >> word) {
        if (shape.find('-') != 7 || word >= (U(1) << 35)) return 2;
        auto [it, fresh] = compiled.try_emplace(shape);
        if (fresh) it->second = rules(parse(shape), restrictions);
        if (none_of(it->second.begin(), it->second.end(),
                    [word](const Test& t) { return t.rejects(word); })) {
            cerr << "Uncovered " << label << ' ' << shape << ' ' << word << '\n';
            return 1;
        }
        ++totals[label];
    }
    if (!survivors.eof()) return 2;
    for (auto [b, count] : totals) cout << b << ' ' << count << '\n';
}
