// Enumerate grouped masks on just the requested canonical representatives.
#define main enumerate_all_sign_labels
#include "forms.cpp"
#undef main

int main() {
    const std::vector<Perm> permutations;
    std::cout << "branch,grouped_mask\n";
    int label;
    Mask signing;
    while (std::cin >> label >> signing) {
        if (label < 0 || label >= 1024) return 2;
        std::set<Mask> found;
        for (int common : {-1, 1}) {
            Search search(signing, common, permutations, false);
            enumerate_forms(search, 511, found);
        }
        for (Mask group : found) std::cout << label << ',' << group << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
