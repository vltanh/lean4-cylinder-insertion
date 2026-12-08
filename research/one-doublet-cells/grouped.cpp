// Enumerate the grouping and either possible intrinsic coorientation of the pair.
#define main original_shapes_main
#include "shapes.cpp"
#undef main

int main() {
    int label;
    U mask;
    while (std::cin >> label >> mask) {
        std::set<std::string> patterns;
        for (int a = 0; a < 9; ++a) {
            for (int b = a + 1; b < 9; ++b) {
                std::vector<int> order{a, b};
                for (int j = 0; j < 9; ++j)
                    if (j != a && j != b) order.push_back(j);
                for (int invert = 0; invert < 2; ++invert) {
                    U grouped = 0;
                    for (int i = 0; i < 9; ++i)
                        for (int j = i+1; j < 9; ++j) {
                            int bit = sgn(mask, order[i], order[j]) ^ (invert && (i == 1 || j == 1));
                            grouped |= U(bit) << index(i,j);
                        }
                    patterns.insert(canonical(original(grouped, 1), true));
                }
            }
        }
        for (const auto& name : patterns) std::cout << label << ' ' << name << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
