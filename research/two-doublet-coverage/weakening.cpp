#define main archived_shapes_main
#include "shapes.cpp"
#undef main

// Model names in this stage have already been reoriented by the signs of a
// dependence. Group direction switches are therefore disabled in canonical().
bool implies_kernel(const Shape& original, Shape current, int i, const string& goal) {
    if (i == current.n) return canonical(current, false) == goal;
    if (original.ty[i] == 3) return implies_kernel(original, current, i + 1, goal);
    for (int width = original.ty[i]; width >= 0; --width) {
        Shape next = current;
        next.ty[i] = width;
        if (implies_kernel(original, next, i + 1, goal)) return true;
    }
    for (int endpoint : {0, 1}) {
        Shape next = current;
        next.ty[i] = 3;
        for (int j = 0; j < current.n; ++j) {
            if (i != j && current.r[i][j] / 2 == 1) {
                int sign = (current.r[i][j] & 1) ^ endpoint;
                next.r[i][j] = next.r[j][i] = sign;
            }
        }
        if (implies_kernel(original, next, i + 1, goal)) return true;
    }
    return false;
}
int main() {
    string model, kernel;
    while (cin >> model >> kernel) {
        auto shape = parse(model);
        if (!implies_kernel(shape, shape, 0, kernel)) return 1;
    }
    return cin.eof() ? 0 : 2;
}
