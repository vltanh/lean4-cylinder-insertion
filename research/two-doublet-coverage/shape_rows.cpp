#define main archived_shapes_main
#include "shapes.cpp"
#undef main

int main() {
    string header, line;
    if (!getline(cin, header)) return 2;
    map<string, set<int>> labels;
    while (getline(cin, line)) {
        auto comma = line.find(',');
        if (comma == string::npos) return 2;
        int id = stoi(line.substr(0, comma));
        U mask = stoull(line.substr(comma + 1));
        labels[canonical(original(mask, 2), true)].insert(id);
    }
    for (auto const& [shape, ids] : labels)
        for (int id : ids) cout << id << ',' << shape << '\n';
}
