// Both endpoints of a parallel pair use the same direction and independent foot phases.
#define CYLINDER_PAIRED_LIBRARY
#include "../straddled-outsiders/paired_order.cpp"
#include <fstream>

using Placement = std::array<int, 7>;
using GroupOrder = std::array<int, 7>;
using Candidates = std::array<std::vector<int>, 7>;

constexpr int pivot_group = 1;
int minimum_width_grid, maximum_width_grid;
bool shared_straddled, mutually_exterior, narrow_pivot, normalized_pair;
int initial_left, initial_right, aligned_left, aligned_right;
int minimum_positive, maximum_positive;
size_t permanent_boxes;
std::vector<int> direction_indices;
size_t direction_count;
std::vector<unsigned char> determinant_cache;

int orientation_at(int group, int box) {
    const int exterior_side = refined_boxes[box].ext;
    return crossing_orientation * crossing[pivot_group][group][0][0]
           * (exterior_side ? -exterior_side : 1);
}

int orientation_at(const Placement& placed, const GroupOrder& groups, int slot) {
    // The direction of the incoming pair is set by its first endpoint.
    if (slot == 1) slot = 0;
    return orientation_at(groups[slot], placed[slot]);
}

int direction_determinant(const Box& a, const Box& b, const Box& c) {
    const auto value = a.cb * b.sb * c.sb * sine(c.a.lo - b.a.hi, c.a.hi - b.a.lo)
                     + b.cb * c.sb * a.sb * sine(a.a.lo - c.a.hi, a.a.hi - c.a.lo)
                     + c.cb * a.sb * b.sb * sine(b.a.lo - a.a.hi, b.a.hi - a.a.lo);
    return interval_sign(value.lo, value.hi);
}

void index_coarse_directions() {
    std::map<std::array<int, 4>, int> indices;
    for (const auto& box : base_boxes) {
        const auto& direction = box.p;
        auto entry = indices.try_emplace({direction.a.lo, direction.a.hi, direction.b.lo, direction.b.hi},
                                         indices.size());
        direction_indices.push_back(entry.first->second);
    }
    direction_count = indices.size();
    determinant_cache.resize(direction_count * direction_count * direction_count);
}

int coarse_determinant(int i, int j, int k) {
    size_t key = (direction_indices[i] * direction_count + direction_indices[j]) * direction_count
                 + direction_indices[k];
    auto& value = determinant_cache[key];
    if (!value) value = direction_determinant(base_boxes[i].p, base_boxes[j].p, base_boxes[k].p);
    return value;
}

bool endpoint_projections(const Box& left, const Box& right, const Box& other,
                          int branch, int sign, bool straddled) {
    const auto sin_a = sine(other.a.lo - left.a.hi, other.a.hi - left.a.lo);
    const auto cos_a = cosine(other.a.lo - left.a.hi, other.a.hi - left.a.lo);
    const auto sin_b = sine(other.b.lo - left.b.hi, other.b.hi - left.b.lo);
    const auto versine = Interval{scale, scale} - cos_a;
    const auto g = sin_b - left.cb * other.sb * versine;
    if (!normalized_pair && !straddled) {
        // In the incoming pair's transverse plane, mid is the angle of an
        // unoriented perpendicular to its chord. An exterior common normal
        // lies within 103.6 degrees minus the incoming half-width of this line.
        const int mid_lo = floor_div(left.f.lo + right.f.lo, 2);
        const int mid_hi = ceil_div(left.f.hi + right.f.hi, 2);
        const auto mid_sin = sine(mid_lo, mid_hi), mid_cos = cosine(mid_lo, mid_hi);
        const auto normal_transverse = sin_a * other.sb;
        const auto toward_mid = mid_sin * g - mid_cos * normal_transverse;
        const auto toward_chord = mid_cos * g + mid_sin * normal_transverse;
        // 103.625 degrees is an outward bound for 103.6 degrees.
        const int angle = (103 * grid + 5 * grid / 8) - minimum_width_grid / 2;
        if (nearest(toward_chord) * sin_at(half - angle).lo
                > magnitude(toward_mid) * sin_at(angle).hi) return false;
        if (maximum_width_grid < 152 * grid + 1) {
            // This input case has four exterior feet on one side. Its width
            // is below 152 degrees, so each exterior foot is negative.
            const auto mid_sign = cosine(floor_div(left.f.lo - right.f.hi, 2),
                                         ceil_div(left.f.hi - right.f.lo, 2));
            const auto oriented = toward_mid * mid_sign;
            if ((sign > 0 ? oriented.hi : -oriented.lo) < 0) return false;
        }
    }
    const auto k = -sin_b - other.cb * left.sb * versine;
    const auto dot = left.sb * other.sb * cos_a + left.cb * other.cb;
    const auto cross_squared = max({Z(0), scale * scale - square(magnitude(dot)),
        square(nearest(g)) + square(nearest(sin_a * other.sb)),
        square(nearest(k)) + square(nearest(sin_a * left.sb))});

    if (normalized_pair) {
        // The minimum of the two signed projections is their mean minus half
        // their absolute difference. Their phases are f and f + 45 degrees.
        const int delta = 45 * grid / 2;
        const auto mid_sin = sine(left.f.lo + delta, left.f.hi + delta);
        const auto mid_cos = cosine(left.f.lo + delta, left.f.hi + delta);
        const auto transverse = sin_a * other.sb;
        const auto center = (mid_sin * g - mid_cos * transverse) * sin_at(half - delta);
        const auto difference = (mid_cos * g + mid_sin * transverse) * sin_at(delta);
        const auto remote = other.sf * k + sin_a * (branch > 0 ? other.cf : -other.cf) * left.sb;
        const auto mean = center + remote;
        const Z upper = (sign > 0 ? mean.hi : -mean.lo) - nearest(difference);
        if (upper < 0 || Big(upper) * upper * scale * scale < Big(chord_floor) * chord_floor * cross_squared)
            return false;
    }

    // Simultaneous signed clearances bound the sum or the difference of the
    // two numerators in feasible_signs(), with one common cross-product norm.
    const auto heights = straddled ? left.sf - right.sf : left.sf + right.sf;
    const auto transverse = straddled ? left.cf - right.cf : left.cf + right.cf;
    auto numerator = heights * g - sin_a * transverse * other.sb;
    if (!straddled) {
        const auto other_transverse = branch > 0 ? other.cf : -other.cf;
        const auto other_term = other.sf * k + sin_a * other_transverse * left.sb;
        numerator = numerator + other_term + other_term;
    }
    const Z upper = sign > 0 ? numerator.hi : -numerator.lo;
    return upper >= 0 && Big(upper) * upper * scale * scale
                         >= Big(4) * chord_floor * chord_floor * cross_squared;
}

bool nested_tilts(const Box& anchor, const Box& other, int group) {
    const auto dot = anchor.cb * other.cb + anchor.sb * other.sb
                     * cosine(anchor.a.lo - other.a.hi, anchor.a.hi - other.a.lo);
    Interval smaller{square(nearest(anchor.sb)), square(magnitude(anchor.sb))};
    Interval larger{max(Z(0), scale * scale - square(magnitude(dot))),
                    max(Z(0), scale * scale - square(nearest(dot)))};
    if (mutually_exterior) {
        if (crossing[pivot_group][group][0][0] == crossing[pivot_group][group][1][0]) return true;
        if (!narrow_pivot) larger = {square(nearest(other.sb)), square(magnitude(other.sb))};
        return Big(smaller.lo) * 10000 <= Big(larger.hi) * 58 * 58;
    }
    if (crossing[pivot_group][group][0][0] == crossing[pivot_group][group][1][0]) swap(smaller, larger);
    return Big(smaller.lo) * 10000 * 10000 <= Big(larger.hi) * 4845 * 4845;
}

bool valid_at(const Placement& placed, const GroupOrder& groups, int last, bool coarse, int changed = -1) {
    const bool check_all = changed < 2 || changed == last;
    const auto& other = refined_boxes[placed[last]];
    const int group = groups[last], sense = orientation_at(placed, groups, last);
    const int sign = crossing_orientation * orientation_at(placed, groups, 0) * sense * crossing[0][group][0][0];
    const bool split = crossing[0][group][0][0] != crossing[0][group][1][0];
    const auto& anchor = refined_boxes[placed[0]].p;
    if (check_all && !endpoint_projections(anchor, refined_boxes[placed[1]].p, other.p, other.s, sign, split)) return false;
    if (check_all && split && !nested_tilts(anchor, other.p, group)) return false;
    for (int i = 0; i < last; ++i) {
        const int first = placed[i], sense_i = orientation_at(placed, groups, i);
        if (check_all || i == changed) {
            const int available = coarse ? pair_signs[first][placed[last]] : compatible_signs(first, placed[last]);
            const int required = crossing_orientation * sense_i * sense * crossing[groups[i]][group][i == 1][0];
            if (!(available & sign_mask(required))) return false;
            if (i != 1) {
                const auto& a = refined_boxes[first].p;
                const int pivot_sign = order_orientation * sense_i * sense * order[pivot_group][groups[i]][group];
                const auto pivot_det = sine(other.p.a.lo - a.a.hi, other.p.a.hi - a.a.lo);
                if (!(interval_sign(pivot_det.lo, pivot_det.hi) & sign_mask(pivot_sign))) return false;
            }
        }
        if (i == 1) continue;
        const auto& a = refined_boxes[first].p;
        for (int j = 0; j < i; ++j) {
            if (j == 1 || (!check_all && i != changed && j != changed)) continue;
            const int required_det = order_orientation * sense_i * sense * orientation_at(placed, groups, j)
                                     * order[groups[j]][groups[i]][group];
            if (!required_det) continue;
            const int possible = coarse ? coarse_determinant(placed[j], first, placed[last])
                                        : direction_determinant(refined_boxes[placed[j]].p, a, other.p);
            if (!(possible & sign_mask(required_det))) return false;
        }
    }
    return true;
}

bool refine_placement(Placement placed, const GroupOrder& groups, int count, int remaining_depth, int changed = -1) {
    if (normalized_pair && placed[0] == initial_left && placed[1] == initial_right) {
        placed[0] = aligned_left;
        placed[1] = aligned_right;
    }
    if (count == 7) ++nodes;
    for (int i = 0; i < count; ++i) if (placed[i] < 0) return false;
    const auto p = refined_boxes[placed[0]].p.f, q = refined_boxes[placed[1]].p.f;
    const int lower = p.lo - q.hi, upper = p.hi - q.lo;
    const int turn = 360 * grid;
    auto overlaps = [&](int a, int b) { return upper >= a && lower <= b; };
    if (!overlaps(minimum_width_grid, maximum_width_grid)
            && !overlaps(turn - maximum_width_grid, turn - minimum_width_grid)
            && !overlaps(-maximum_width_grid, -minimum_width_grid)
            && !overlaps(-turn + minimum_width_grid, -turn + maximum_width_grid)) return false;
    for (int i = std::max(changed, 2); i < count; ++i) if (!valid_at(placed, groups, i, false, changed)) return false;
    if (remaining_depth == 0) return true;

    int widest = 0, owner = -1, dimension = -1;
    for (int i = 0; i < count; ++i) {
        if (normalized_pair && i == 1) continue;
        const auto& box = refined_boxes[placed[i]].p;
        std::array<Range, 3> coordinates{box.a, box.b, box.f};
        for (int j = i == 1 ? 2 : 0; j < 3; ++j) {
            const int size = coordinates[j].hi - coordinates[j].lo;
            if (size > widest) {
                widest = size;
                owner = i;
                dimension = j;
            }
        }
    }
    if (widest < 8) return true;
    for (bool upper_half : {false, true}) {
        auto child = placed;
        child[owner] = child_box(placed[owner], dimension, upper_half);
        if (owner == 0 && (dimension < 2 || normalized_pair)) child[1] = child_box(placed[1], dimension, upper_half);
        if (refine_placement(child, groups, count, remaining_depth - 1, owner)) return true;
    }
    return false;
}

void clear_refinement_cache() {
    if (refined_boxes.size() <= 65000 && sign_cache.size() <= 350000) return;
    refined_boxes.erase(refined_boxes.begin() + permanent_boxes, refined_boxes.end());
    child_cache.clear();
    sign_cache.clear();
}

bool coarse_pair(const Placement& placed, const GroupOrder& groups, int count,
                 int first_group, int first, int second_group, int second) {
    const int senses = orientation_at(first_group, first) * orientation_at(second_group, second);
    if (!(pair_signs[first][second] & sign_mask(crossing_orientation * senses
                                                * crossing[first_group][second_group][0][0]))) return false;
    if (!(pivot_signs[first][second] & sign_mask(order_orientation * senses
                                                 * order[pivot_group][first_group][second_group]))) return false;
    for (int k = 0; k < count; ++k) {
        if (k == 1) continue;
        const int required = order_orientation * orientation_at(placed, groups, k) * senses
                             * order[groups[k]][first_group][second_group];
        if (required && !(coarse_determinant(placed[k], first, second) & sign_mask(required))) return false;
    }
    return true;
}

bool place_singletons(Placement& placed, GroupOrder groups, const Candidates& choices, int slot, int positive) {
    const auto smallest = min_element(groups.begin() + slot, groups.end(),
        [&](int i, int j) { return choices[i].size() < choices[j].size(); });
    iter_swap(groups.begin() + slot, smallest);
    const int group = groups[slot];
    for (int box : choices[group]) {
        placed[slot] = box;
        const int used = positive + (base_boxes[box].ext > 0);
        if (used > maximum_positive) continue;
        if (slot == 6) {
            if (used < minimum_positive) continue;
            clear_refinement_cache();
            ++assignments;
            if (refine_placement(placed, groups, 7, 1000)) return true;
            continue;
        }
        Candidates next;
        int min_positive = used, max_positive = used;
        bool possible = true;
        for (int j = slot + 1; j < 7; ++j) {
            const int group_j = groups[j];
            bool can_be_positive = false, can_be_nonpositive = false;
            for (int neighbor : choices[group_j]) {
                if (!coarse_pair(placed, groups, slot, group, box, group_j, neighbor)) continue;
                can_be_positive |= base_boxes[neighbor].ext > 0;
                can_be_nonpositive |= base_boxes[neighbor].ext <= 0;
                next[group_j].push_back(neighbor);
            }
            if (next[group_j].empty()) {
                possible = false;
                break;
            }
            min_positive += !can_be_nonpositive;
            max_positive += can_be_positive;
        }
        if (!possible || min_positive > maximum_positive || max_positive < minimum_positive) continue;
        if (slot >= 3) {
            clear_refinement_cache();
            const int limit = slot <= 4 ? 10 : 7;
            if (!refine_placement(placed, groups, slot + 1, limit)) continue;
        }
        if (place_singletons(placed, groups, next, slot + 1, used)) return true;
    }
    return false;
}

bool read_case(const char* path) {
    std::ifstream input(path);
    std::string shape;
    W word, free_bits;
    if (!(input >> shape >> word >> free_bits >> minimum_positive >> maximum_positive) || shape.size() != 29 || shape[7] != '-') return false;
    mutually_exterior = shape[8] == '0' || shape[8] == '1';
    normalized_pair = shape == "0233333-000000012230111010001" || shape == "0233333-000000022330101110011";
    narrow_pivot = mutually_exterior && shape[1] == '1';
    if (mutually_exterior) {
        if (!normalized_pair && shape.substr(0, 8) != "1233333-" && shape.substr(0, 8) != "2133333-") return false;
    } else if ((shape[0] != '1' && shape[0] != '2') || shape.substr(1, 6) != "233333") return false;
    if ((word | free_bits) >= (W(1) << 35)) return false;
    if (minimum_positive < (narrow_pivot ? 0 : 1) || maximum_positive > 2 || minimum_positive > maximum_positive) return false;
    int lower_quarters, upper_quarters;
    if (!(input >> lower_quarters >> upper_quarters) || lower_quarters < (normalized_pair ? 180 : 396)
            || upper_quarters > 720 || lower_quarters > upper_quarters) return false;
    if (normalized_pair && (lower_quarters != 180 || upper_quarters != 180)) return false;
    minimum_width_grid = lower_quarters * (grid / 4);
    maximum_width_grid = upper_quarters * (grid / 4);
    int index = 0;
    for (unsigned mask = 0; mask < 128; ++mask) {
        if (__builtin_popcount(mask) != 3) continue;
        for (int i = 0; i < 7; ++i) for (int j = 0; j < 7; ++j) for (int k = 0; k < 7; ++k) {
            if (((1u << i) | (1u << j) | (1u << k)) != mask) continue;
            const int bit = ((word >> index) & 1) ^ (i > j) ^ (i > k) ^ (j > k);
            order[i][j][k] = ((free_bits >> index) & 1) ? 0 : 1 - 2 * bit;
        }
        ++index;
    }
    index = 8;
    for (int g = 0; g < 7; ++g) for (int h = g + 1; h < 7; ++h) {
        const int code = shape[index++] - '0';
        if (code < 0 || code > 5) return false;
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
            const int bit = (code & 1) ^ (code / 2 == 1 && i) ^ (code / 2 == 2 && j);
            crossing[g][h][i][j] = crossing[h][g][j][i] = 1 - 2 * bit;
        }
    }
    int straddled = 0;
    for (int g = 2; g < 7; ++g) straddled += crossing[1][g][0][0] != crossing[1][g][1][0];
    for (int g = 2; g < 7; ++g)
        shared_straddled |= crossing[0][g][0][0] != crossing[0][g][1][0]
                         && crossing[1][g][0][0] != crossing[1][g][1][0];
    if (normalized_pair) return true;
    if (mutually_exterior) return shared_straddled && straddled >= 1 && straddled <= 5;
    return straddled >= 2 && straddled <= 5 && crossing[0][1][0][0] != crossing[0][1][1][0];
}

bool survives(int first, int second) {
    for (int crossing_sense : {-1, 1}) for (int order_sense : {-1, 1}) {
        crossing_orientation = crossing_sense;
        order_orientation = order_sense;
        Placement placed{first, second};
        GroupOrder groups{0, 0, 2, 3, 4, 5, 6};
        if (!refine_placement(placed, groups, 2, 0)) continue;
        Candidates candidates;
        for (int g = 2; g < 7; ++g) {
            const bool straddled = crossing[pivot_group][g][0][0] != crossing[pivot_group][g][1][0];
            groups[2] = g;
            for (int i = 0; i < static_cast<int>(base_boxes.size()); ++i) {
                if (straddled != (base_boxes[i].ext == 0)) continue;
                placed[2] = i;
                
                if (base_boxes[i].ext) {
                    bool compatible = true;
                    for (int k = 2; k < 7; ++k) {
                        if (crossing[1][k][0][0] == crossing[1][k][1][0]) continue;
                        int required = order_orientation * crossing_orientation * crossing[1][k][0][0]
                                       * orientation_at(g, i) * order[1][k][g];
                        if (required < 0) compatible = false;
                    }
                    if (!compatible) continue;
                }
                if (!valid_at(placed, groups, 2, true)) continue;
                clear_refinement_cache();
                if (refine_placement(placed, groups, 3, 9)) candidates[g].push_back(i);
            }
        }
        groups = {0, 0, 2, 3, 4, 5, 6};
        sort(groups.begin() + 2, groups.end(),
             [&](int i, int j) { return candidates[i].size() < candidates[j].size(); });
        int positive = mutually_exterior ? 0 : 1;
        if (normalized_pair) positive = base_boxes[first].ext > 0 ? 2 : 0;
        if (place_singletons(placed, groups, candidates, 2, positive)) return true;
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    band = atoi(argv[1]);
    const int shard = atoi(argv[3]), shards = atoi(argv[4]);
    if (!read_case(argv[2])) return 2;
    if (band < (narrow_pivot ? 49 : 76) || band > 89 || shards < 1 || shard < 0 || shard >= shards) return 2;
    if (!read_cover(narrow_pivot ? 146 : 131)) return 2;
    refined_boxes = base_boxes;
    permanent_boxes = refined_boxes.size();
    index_coarse_directions();
    int pair_index = 0;
    for (int i = 0; i < static_cast<int>(base_boxes.size()); ++i) {
        // Reflection in the horizontal plane changes b to 180-b. The last
        // closed inclination bin below 90 degrees contains its upper endpoint.
        if ((mutually_exterior && !normalized_pair ? base_boxes[i].ext != -1 : base_boxes[i].ext == 0) || base_boxes[i].p.b.lo >= 90 * grid) continue;
        if (shared_straddled && Big(nearest(base_boxes[i].p.sb)) * 10000 > Big(scale) * (mutually_exterior ? 5800 : 4845)) continue;
        for (int j = 0; j < static_cast<int>(base_boxes.size()); ++j) {
            if (base_boxes[j].ext != (mutually_exterior ? base_boxes[i].ext : -base_boxes[i].ext)) continue;
            if (mutually_exterior && !normalized_pair) {
                const auto bearing = base_boxes[i].p.a;
                const int deviation = nearest({bearing.lo-90*grid, bearing.hi-90*grid});
                const int outer = band*grid + deviation, inner = minimum_width_grid/2;
                if (cosine(outer,outer).hi + cosine(inner,inner).hi < chord_floor) continue;
            }
            const auto& a = base_boxes[i].p;
            const auto& b = base_boxes[j].p;
            if (a.a.lo != b.a.lo || a.a.hi != b.a.hi || a.b.lo != b.b.lo || a.b.hi != b.b.hi) continue;
            if (pair_index++ % shards != shard) continue;
            if (normalized_pair) {
                // Both feet have the same crossing signs with every other group.
                // Sort their phases and use one coordinate for the fixed 45-degree gap.
                const int gap = 45 * grid;
                const Range phase{max(a.f.lo, b.f.lo - gap), min(a.f.hi, b.f.hi - gap)};
                if (phase.lo > phase.hi) continue;
                refined_boxes.erase(refined_boxes.begin() + base_boxes.size(), refined_boxes.end());
                child_cache.clear();
                sign_cache.clear();
                initial_left = i;
                initial_right = j;
                aligned_left = with_phase(i, phase);
                aligned_right = with_phase(j, {phase.lo + gap, phase.hi + gap});
                permanent_boxes = refined_boxes.size();
            }
            if (survives(i, j)) {
                std::cout << "unresolved" << std::endl;
                return 1;
            }
        }
    }
    std::cout << "excluded " << pair_index << ' ' << assignments << ' ' << nodes << std::endl;
}
