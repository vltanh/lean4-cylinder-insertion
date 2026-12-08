"""Replay the existing graph generator with the additional proved support obstructions."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]

FILTER = r"""
bool audit_assignments = false, list_assignments = false;
int original_count = 0, accepted_count = 0;

bool forbidden_marked_pattern(Mask support, Mask full, const Adjacency &neighbors,
                              const int degree[9], Mask turning) {
    if (apply_three_hub_rule) {
        int hubs = 0;
        for (int i=0; i<9; ++i) hubs += degree[i]>=3;
        if (hubs<4) return true;
    }
    Mask marked = 0;
    for (Mask set = turning; set; set &= set-1) {
        int i = first(set);
        Mask parents = neighbors[i];
        marked |= edge(first(parents), first(parents & (parents-1)));
    }
    marked &= full;
    auto m = adjacency(marked);
    for (int a=0; a<9; ++a) {
        if (count(m[a]) >= 3) return true;
        for (int b=0; b<9; ++b) if (m[a] & vertex(b)) {
            if (m[a] & m[b]) return true;
            if (degree[b] != 3 || !(support & edge(a,b))) continue;
            for (int d=b+1; d<9; ++d) if (m[a] & vertex(d)) {
                if (degree[d]==3 && (support & edge(a,d)) && (support & edge(b,d)))
                    return true;
            }
        }
    }
    return false;
}
"""

PREDICATE = r"""
        bool accepted = fits && !forbidden_marked_pattern(support,graph,adj,degree,turning);
        if (audit_assignments) {
            if (fits) ++original_count;
            if (accepted) {
                ++accepted_count;
                if (list_assignments)
                    std::cout << graph << ',' << support << ',' << turning << '\n';
            }
        } else if (accepted) {
            return true;
        }
"""

MAIN = r"""
int main(int argc, char **argv) {
    if (argc==1) return generate_contact_cover();
    if (argc!=2) return 2;
    list_assignments = std::string(argv[1])=="markings";
    if (!list_assignments && std::string(argv[1])!="audit") return 2;
    audit_assignments = true;
    std::string row;
    while (std::getline(std::cin,row)) {
        int n, edges; Mask g; char comma; std::istringstream fields(row);
        if (!(fields >> n >> comma >> g >> comma >> edges) || n!=9 || edges!=count(g))
            return 1;
        original_count = accepted_count = 0;
        contains_support(g);
        if (!list_assignments)
            std::cout << g << ',' << edges << ',' << original_count << ',' << accepted_count << '\n';
    }
    return 0;
}
"""


def substitute_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f'Expected a unique insertion point for {old!r}')
    return source.replace(old, new)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--four-hubs', action='store_true',
                        help='classify viable supported graphs on the strengthened 600-mask catalog')
    parser.add_argument('--write-cover', type=Path,
                        help='regenerate the complete strengthened spanning cover at this path')
    parser.add_argument('--direct-only', action='store_true',
                        help='audit only the earlier direct-edge five-axis exclusion')
    parser.add_argument('--audit', type=Path, help='write the checked exact-graph assignment counts')
    args = parser.parse_args()
    root = args.root.resolve()
    shared = root/'research/shared-contacts'
    source = (shared/'cover.cpp').read_text()
    function = 'bool possible_support(Mask support, Mask graph) {'
    mode = 'false' if args.direct_only else 'true'
    source = substitute_once(source, function,
                             'constexpr bool apply_three_hub_rule = '+mode+';\n'+FILTER+'\n'+function)
    source = substitute_once(source, 'if (fits) return true;', PREDICATE)
    source = substitute_once(source, 'int main() {', 'int generate_contact_cover() {')
    before, closing = source.rstrip().rsplit('}',1)
    if closing:
        raise ValueError('Unexpected trailing generator text')
    source = before+'    return 0;\n}\n'+MAIN
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        program = work/'cover.cpp'
        program.write_text(source)
        binary = work/'cover'
        subprocess.run(['c++','-O3','-std=c++17','-I',str(shared),str(program),'-o',str(binary)],
                       check=True)
        result = subprocess.check_output([binary,'audit'],input=(shared/'cover.csv').read_bytes())
        rows = [tuple(map(int,row)) for row in csv.reader(result.decode().splitlines())]
        assert len(rows)==732 and all(old>0 and 0<=new<=old for _,_,old,new in rows)
        assert sum(old for _,_,old,_ in rows)==2018
        expected_assignments = 1805 if args.direct_only else 1496
        assert sum(new for *_,new in rows)==expected_assignments
        removed = [row for row in rows if row[-1]==0]
        assert len(removed)==(146 if args.direct_only else 191)
        print(f'Excluded {2018-expected_assignments} of 2,018 assignments and all assignments on '
              f'{len(removed)} of the 732 exact graphs.')
        print('Exact graphs excluded by edge count:', sorted(Counter(r[1] for r in removed).items()))
        if args.four_hubs:
            from four_hub_census import summarize
            latest = Path(__file__).with_name('wing_cover.csv').read_bytes()
            for label, catalog in [('Previous catalog', (shared/'cover.csv').read_bytes()),
                                   ('Strengthened catalog', latest)]:
                data = subprocess.check_output([binary,'markings'],input=catalog).decode()
                summarize(label, data)
        if args.audit:
            args.audit.write_bytes(b'graph,edges,previous_assignments,surviving_assignments\n'+result)
        if args.write_cover:
            ears = (root/'classification/contact_graphs/spanning_graphs.csv').read_bytes()
            result = subprocess.check_output([binary],input=ears)
            args.write_cover.write_bytes(result)
            regenerated = [tuple(map(int,row)) for row in csv.reader(result.decode().splitlines())]
            previous = {g for g,_,_,new in rows if new}
            new_masks = {row[1] for row in regenerated}
            assert previous <= new_masks
            assert len(new_masks-previous)==(0 if args.direct_only else 59)
            by_edges = Counter(row[2] for row in regenerated)
            assert by_edges == ({12:146,13:393,14:46,15:1} if args.direct_only else
                                {12:133,13:407,14:57,15:3})
            print('Regenerated spanning cover:', sorted(by_edges.items()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    main()
