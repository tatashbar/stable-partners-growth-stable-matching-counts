// All labeled prefixes on five couples, with no reductions.
// Input-free C++17. Counts both sexes at every event of full support.
// Compile with build.bat support_five_labeled (Microsoft C++) or with
// g++ -std=c++17 -O3 support_five_labeled.cpp -o support_five_labeled
#ifdef NDEBUG
#error Please leave assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

namespace {
using Assignment = std::array<int,5>;
const Assignment identity = {0,1,2,3,4};
struct Action {
    Assignment next;
    int moved;
};
std::array<std::vector<Action>,120> choices;
std::vector<Assignment> assignments;

void prepare() {
    // Use actual assignments, not words of permutations of given lengths.
    Assignment q = identity;
    do { assignments.push_back(q); }
    while (std::next_permutation(q.begin(),q.end()));
    for (int k=0; k<120; ++k) {
        auto old = assignments[k];
        Assignment inverse{};
        for (int i=0; i<5; ++i) inverse[old[i]] = i;
        for (auto fresh : assignments) {
            int active = 0;
            for (int i=0; i<5; ++i)
                if (old[i] != fresh[i]) active |= 1 << i;
            if (!active) continue;
            int j=0;
            while (!(active & (1<<j))) ++j;
            int orbit=0;
            while (!(orbit & (1<<j))) {
                orbit |= 1<<j;
                j = inverse[fresh[j]];
            }
            if (orbit==active) choices[k].push_back({fresh,active});
        }
        assert(choices[k].size()==84);
    }
}
struct State {
    std::array<unsigned,10> partners{}, causes{};
    unsigned initial=0;
    int units=0, tight=0;
    bool fresh_at_five=false;
};
std::uint64_t prefixes=0, tests[2]{};
int num[2]={1,1}, den[2]={0,0};

void extend(const State &s, int k) {
    ++prefixes;
    if (s.tight) {
        int z=s.fresh_at_five;
        ++tests[z];
        assert(s.units>=6100*s.tight);
        if (s.units*den[z] < num[z]*s.tight) {
            num[z]=s.units;
            den[z]=s.tight;
        }
    }
    for (const auto &a : choices[k]) {
        unsigned people=0;
        bool ok=true;
        for (int i=0; i<5; ++i) if (a.moved & (1<<i)) {
            int j=a.next[i];
            if (s.partners[i] & (1u<<j)) {ok=false; break;}
            assert(!(s.partners[5+j] & (1u<<i)));
            people |= (1u<<i) | (1u<<(5+j));
        }
        if (!ok) continue;
        // Each original person carries the union of initial labels in
        // the past of their last event, or their own label at time zero.
        unsigned causal=0;
        for (int j=0; j<10; ++j)
            if (people & (1u<<j)) causal |= s.causes[j];
        State u=s;
        for (int j=0; j<10; ++j) if (people & (1u<<j)) {
            u.causes[j]=causal;
            int rank=__builtin_popcount(s.partners[j]);
            if (rank==1 && __builtin_popcount(causal)==2)
                u.initial |= 1u<<j;
            if (causal==31) {
                switch (rank) {
                    case 1: u.units+=19800; u.fresh_at_five=true; break;
                    case 2: if (!(s.initial & (1u<<j))) u.units+=14700; break;
                    case 3: u.units+=9300; break;
                    case 4: ++u.tight; break;
                    default: assert(false);
                }
            }
        }
        for (int i=0; i<5; ++i) if (a.moved & (1<<i)) {
            int j=a.next[i];
            u.partners[i] |= 1u<<j;
            u.partners[5+j] |= 1u<<i;
        }
        int next=std::lower_bound(assignments.begin(),assignments.end(),a.next)
                 - assignments.begin();
        extend(u,next);
    }
}
}

int main() {
    prepare();
    State root;
    for (int j=0; j<10; ++j)
        root.partners[j]=root.causes[j]=1u<<(j%5);
    extend(root,0);
    std::cout << "Labeled prefixes " << prefixes << '\n';
    for (int z=0;z<2;++z) {
        int d=100000*den[z], f=std::gcd(num[z],d);
        std::cout << "First support five " << z << " tested " << tests[z]
                  << " minimum " << num[z]/f << '/' << d/f << '\n';
        assert(den[z]>0 && num[z]==(z?16200:12240)*den[z]);
    }
}
