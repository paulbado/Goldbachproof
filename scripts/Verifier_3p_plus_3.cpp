// C++17. g++ -O3 -std=c++17 Verifier_3p_plus_3.cpp -o verifier && ./verifier
// Finite existence check only. This does not test an asymptotic estimate.
// About 190 MB for the odd-composite bitmap, plus a small prime history.
#include <cstdint>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>

using U = std::uint64_t;
constexpr U bound = 1000000000;
constexpr U top = 3*bound + 3;

struct Sieve {
    std::vector<U> bits;
    Sieve() : bits(1 + (top >> 7), 0) {
        mark(1);
        for (U d = 3; d <= top/d; d += 2)
            if (prime(d))
                for (U x = d*d; x <= top; x += 2*d) mark(x);
    }
    void mark(U x) { bits[x >> 7] |= U(1) << ((x >> 1) & 63); }
    bool prime(U x) const {
        if (x > top) throw std::out_of_range("sieve limit");
        if (!(x & 1)) return x == 2;
        return !(bits[x >> 7] & (U(1) << ((x >> 1) & 63)));
    }
};

int main() {
    const Sieve sieve;
    U count = 0, max_gap = 0, at_p = 0, at_i = 0, last = 0;
    U count_small = 0;
    std::vector<U> outside;
    // Keep the last 512 odd primes. If necessary, continue by direct search.
    constexpr U cap = 512;
    U hist[cap] = {};
    for (U p = 3; p <= bound; p += 2) {
        if (!sieve.prime(p)) continue;
        hist[count % cap] = p;
        ++count;
        last = p;
        if (p <= 10000000) ++count_small;
        const U n = 3*p + 3;
        U i = 0, bottom = p;
        for (U k = 0; k < std::min(count,cap); ++k) {
            const U r = hist[(count-1-k) % cap];
            bottom = r;
            if (sieve.prime(n-r)) { i = r; break; }
        }
        if (!i) {
            for (U r = bottom - 2; r >= 3; r -= 2)
                if (sieve.prime(r) && sieve.prime(n-r)) { i = r; break; }
        }
        if (!i || 5*i <= n) outside.push_back(p);
        // P is the next prime after p. In particular i=P is allowed.
        U P = p + 2;
        while (!sieve.prime(P)) P += 2;
        if (!i && sieve.prime(n-P)) i = P;
        if (!i || !sieve.prime(i) || i > P || !sieve.prime(n-i) || n-i <= P) {
            std::cerr << "No verified witness at p=" << p << '\n';
            return 1;
        }
        if (i <= p && p-i > max_gap) {
            max_gap = p-i; at_p = p; at_i = i;
        }
        if (i == P)
            std::cout << "Required i=P: p=" << p << " n=" << n << " i=" << i
                      << " q=" << n-i << '\n';
    }
    std::cout << "Odd primes through " << bound << ": " << count
              << " (through 10^7: " << count_small << "), last p=" << last << '\n';
    std::cout << "No representation with n/5 < i <= p at p =";
    for (auto p : outside) std::cout << ' ' << p;
    std::cout << "\nLargest p-i for the greatest qualifying i <= p: " << max_gap
              << " at p=" << at_p << " i=" << at_i << " q=" << 3*at_p+3-at_i << '\n';
    std::cout << "All individual Williamson checks passed.\n";
}
