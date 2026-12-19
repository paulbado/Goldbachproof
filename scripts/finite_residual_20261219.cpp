// g++ -O3 -std=c++17 scripts/finite_residual_20261219.cpp -o /tmp/finite && /tmp/finite
// Exhaustion of floors for real P >= 7, sqrt(n) < P <= n^(3/5).
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int cutoff = 9781;
constexpr int limit = cutoff * cutoff;
using Wide = unsigned __int128;

int largest_prime_factor(int m) {
    int last = 1;
    for (int d = 2; d <= m / d; ++d) {
        while (m % d == 0) {
            last = d;
            m /= d;
        }
    }
    return m > 1 ? m : last;
}

int main() {
    std::vector<bool> prime(limit+1, true);
    prime[0] = prime[1] = false;
    for (int i = 2; i <= limit / i; ++i)
        if (prime[i])
            for (int j = i*i; j <= limit; j += i) prime[j] = false;
    std::vector<int> odd_primes;
    for (int i = 3; i <= cutoff; i += 2)
        if (prime[i]) odd_primes.push_back(i);

    int total = 0, max_min = 0, record_at = 0, hard = 0, last = 0;
    int checks = 0, missing = 0, composite = 0;
    for (int n = 6; n <= limit; n += 2) {
        ++total;
        int p = 0;
        for (int j : odd_primes) {
            if (j > n-3) break;
            if (prime[n-j]) { p = j; break; }
        }
        if (!p) { std::cerr << "Partition search failed at " << n << '\n'; return 1; }
        if (p > max_min) { max_min = p; record_at = n; }
        // n - sqrt(n) > n^(3/5) for n >= 6.
        if (p*p <= n) continue;
        ++hard;
        last = n;
        const Wide cube = Wide(n)*n*n;
        for (int h = 7; Wide(h)*h*h*h*h <= cube; ++h) {
            if (Wide(h+1)*(h+1) <= Wide(n)) continue;
            ++checks;
            bool found = false, partition = false;
            for (int j = 3; j <= h && j < n; j += 2) {
                if (!prime[j]) continue;
                if (prime[n-j] && n-j > h) { found = partition = true; break; }
                if (largest_prime_factor(n-j) > h) found = true;
            }
            if (!partition) ++composite;
            if (!found) {
                ++missing;
                std::cout << "No witness for n = " << n << ", floor(P) = " << h << '\n';
            }
        }
    }
    std::cout << "even heights " << total << ", largest minimum " << max_min
              << ", first seen at " << record_at << "\nabove sqrt " << hard
              << ", last at " << last << "\nextra floors " << checks
              << ", without prime complement " << composite
              << ", without witness " << missing << '\n';
    return missing != 0;
}
