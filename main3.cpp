#include <bits/stdc++.h>
#include <unistd.h>
#include <sys/wait.h>
using namespace std;

using u64 = uint64_t;

static vector<int> primes;

static u64 mod_pow(u64 a, u64 e, u64 mod) {
    u64 r = 1 % mod;
    a %= mod;
    while (e) {
        if (e & 1) r = (u64)((__uint128_t)r * a % mod);
        a = (u64)((__uint128_t)a * a % mod);
        e >>= 1;
    }
    return r;
}

static u64 gcd_u64(u64 a, u64 b) {
    while (b) {
        u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static void sieve_primes(int N) {
    vector<bool> is(N + 1, true);
    is[0] = is[1] = false;
    for (int i = 2; i <= N; ++i) {
        if (!is[i]) continue;
        primes.push_back(i);
        if ((long long)i * i <= N) {
            for (long long j = 1LL * i * i; j <= N; j += i)
                is[(int)j] = false;
        }
    }
}

static vector<int> distinct_prime_factors(int x) {
    vector<int> f;
    for (int p : primes) {
        if (1LL * p * p > x) break;
        if (x % p == 0) {
            f.push_back(p);
            while (x % p == 0) x /= p;
        }
    }
    if (x > 1) f.push_back(x);
    return f;
}

static bool valid_n_for_primitive_roots(int n) {
    if (n == 2 || n == 4) return true;

    int m = n;
    if (m % 2 == 0) {
        m /= 2;
        if (m % 2 == 0) return false;
    }
    if (m == 1) return false;

    for (int p : primes) {
        if (1LL * p * p > m) break;
        if (m % p == 0) {
            while (m % p == 0) m /= p;
            return m == 1;
        }
    }
    return true;
}

static u64 find_one_primitive_root(u64 n, u64 phi_n) {
    if (n == 2) return 1;

    vector<int> fac = distinct_prime_factors((int)phi_n);
    for (u64 g = 2; g < n; ++g) {
        if (gcd_u64(g, n) != 1) continue;
        if (mod_pow(g, phi_n, n) != 1) continue;

        bool ok = true;
        for (int q : fac) {
            if (mod_pow(g, phi_n / (u64)q, n) == 1) {
                ok = false;
                break;
            }
        }
        if (ok) return g;
    }
    return 0;
}

static vector<u64> all_primitive_roots_of_unity(int n, int phi_n) {
    vector<u64> res;
    if (!valid_n_for_primitive_roots(n)) return res;

    u64 g = find_one_primitive_root((u64)n, (u64)phi_n);
    if (g == 0) return res;

    if (phi_n == 1) {
        res.push_back(1 % (u64)n);
        return res;
    }

    u64 val = g;
    for (u64 i = 1; i < (u64)phi_n; ++i) {
        if (gcd_u64(i, (u64)phi_n) == 1) res.push_back(val);
        val = (u64)((__uint128_t)val * g % (u64)n);
    }
    return res;
}

static void task1() {
    const int N = 100000;

    sieve_primes(N);

    vector<int> phi(N + 1);
    for (int i = 0; i <= N; ++i) phi[i] = i;
    for (int i = 2; i <= N; ++i) {
        if (phi[i] == i) {
            for (int j = i; j <= N; j += i) {
                phi[j] -= phi[j] / i;
            }
        }
    }

    for (int n = 2; n <= N; ++n) {
        vector<u64> roots = all_primitive_roots_of_unity(n, phi[n]);
        if (roots.empty()) continue;

        cout << n << " (" << roots.size() << "):";
        for (u64 x : roots) cout << ' ' << x;
        cout << '\n';
    }
}

static vector<unsigned char> derive_key(u64 secret, size_t len) {
    vector<unsigned char> key(len);
    u64 x = secret ^ 0x9e3779b97f4a7c15ULL;
    for (size_t i = 0; i < len; ++i) {
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        key[i] = (unsigned char)((x * 2685821657736338717ULL) >> 56);
    }
    return key;
}

static void print_hex(const char* name, const vector<unsigned char>& v) {
    cout << name << " = ";
    for (unsigned char c : v) {
        cout << hex << setw(2) << setfill('0') << (int)c;
    }
    cout << dec << '\n';
}

static void task2() {
    const u64 p = 998244353ULL;
    const u64 g = 3ULL;

    int parent_to_child[2];
    int child_to_parent[2];

    if (pipe(parent_to_child) != 0 || pipe(child_to_parent) != 0) {
        return;
    }

    cout.flush();

    pid_t pid = fork();

    if (pid == 0) {
        close(parent_to_child[1]);
        close(child_to_parent[0]);

        u64 b = 1234567ULL;
        u64 B = mod_pow(g, b, p);

        u64 A = 0;
        read(parent_to_child[0], &A, sizeof(A));
        write(child_to_parent[1], &B, sizeof(B));

        u64 shared = mod_pow(A, b, p);

        cout << "Child shared secret: " << shared << '\n';
        print_hex("DES key", derive_key(shared, 8));
        print_hex("Rijndael-128 key", derive_key(shared, 16));
        print_hex("Rijndael-192 key", derive_key(shared, 24));
        print_hex("Rijndael-256 key", derive_key(shared, 32));
        cout.flush();

        close(parent_to_child[0]);
        close(child_to_parent[1]);
        _exit(0);
    } else {
        close(parent_to_child[0]);
        close(child_to_parent[1]);

        u64 a = 7654321ULL;
        u64 A = mod_pow(g, a, p);

        u64 B = 0;
        write(parent_to_child[1], &A, sizeof(A));
        read(child_to_parent[0], &B, sizeof(B));

        u64 shared = mod_pow(B, a, p);

        cout << "Parent shared secret: " << shared << '\n';
        print_hex("DES key", derive_key(shared, 8));
        print_hex("Rijndael-128 key", derive_key(shared, 16));
        print_hex("Rijndael-192 key", derive_key(shared, 24));
        print_hex("Rijndael-256 key", derive_key(shared, 32));

        close(parent_to_child[1]);
        close(child_to_parent[0]);

        waitpid(pid, nullptr, 0);
    }
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    task1();
    task2();

    return 0;
}
