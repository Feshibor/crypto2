#include <boost/multiprecision/cpp_int.hpp>
#include <iostream>
#include <vector>
#include <random>
#include <stdexcept>
#include <utility>

using boost::multiprecision::cpp_int;
using std::vector;
using std::pair;

namespace Utils {
    std::mt19937_64 rng(std::random_device{}());

    cpp_int randomBits(int bits) {
        cpp_int r = 0;
        for (int i = 0; i < bits; ++i) {
            r <<= 1;
            if (rng() & 1) r |= 1;
        }
        r |= cpp_int(1) << (bits - 1);
        return r;
    }

    cpp_int randomInRange(const cpp_int& lo, const cpp_int& hi) {
        cpp_int range = hi - lo + 1;
        if (range <= 1) return lo;
        int bits = 0;
        cpp_int tmp = range - 1;
        while (tmp > 0) {
            ++bits;
            tmp >>= 1;
        }
        while (true) {
            cpp_int r = 0;
            for (int i = 0; i < bits; ++i) {
                r <<= 1;
                if (rng() & 1) r |= 1;
            }
            if (r < range) return lo + r;
        }
    }
}

namespace Stateless {
    cpp_int modPow(cpp_int base, cpp_int exp, cpp_int mod) {
        if (mod == 1) return 0;
        cpp_int r = 1;
        base = ((base % mod) + mod) % mod;
        while (exp > 0) {
            if (exp & 1) r = (r * base) % mod;
            base = (base * base) % mod;
            exp >>= 1;
        }
        return r;
    }

    cpp_int gcdEuclid(cpp_int a, cpp_int b) {
        a = boost::multiprecision::abs(a);
        b = boost::multiprecision::abs(b);
        while (b != 0) {
            cpp_int t = a % b;
            a = b;
            b = t;
        }
        return a;
    }

    cpp_int gcdExtended(cpp_int a, cpp_int b, cpp_int& x, cpp_int& y) {
        if (b == 0) {
            x = 1;
            y = 0;
            return a;
        }
        cpp_int x1, y1;
        cpp_int g = gcdExtended(b, a % b, x1, y1);
        x = y1;
        y = x1 - (a / b) * y1;
        return g;
    }

    cpp_int gcdBinary(cpp_int a, cpp_int b) {
        if (a == 0) return b;
        if (b == 0) return a;

        int shift = 0;
        while (((a | b) & 1) == 0) {
            a >>= 1;
            b >>= 1;
            ++shift;
        }
        while ((a & 1) == 0) a >>= 1;
        while ((b & 1) == 0) b >>= 1;
        if (a > b) std::swap(a, b);
        b = b - a;

        while (b != 0) {
            while ((b & 1) == 0) b >>= 1;
            if (a > b) std::swap(a, b);
            b = b - a;
        }
        return a << shift;
    }

    int legendre(cpp_int a, cpp_int p) {
        a = ((a % p) + p) % p;
        if (a == 0) return 0;
        cpp_int r = modPow(a, (p - 1) / 2, p);
        return (r == 1) ? 1 : -1;
    }

    int jacobi(cpp_int a, cpp_int n) {
        if (n <= 0 || (n & 1) == 0) throw std::invalid_argument("jacobi: n must be positive odd");
        a = ((a % n) + n) % n;
        int result = 1;
        while (a != 0) {
            while ((a & 1) == 0) {
                a >>= 1;
                cpp_int r = n % 8;
                if (r == 3 || r == 5) result = -result;
            }
            std::swap(a, n);
            if ((a & 3) == 3 && (n & 3) == 3) result = -result;
            a = a % n;
        }
        return (n == 1) ? result : 0;
    }

    vector<pair<cpp_int, int>> factorize(cpp_int n) {
        vector<pair<cpp_int, int>> f;
        for (cpp_int p = 2; p * p <= n; ++p) {
            if (n % p == 0) {
                int c = 0;
                while (n % p == 0) {
                    n /= p;
                    ++c;
                }
                f.push_back({p, c});
            }
        }
        if (n > 1) f.push_back({n, 1});
        return f;
    }

    cpp_int eulerDefinition(const cpp_int& n) {
        if (n <= 0) return 0;
        if (n == 1) return 1;
        cpp_int cnt = 0;
        for (cpp_int k = 1; k <= n; ++k)
            if (gcdEuclid(k, n) == 1) ++cnt;
        return cnt;
    }

    cpp_int eulerCanonical(cpp_int n) {
        if (n <= 0) return 0;
        if (n == 1) return 1;
        cpp_int res = 1;
        for (auto& f : factorize(n)) {
            cpp_int pk = 1;
            for (int i = 0; i < f.second; ++i) pk *= f.first;
            res *= (pk - pk / f.first);
        }
        return res;
    }

    cpp_int eulerDFT(cpp_int n) {
        if (n <= 0) return 0;
        if (n == 1) return 1;
        const double PI = 3.14159265358979323846;
        long long N = n.convert_to<long long>();
        double s = 0.0;
        for (long long k = 1; k <= N; ++k) {
            double g = gcdEuclid(k, n).convert_to<double>();
            s += g * std::cos(2.0 * PI * (double)k / (double)N);
        }
        return (cpp_int)std::llround(s);
    }

    cpp_int carmichael(cpp_int n) {
        if (n <= 0) return 0;
        if (n == 1) return 1;
        cpp_int res = 1;
        for (auto& f : factorize(n)) {
            cpp_int p = f.first;
            int k = f.second;
            cpp_int lam;
            if (p == 2) {
                if (k == 1) lam = 1;
                else if (k == 2) lam = 2;
                else lam = cpp_int(1) << (k - 2);
            } else {
                cpp_int pk = 1;
                for (int i = 0; i < k; ++i) pk *= p;
                lam = pk - pk / p;
            }
            res = res / gcdEuclid(res, lam) * lam;
        }
        return res;
    }
}

class PrimalityTest {
public:
    virtual ~PrimalityTest() = default;

    bool test(const cpp_int& n, double minProbability) {
        if (n < 2) return false;
        if (n == 2 || n == 3) return true;
        if ((n & 1) == 0) return false;
        for (int p : {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
            if (n == p) return true;
            if (n % p == 0) return false;
        }
        double target = 1.0 - minProbability;
        double cur = 1.0;
        int iters = 0;
        while (cur > target && iters < 128) {
            if (!singleIteration(n)) return false;
            cur *= getErrorRate();
            ++iters;
        }
        return true;
    }

protected:
    virtual bool singleIteration(const cpp_int& n) = 0;
    virtual double getErrorRate() const = 0;

    cpp_int randomBase(const cpp_int& n) { return Utils::randomInRange(2, n - 2); }
};

class FermatTest : public PrimalityTest {
protected:
    bool singleIteration(const cpp_int& n) override {
        cpp_int a = randomBase(n);
        return Stateless::modPow(a, n - 1, n) == 1;
    }

    double getErrorRate() const override { return 0.5; }
};

class SolovayStrassenTest : public PrimalityTest {
protected:
    bool singleIteration(const cpp_int& n) override {
        cpp_int a = randomBase(n);
        int j = Stateless::jacobi(a, n);
        if (j == 0) return false;
        cpp_int expected = (j == 1) ? cpp_int(1) : (n - 1);
        return Stateless::modPow(a, (n - 1) / 2, n) == expected;
    }

    double getErrorRate() const override { return 0.5; }
};

class MillerRabinTest : public PrimalityTest {
protected:
    bool singleIteration(const cpp_int& n) override {
        cpp_int d = n - 1;
        int s = 0;
        while ((d & 1) == 0) {
            d >>= 1;
            ++s;
        }
        cpp_int a = randomBase(n);
        cpp_int x = Stateless::modPow(a, d, n);
        if (x == 1 || x == n - 1) return true;
        for (int i = 1; i < s; ++i) {
            x = (x * x) % n;
            if (x == n - 1) return true;
        }
        return false;
    }

    double getErrorRate() const override { return 0.25; }
};

class RSAService {
public:
    enum class PrimalityTestType { Fermat, SolovayStrassen, MillerRabin };

    class KeyGeneratorService {
    public:
        struct KeyPair {
            cpp_int n, e, d;
        };

        KeyGeneratorService(PrimalityTestType type, double minProb, int bitLength)
            : type_(type), minProb_(minProb), bitLength_(bitLength) {}

        KeyPair generate() {
            while (true) {
                cpp_int p = generatePrime();
                cpp_int q = generatePrime();
                if (p == q) continue;
                cpp_int n = p * q;
                cpp_int phi = (p - 1) * (q - 1);

                cpp_int diff = (p > q) ? (p - q) : (q - p);
                if (diff * diff * diff * diff <= n) continue;

                cpp_int e = 65537;
                if (Stateless::gcdEuclid(e, phi) != 1) {
                    e = 3;
                    while (Stateless::gcdEuclid(e, phi) != 1) e += 2;
                }

                cpp_int x, y;
                Stateless::gcdExtended(e, phi, x, y);
                cpp_int d = ((x % phi) + phi) % phi;

                if (d * d * d * d <= n) continue;

                return {n, e, d};
            }
        }

    private:
        PrimalityTestType type_;
        double minProb_;
        int bitLength_;

        cpp_int generatePrime() {
            while (true) {
                cpp_int cand = Utils::randomBits(bitLength_);
                cand |= 1;
                bool ok;
                if (type_ == PrimalityTestType::Fermat) {
                    FermatTest t;
                    ok = t.test(cand, minProb_);
                } else if (type_ == PrimalityTestType::SolovayStrassen) {
                    SolovayStrassenTest t;
                    ok = t.test(cand, minProb_);
                } else {
                    MillerRabinTest t;
                    ok = t.test(cand, minProb_);
                }
                if (ok) return cand;
            }
        }
    };

    RSAService(PrimalityTestType type, double minProb, int bitLength)
        : keyGen_(type, minProb, bitLength) {}

    cpp_int encrypt(const cpp_int& m, const cpp_int& e, const cpp_int& n) {
        if (m < 0 || m >= n) throw std::invalid_argument("message out of range");
        return Stateless::modPow(m, e, n);
    }

    cpp_int decrypt(const cpp_int& c, const cpp_int& d, const cpp_int& n) {
        return Stateless::modPow(c, d, n);
    }

    KeyGeneratorService& keyGenerator() { return keyGen_; }

private:
    KeyGeneratorService keyGen_;
};

namespace Wiener {
    cpp_int isqrt(cpp_int n) {
        if (n < 0) throw std::invalid_argument("negative");
        if (n == 0) return 0;
        cpp_int x = n, y = (x + 1) / 2;
        while (y < x) {
            x = y;
            y = (x + n / x) / 2;
        }
        return x;
    }

    struct Result {
        bool success = false;
        cpp_int d, phi;
        vector<pair<cpp_int, cpp_int>> convergents;
    };

    Result attack(const cpp_int& n, const cpp_int& e) {
        Result res;
        cpp_int h0 = 0, h1 = 1, k0 = 1, k1 = 0;
        cpp_int a = e, b = n;
        while (b != 0) {
            cpp_int q = a / b;
            a = a - q * b;
            std::swap(a, b);
            cpp_int h2 = q * h1 + h0, k2 = q * k1 + k0;
            res.convergents.push_back({h2, k2});
            h0 = h1;
            h1 = h2;
            k0 = k1;
            k1 = k2;
        }

        for (auto& c : res.convergents) {
            cpp_int k = c.first, d = c.second;
            if (k == 0 || d == 0) continue;
            cpp_int ed1 = e * d - 1;
            if (ed1 < 0 || ed1 % k != 0) continue;
            cpp_int phi = ed1 / k;
            cpp_int s = n - phi + 1;
            cpp_int disc = s * s - 4 * n;
            if (disc < 0) continue;
            cpp_int sq = isqrt(disc);
            if (sq * sq != disc) continue;
            if (((s + sq) & 1) != 0) continue;
            cpp_int p = (s + sq) / 2, q = (s - sq) / 2;
            if (p * q == n) {
                res.success = true;
                res.d = d;
                res.phi = phi;
                return res;
            }
        }
        return res;
    }

    struct VulnerableKey {
        cpp_int n, e, d;
    };

    VulnerableKey generateVulnerable(int bits = 128, double minProb = 0.999) {
        MillerRabinTest mr;
        auto genPrime = [&]() -> cpp_int {
            while (true) {
                cpp_int c = Utils::randomBits(bits);
                c |= 1;
                if (mr.test(c, minProb)) return c;
            }
        };
        while (true) {
            cpp_int p = genPrime(), q = genPrime();
            if (p == q) continue;
            cpp_int n = p * q;
            cpp_int phi = (p - 1) * (q - 1);

            int dBits = bits / 2 - 2;
            if (dBits < 2) dBits = 2;
            cpp_int d;
            do {
                d = Utils::randomInRange(3, cpp_int(1) << dBits);
            } while (Stateless::gcdEuclid(d, phi) != 1);

            if (d * d * d * d * 81 >= n) continue;

            cpp_int x, y;
            Stateless::gcdExtended(d, phi, x, y);
            cpp_int e = ((x % phi) + phi) % phi;
            if (e <= 1) continue;
            return {n, e, d};
        }
    }
}

int main() {
    std::cout << "gcd(12,18) (Евклид):" << Stateless::gcdEuclid(12, 18) << "\n";
    cpp_int x, y;
    cpp_int g = Stateless::gcdExtended(12, 18, x, y);
    std::cout << "gcd(12,18) (расшир.): g=" << g << ", x=" << x << ", y=" << y<< "  (12*x+18*y = " << 12 * x + 18 * y << ")\n";
    std::cout << "gcd(12,18) (бинарный):" << Stateless::gcdBinary(12, 18) << "\n";
    std::cout << "Лежандр(3,7):" << Stateless::legendre(3, 7) << "\n";
    std::cout << "Якоби(1001,9907):" << Stateless::jacobi(1001, 9907) << "\n";
    std::cout << "2^100 mod 1000:" << Stateless::modPow(2, 100, 1000) << "\n";
    std::cout << "phi(36) через определение:  " << Stateless::eulerDefinition(36) << "\n";
    std::cout << "phi(36) через разложение:" << Stateless::eulerCanonical(36) << "\n";
    std::cout << "phi(36) :" << Stateless::eulerDFT(36) << "\n";
    std::cout << "lambda(36):" << Stateless::carmichael(36) << "\n";
    std::cout << "\nвероятностные тесты простоты\n";
    FermatTest fermat;
    SolovayStrassenTest ss;
    MillerRabinTest mr;
    cpp_int P = 997, C = 999;
    std::cout << "997: Ферма=" << fermat.test(P, 0.999)<< ", Соловей-Штрассен=" << ss.test(P, 0.999)<< ", Миллер-Рабин=" << mr.test(P, 0.999) << "\n";
    std::cout << "999: Ферма=" << fermat.test(C, 0.999)<< ", Соловей-Штрассен=" << ss.test(C, 0.999)<< ", Миллер-Рабин=" << mr.test(C, 0.999) << "\n";
    std::cout << "\nRSA \n";
    RSAService rsa(RSAService::PrimalityTestType::MillerRabin, 0.999, 256);
    auto kp = rsa.keyGenerator().generate();
    std::cout << "n = " << kp.n << "\n";
    std::cout << "e = " << kp.e << "\n";
    std::cout << "d = " << kp.d << "\n";
    cpp_int msg = 123456789;
    cpp_int cipher = rsa.encrypt(msg, kp.e, kp.n);
    cpp_int decrypted = rsa.decrypt(cipher, kp.d, kp.n);
    std::cout << "Открытый текст: " << msg << "\n";
    std::cout << "Шифртекст:" << cipher << "\n";
    std::cout << "Расшифровано:" << decrypted<< "\n";
    std::cout << "\nатака Винера\n";
    auto vk = Wiener::generateVulnerable(128, 0.999);
    std::cout << "Уязвимый ключ:\n  n = " << vk.n << "\n  e = " << vk.e<< "\n  d = " << vk.d << "\n";
    auto res = Wiener::attack(vk.n, vk.e);
    std::cout << "Атака успешна: " << res.success << "\n";
    if (res.success) {
        std::cout << "Найденное d:" << res.d << "(совпадает: "<< (res.d == vk.d) << ")\n";
        std::cout << "phi(n):" << res.phi << "\n";
        std::cout << "Подходящие дроби (" << res.convergents.size() << "):\n";
        for (auto& c : res.convergents)
            std::cout << "" << c.first << " / " << c.second << "\n";
    }
    return 0;
}
