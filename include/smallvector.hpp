#ifndef SMALLVECTOR_HPP
#define SMALLVECTOR_HPP

#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <vector>

template <std::size_t N, typename T>
class SmallVector {
private:
    std::array<T, N> x{};

public:
    constexpr SmallVector() = default;

    explicit SmallVector(const std::vector<T>& p) {
        assert(N == p.size());
        for (std::size_t j = 0; j < N; ++j) {
            x[j] = p[j];
        }
    }

    constexpr explicit SmallVector(const T& a) {
        x.fill(a);
    }

    constexpr SmallVector& operator=(const T& a) {
        x.fill(a);
        return *this;
    }

    constexpr const T& operator[](std::size_t j) const {
        assert(j < N);
        return x[j];
    }

    constexpr T& operator[](std::size_t j) {
        assert(j < N);
        return x[j];
    }

    constexpr bool operator==(const SmallVector& p) const {
        return x == p.x;
    }

    constexpr bool operator!=(const SmallVector& p) const {
        return x != p.x;
    }

    constexpr bool operator<(const SmallVector& p) const {
        for (std::size_t j = 0; j < N; ++j) {
            if (x[j] < p.x[j]) return true;
            if (x[j] > p.x[j]) return false;
        }
        return false;
    }

    constexpr SmallVector& operator+=(const SmallVector& p) {
        for (std::size_t j = 0; j < N; ++j) x[j] += p.x[j];
        return *this;
    }

    constexpr SmallVector& operator-=(const SmallVector& p) {
        for (std::size_t j = 0; j < N; ++j) x[j] -= p.x[j];
        return *this;
    }

    constexpr SmallVector& operator*=(const T& a) {
        for (std::size_t j = 0; j < N; ++j) x[j] *= a;
        return *this;
    }

    constexpr SmallVector& operator/=(const T& a) {
        for (std::size_t j = 0; j < N; ++j) x[j] /= a;
        return *this;
    }

    friend constexpr SmallVector operator+(SmallVector p1, const SmallVector& p2) {
        return p1 += p2;
    }

    friend constexpr SmallVector operator-(SmallVector p1, const SmallVector& p2) {
        return p1 -= p2;
    }

    friend constexpr SmallVector operator-(SmallVector p) {
        return p *= T{-1};
    }

    friend constexpr SmallVector operator*(const T& a, SmallVector p) {
        return p *= a;
    }

    friend constexpr SmallVector operator/(SmallVector p, const T& a) {
        return p /= a;
    }

    friend std::ostream& operator<<(std::ostream& o, const SmallVector& p) {
        for (std::size_t j = 0; j < N; ++j) {
            o << p.x[j] << (j + 1 < N ? "\t" : "");
        }
        return o;
    }

    friend std::istream& operator>>(std::istream& i, SmallVector& p) {
        for (std::size_t j = 0; j < N; ++j) {
            i >> p.x[j];
        }
        return i;
    }
};

template <std::size_t N, typename T>
[[nodiscard]] constexpr T Dot(const SmallVector<N, T>& p1, const SmallVector<N, T>& p2) {
    T ps = T{};
    for (std::size_t j = 0; j < N; ++j) {
        ps += p1[j] * p2[j];
    }
    return ps;
}

template <std::size_t N>
[[nodiscard]] inline std::complex<double> Dot(const SmallVector<N, std::complex<double>>& p1,
                                              const SmallVector<N, std::complex<double>>& p2) {
    std::complex<double> ps{0.0, 0.0};
    for (std::size_t j = 0; j < N; ++j) {
        ps += p1[j] * std::conj(p2[j]);
    }
    return ps;
}

template <std::size_t N, typename T>
[[nodiscard]] constexpr T operator,(const SmallVector<N, T>& p1, const SmallVector<N, T>& p2) {
    return Dot(p1, p2);
}

template <std::size_t N, typename T>
[[nodiscard]] constexpr T sqNorm(const SmallVector<N, T>& p) {
    return Dot(p, p);
}

template <std::size_t N, typename T>
[[nodiscard]] inline auto Norm(const SmallVector<N, T>& p) {
    return std::sqrt(std::abs(sqNorm(p)));
}

using Real = double;
using Cplx = std::complex<double>;
inline constexpr Cplx iu{0.0, 1.0};

using R1 = SmallVector<1, double>;
using R2 = SmallVector<2, double>;
using R3 = SmallVector<3, double>;
using R4 = SmallVector<4, double>;
using R5 = SmallVector<5, double>;

using C1 = SmallVector<1, Cplx>;
using C2 = SmallVector<2, Cplx>;
using C3 = SmallVector<3, Cplx>;
using C4 = SmallVector<4, Cplx>;
using C5 = SmallVector<5, Cplx>;

[[nodiscard]] constexpr R3 Vprod(const R3& x, const R3& y) {
    R3 z;
    z[0] = x[1] * y[2] - x[2] * y[1];
    z[1] = x[2] * y[0] - x[0] * y[2];
    z[2] = x[0] * y[1] - x[1] * y[0];
    return z;
}

inline std::vector<R3> operator/(std::vector<R3> u, double alpha) {
    for (auto& v : u) {
        v /= alpha;
    }
    return u;
}

#endif // SMALLVECTOR_HPP
